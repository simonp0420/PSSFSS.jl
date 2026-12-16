"""
# FillZY
Contains two functions, fillz and filly, used to construct matrices for moment method. See individual doctrings for details.
"""
module FillZY
export fillz, filly


using Statistics: mean
using StaticArrays: SMatrix, MVector, @SVector, SVector
using OffsetArrays
using MetalSurfaceImpedance: Zsurface
using Unitful # for ustrip and u"m"
using LinearAlgebra: norm, ⋅
using PSSFSS.Constants: μ₀, ϵ₀, c₀, twopi, fourpi, tol, tdigits
using PSSFSS.Layers: Layer
using PSSFSS.Sheets: RWGSheet, facecount
using PSSFSS.RWG: RWGData
using PSSFSS.PGF: c3_calc, d3_calc
using PSSFSS.Zint: zint, filljk!, vtxcrd
using PSSFSS.PGF: electric_modal_sum_funcs, magnetic_modal_sum_funcs
using PSSFSS.Log: @logfile
using OhMyThreads: @local, @tasks, @set, DynamicScheduler

const next = (2, 3, 1)
const prev = (3, 1, 2)
const third = SMatrix{3,3}([0 3 2; 3 0 1; 2 1 0])

# A face pair contributes up to three source edges × three match edges.
# Buffer only active RWGs so the lock protects just the matrix updates.
const FaceUpdates = MVector{9,Tuple{Int,Int,ComplexF64}}

@inline function edge_flag(rwg, face, edge, bf, floquet_factor)
    phase = floquet_factor[rwg.eci[edge]]
    face == rwg.bff[1, bf] && return phase
    face == rwg.bff[2, bf] && return -phase
    error("Face $face does not support basis function $bf")
end

# Assemble Z or Y one unique face pair at a time. The vector and scalar
# potentials have the same form with different coefficients and signs.
function assemble!(sheet, rwg, u, units_per_meter, floquet_factor, coeffs, Zs)
    matrix = rwg.zorymat
    facepairs = CartesianIndices(rwg.ufpm)
    spinlock = Threads.SpinLock()
    nchunks = 2 * Threads.nthreads()
    @tasks for iufp in 1:rwg.nufp
        @set scheduler = DynamicScheduler(; nchunks)
        @local updates = FaceUpdates(undef)

        # Within an equivalence class both triangles translate together,
        # preserving local vertex order, edge lengths and relative positions.
        pairs = rwg.ufp2fp[iufp]
        mf, sf = Tuple(facepairs[first(pairs)])
        rs = vtxcrd(sf, sheet) ./ units_per_meter
        rm = vtxcrd(mf, sheet) ./ units_per_meter
        rmc = mean(rm)
        ρc2 = @SVector [0.5 * (rmc - rm[i]) for i in 1:3]

        loaded = mf == sf && !iszero(Zs)
        if loaded
            rs32, rs12 = rs[3] - rs[2], rs[1] - rs[2]
            area = 0.5 * (rs32[1] * rs12[2] - rs32[2] * rs12[1])
            load_factor = Zs / (48 * abs(area))
            ls = (norm(rs32), norm(rs[1] - rs[3]), norm(rs12))
        end

        I1, I1_ξ, I1_η = sheet.I1[iufp], sheet.I1_ξ[iufp], sheet.I1_η[iufp]
        J, J_ξ, J_η = sheet.J[iufp], sheet.J_ξ[iufp], sheet.J_η[iufp]
        K, K_ξ, K_η = sheet.K[iufp], sheet.K_ξ[iufp], sheet.K_η[iufp]
        I2, rinv, ρ_r = sheet.I2[iufp], sheet.rinv[iufp], sheet.ρ_r[iufp]
        I1_ζ = I1 - I1_ξ - I1_η
        J_ζ = J - J_ξ - J_η
        K_ζ = K - K_ξ - K_η

        for pair in pairs
            # Edge membership, signs and Floquet phases belong to the actual pair.
            match_face, source_face = Tuple(facepairs[pair])
            count = 0
            for isl in 1:3
                se = sheet.fe[isl, source_face]
                sbf = rwg.ebf[se]
                iszero(sbf) && continue
                source_flag = edge_flag(rwg, source_face, se, sbf, floquet_factor)

                # Local edge isl is opposite vertex isl. See Eqs. (7-21),
                # (7-26), (7-31) for Z and (7-57), (7-60) for Y.
                singular = ρ_r + u * rinv * (rmc - rs[isl])
                I1_i = rs[1] * I1_ξ + rs[2] * I1_η + rs[3] * I1_ζ - rs[isl] * I1
                J_i = rs[1] * J_ξ + rs[2] * J_η + rs[3] * J_ζ - rs[isl] * J
                K_i = rs[1] * K_ξ + rs[2] * K_η + rs[3] * K_ζ - rs[isl] * K
                vector = coeffs.vector * source_flag *
                         (coeffs.I1 * I1_i + singular + u * J_i + coeffs.K * K_i)
                scalar = coeffs.scalar * source_flag *
                         (coeffs.I2 * I2 + u * (rinv + J) + coeffs.KP * K)

                for iml in 1:3
                    me = sheet.fe[iml, match_face]
                    mbf = rwg.ebf[me]
                    iszero(mbf) && continue
                    match_flag = conj(edge_flag(rwg, match_face, me, mbf, floquet_factor))
                    value = match_flag * (coeffs.jω * (ρc2[iml] ⋅ vector) - scalar)

                    if loaded
                        if iml == isl  # Eq. (7-34)
                            value += load_factor *
                                (3 * (ls[next[isl]]^2 + ls[prev[isl]]^2) - ls[isl]^2)
                        else  # Eq. (7-35)
                            value += load_factor * source_flag * match_flag *
                                (ls[isl]^2 + ls[iml]^2 - 3 * ls[third[isl, iml]]^2)
                        end
                    end
                    count += 1
                    updates[count] = (mbf, sbf, value)
                end
            end
            iszero(count) && continue
            Base.@lock spinlock begin
                @inbounds for k in 1:count
                    row, col, value_k = updates[k]
                    matrix[row, col] += value_k
                end
            end
        end
    end
    return matrix
end

"""
    fillz(k0,u,layers::AbstractVector{Layer},s,ψ₁,ψ₂,metal::RWGSheet,rwgdat::RWGData) -> zmat

Fill the generalized impedance matrix for an FSS of electric current type.

## Arguments:

- `k0`: Free-space wavenumber (rad/meter).
- `u`:  Green's function smoothing factor (1/meter).
- `layers`:  An array characterizing the dielectric layers surrounding the FSS sheet.
- `s`:  An integer indexing the interface within layers at which the FSS
          sheet is located. `s=1` implies the sheet is between `layers[1]` and
          `layers[2]`, etc.
- `ψ₁`,`ψ₂`:  Variables containing the unit cell incremental phase shifts (radians).
- `metal`:  A variable which characterizes the metalization region of the FSS/PSS.
- `rwgdat`:  A variable which defines the basis functions.

## Return value

- `zmat`: Complex array of size `(Nbf,Nbf)`, where `Nbf` is the
          number of basis functions. On exit, this array will have been
          filled with the generalized impedance matrix of the moment
          method formulation.

"""
function fillz(k0, u, layers::AbstractVector{Layer}, s, ψ₁, ψ₂, metal::RWGSheet, rwgdat::RWGData)


    closed = true              # Always use singularity extraction.
    zmat = rwgdat.zorymat
    zmat .= zero(eltype(zmat))

    # Initialize the Green's functions expansion coefficients:
    c3 = c3_calc(k0, u, layers[s].μᵣ, layers[s].ϵᵣ, layers[s+1].μᵣ, layers[s+1].ϵᵣ)
    d3 = d3_calc(k0, u, layers[s].μᵣ, layers[s].ϵᵣ, layers[s+1].μᵣ, layers[s+1].ϵᵣ)

    # Calculate beta00, the fundamental transverse wave vector (1/meter)
    units_per_meter = ustrip(Float64, metal.units, 1u"m")
    β₁, β₂ = metal.β₁ * units_per_meter, metal.β₂ * units_per_meter
    β₀₀ = (ψ₁ * β₁ + ψ₂ * β₂) / twopi

    # Initialize functions for modal series:
    (Σm1_func, Σm2_func) = electric_modal_sum_funcs(k0, u, ψ₁, ψ₂, layers, s, β₁, β₂, β₀₀, 1e-7)

    # floquet_factor is indexed into using values in rwgdat.eci:
    floquet_factor = OffsetArray(SVector(1.0, 1.0, cis(-ψ₁), 1.0, cis(-ψ₂)), 0:4)

    nface = facecount(metal)
    i2s = CartesianIndices((nface, nface))
    ϵᵣ₁ = layers[s].ϵᵣ
    μᵣ₁ = layers[s].μᵣ
    ϵᵣ₂ = layers[s+1].ϵᵣ
    μᵣ₂ = layers[s+1].μᵣ
    μ̃ = 2 * μᵣ₁ * μᵣ₂ / (μᵣ₁ + μᵣ₂) # Equation (4-11) (normalized to μ₀)
    ϵ̄ = (ϵᵣ₁ + ϵᵣ₂) / 2              # Equation (4-23) (normalized to ϵ₀)
    ω = k0 * c₀                      # Radian frequency (Radians/second)
    jω = im * ω
    A_factor = μ₀ / fourpi * μ̃
    Φ_factor = im / (ϵ̄ * twopi * ω * ϵ₀)

    # Update Zs if it depends on conductivity
    Zs = metal.Zs
    if metal.σ > 0
        fhz = k0 * c₀ / twopi
        Zs = Zsurface(fhz, metal.σ, metal.Rq, metal.disttype)
        metal.Zs = Zs
    end

    # Check whether or not the frequency-independent face/face integrals are up to date:
    if ψ₁ ≠ metal.ψ₁ || ψ₂ ≠ metal.ψ₂ || metal.u == 0 ||
       abs((u / units_per_meter - metal.u) / metal.u) > tol
        # Set up the values of the face/face integrals' params stored in metal:
        metal.ψ₁ = ψ₁
        metal.ψ₂ = ψ₂
        metal.u = u / units_per_meter
        # Fill the frequency-independent face/face integrals:
        t_spatial = time()
        filljk!(metal, rwgdat, closed)
        t_spatial = time() - t_spatial
        @logfile "      $(round(t_spatial,digits=tdigits)) seconds for spatial face integrals"
    end

    nufp = rwgdat.nufp
    # Compute frequency-dependent face-face integrals:
    nufp == length(metal.I1) || (metal.I1 = zeros(ComplexF64, nufp))
    nufp == length(metal.I1_ξ) || (metal.I1_ξ = zeros(ComplexF64, nufp))
    nufp == length(metal.I1_η) || (metal.I1_η = zeros(ComplexF64, nufp))
    nufp == length(metal.I2) || (metal.I2 = zeros(ComplexF64, nufp))

    t1 = time_ns()
    nthr = Threads.nthreads()
    nchunks = 2 * nthr
    @tasks for iufp in 1:rwgdat.nufp   # Loop over each unique face pair
        @set scheduler = DynamicScheduler(; nchunks)
        ifmifs = rwgdat.ufp2fp[iufp][1]  # Obtain index into face/face matrix.
        ifm, ifs = Tuple(i2s[ifmifs])  # indices of match and source triangles
        # Obtain the coordinates (in meters) of the source triangle's vertices:
        rs = vtxcrd(ifs, metal) ./ units_per_meter
        rm = vtxcrd(ifm, metal) ./ units_per_meter  # Coords (m) of the match tri. vertices.
        rmc = mean(rm)        # Match face centroid (meters).
        # Perform frequency-dependent integrals over source triangle
        (metal.I1[iufp], metal.I1_ξ[iufp], metal.I1_η[iufp], metal.I2[iufp]) = zint(Σm1_func, Σm2_func, rs, rmc)
    end
    t2 = time_ns()
    t_spectral = t2 - t1
    @logfile "      $(round(t_spectral/1e9,digits=tdigits)) seconds for spectral face integrals"

    # Electric current: match_flag * (jω * dotprod - Φ_i).
    coeffs = (vector=A_factor, scalar=Φ_factor, I1=fourpi, I2=fourpi,
              K=c3 / u, KP=d3 / u, jω=jω)
    t1 = time_ns()
    assemble!(metal, rwgdat, u, units_per_meter, floquet_factor, coeffs, Zs)
    t2 = time_ns()
    tsec = round((t2 - t1) / 1e9; digits=tdigits)
    @logfile "      $tsec seconds to fill $(size(zmat,1)) × $(size(zmat,2)) matrix entries"
    return zmat
end


"""
    filly(k0,u,layers::AbstractVector{Layer},s,ψ₁,ψ₂,apert::RWGSheet,rwgdat::RWGData) -> ymat

Fill the generalized admittance matrix for an FSS of magnetic current type.

## Arguments:

- `k0`: Free-space wavenumber (rad/meter).
- `u`:  Green's function smoothing factor (1/meter).
- `layers`:  An array characterizing the dielectric layers surrounding the FSS sheet.
- `s`:  An integer indexing the interface within layers at which the FSS
          sheet is located. `s=1` implies the sheet is between `layers[1]` and
          `layers[2]`, etc.
- `ψ₁`,`ψ₂`:  Variables containing the unit cell incremental phase shifts (radians).
- `apert`:  A variable which characterizes the aperture region of the FSS/PSS.
- `rwgdat`:  A variable which defines the basis functions.

## Return value

- `ymat`: Complex array of size `(Nbf,Nbf)`, where `Nbf` is the
          number of basis functions. On exit, this array will have been
          filled with the generalized admittance matrix of the moment
          method formulation.

"""
function filly(k0, u, layers::AbstractVector{Layer}, s, ψ₁, ψ₂, apert, rwgdat)

    closed = true              # Always use singularity extraction.
    ymat = rwgdat.zorymat
    ymat .= zero(eltype(ymat))

    # Initialize the Green's functions expansion coefficients:
    c3s = c3_calc(k0, u, layers[s].μᵣ, layers[s].ϵᵣ, layers[s].μᵣ, layers[s].ϵᵣ)
    c3sp1 = c3_calc(k0, u, layers[s+1].μᵣ, layers[s+1].ϵᵣ, layers[s+1].μᵣ, layers[s+1].ϵᵣ)
    d3s = d3_calc(k0, u, layers[s].μᵣ, layers[s].ϵᵣ, layers[s].μᵣ, layers[s].ϵᵣ)
    d3sp1 = d3_calc(k0, u, layers[s+1].μᵣ, layers[s+1].ϵᵣ, layers[s+1].μᵣ, layers[s+1].ϵᵣ)

    # Calculate beta00, the fundamental transverse wave vector (1/meter)
    units_per_meter = ustrip(Float64, apert.units, 1u"m")
    β₁, β₂ = apert.β₁ * units_per_meter, apert.β₂ * units_per_meter
    β₀₀ = (ψ₁ * β₁ + ψ₂ * β₂) / twopi

    # Initialize functions for modal series:
    (Σm1_func, Σm2_func) = magnetic_modal_sum_funcs(k0, u, ψ₁, ψ₂, layers, s, β₁, β₂, β₀₀, 1e-7)

    # floquet_factor is indexed into using values in rwgdat.eci:
    floquet_factor = OffsetArray(SVector(1.0, 1.0, cis(-ψ₁), 1.0, cis(-ψ₂)), 0:4)

    nface = facecount(apert)
    i2s = CartesianIndices((nface, nface))
    ϵᵣ₁ = layers[s].ϵᵣ
    μᵣ₁ = layers[s].μᵣ
    ϵᵣ₂ = layers[s+1].ϵᵣ
    μᵣ₂ = layers[s+1].μᵣ
    μ̃ = 2.0 * μᵣ₁ * μᵣ₂ / (μᵣ₁ + μᵣ₂) # Eq (4-11) (normalized to μ₀)
    ϵ̄ = 0.5 * (ϵᵣ₁ + ϵᵣ₂) # Equation (1-23) (normalized to ϵ₀)
    ω = k0 * c₀              # Radian frequency (Radians/second)
    jω = im * ω
    I1fact = π / ϵ̄
    KFfact = (c3s * ϵᵣ₁ + c3sp1 * ϵᵣ₂) / (2 * ϵ̄ * u)
    I2fact = π * μ̃
    KPfact = μ̃ / (2 * u) * (d3s / μᵣ₁ + d3sp1 / μᵣ₂)
    F_factor = -ϵ₀ / π * ϵ̄
    Ψ_factor = 2im / (π * ω * μ₀ * μ̃)

    # Check whether or not the apert face/face integrals are up to date:
    if ψ₁ ≠ apert.ψ₁ || ψ₂ ≠ apert.ψ₂ || apert.u == 0 ||
       abs((u / units_per_meter - apert.u) / apert.u) > tol
        # Set up the values of the face/face integrals' params stored in apert:
        apert.ψ₁ = ψ₁
        apert.ψ₂ = ψ₂
        apert.u = u / units_per_meter # Units are 1/(local length units)
        # Fill the frequency-independent face/face integrals:
        t_spatial = time()
        filljk!(apert, rwgdat, closed)
        t_spatial = time() - t_spatial
        @logfile "      $(round(t_spatial,digits=tdigits)) seconds for spatial face integrals"
    end

    nufp = rwgdat.nufp
    # Compute frequency-dependent face-face integrals:
    nufp == length(apert.I1) || (apert.I1 = zeros(ComplexF64, nufp))
    nufp == length(apert.I1_ξ) || (apert.I1_ξ = zeros(ComplexF64, nufp))
    nufp == length(apert.I1_η) || (apert.I1_η = zeros(ComplexF64, nufp))
    nufp == length(apert.I2) || (apert.I2 = zeros(ComplexF64, nufp))

    t1 = time_ns()
    nthr = Threads.nthreads()
    nchunks = 2 * nthr
    @tasks for iufp in 1:rwgdat.nufp   # Loop over each unique face pair
        @set scheduler = DynamicScheduler(; nchunks)
        ifmifs = rwgdat.ufp2fp[iufp][1]  # Obtain index into face/face matrix.
        ifm, ifs = Tuple(i2s[ifmifs])  # indices of match and source triangles
        # Obtain the coordinates (in meters) of the source triangle's vertices:
        rs = vtxcrd(ifs, apert) ./ units_per_meter
        rm = vtxcrd(ifm, apert) ./ units_per_meter  # Coords (m) of the match tri. vertices.
        rmc = mean(rm)        # Match face centroid (meters).
        # Perform frequency-dependent integrals over source triangle
        (apert.I1[iufp], apert.I1_ξ[iufp], apert.I1_η[iufp], apert.I2[iufp]) = zint(Σm1_func, Σm2_func, rs, rmc)
    end
    t2 = time_ns()
    t_spectral = t2 - t1
    @logfile "      $(round(t_spectral/1e9,digits=tdigits)) seconds for spectral face integrals"

    # Magnetic current: match_flag * (-jω * dotprod - Ψ_i).
    coeffs = (vector=F_factor, scalar=Ψ_factor, I1=I1fact, I2=I2fact,
              K=KFfact, KP=KPfact, jω=-jω)
    t1 = time_ns()
    assemble!(apert, rwgdat, u, units_per_meter, floquet_factor, coeffs, 0.0)
    t2 = time_ns()
    tsec = round((t2 - t1) / 1e9; digits=tdigits)
    @logfile "      $tsec seconds to fill $(size(ymat,1)) × $(size(ymat,2)) matrix entries"

    return ymat
end # function


end # module
