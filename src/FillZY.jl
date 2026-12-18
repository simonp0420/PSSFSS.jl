"""
# FillZY
Assemble the method-of-moments impedance (`fillz`) and admittance (`filly`)
matrices. Both use source-face coloring as described in Chapter 7 of the
theory document. See `benchmark/graph_coloring/DESIGN.md` for the performance
and memory tradeoffs behind the block storage policy.
"""
module FillZY
export fillz, filly


using Statistics: mean
using StaticArrays: SMatrix, MMatrix, @SVector, SVector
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
using OhMyThreads: @tasks, @set, DynamicScheduler

const next = (2, 3, 1)
const prev = (3, 1, 2)
const third = SMatrix{3,3}([0 3 2; 3 0 1; 2 1 0])

@inline function edge_flag(rwg, face, edge, bf, floquet_factor)
    phase = floquet_factor[rwg.eci[edge]]
    face == rwg.bff[1, bf] && return phase
    face == rwg.bff[2, bf] && return -phase
    error("Face $face does not support basis function $bf")
end

const LocalInteraction = SMatrix{3,3,ComplexF64,9}

# Empirical cutoff from the Jerusalem-cross sweep. Each stored 3×3 block
# costs 144 bytes. This ratio is independent of the number of colors and
# changes neither the unique-pair map nor the reuse of its integrals.
const MIN_BLOCK_REUSE = 4
use_precomputed_blocks(fufp, npairs, nufp) =
    fufp && nufp > 0 && npairs >= MIN_BLOCK_REUSE * nufp

# Local edge i is opposite vertex i. A common translation preserves this
# block in local vertex order. RWG signs and periodic boundary phases can
# differ between copies, so apply them only when updating the global matrix.
function local_interaction(sheet, iufp, rs, rm, u, coeffs, Zs, self)
    rmc = mean(rm)
    ρc2 = @SVector [0.5 * (rmc - rm[i]) for i in 1:3]
    I1, I1_ξ, I1_η = sheet.I1[iufp], sheet.I1_ξ[iufp], sheet.I1_η[iufp]
    J, J_ξ, J_η = sheet.J[iufp], sheet.J_ξ[iufp], sheet.J_η[iufp]
    K, K_ξ, K_η = sheet.K[iufp], sheet.K_ξ[iufp], sheet.K_η[iufp]
    I2, rinv, ρ_r = sheet.I2[iufp], sheet.rinv[iufp], sheet.ρ_r[iufp]

    # Eqs. (7-21), (7-26), (7-31) for Z and (7-57), (7-60) for Y.
    I1_moment = rs[1] * I1_ξ + rs[2] * I1_η + rs[3] * (I1 - I1_ξ - I1_η)
    J_moment = rs[1] * J_ξ + rs[2] * J_η + rs[3] * (J - J_ξ - J_η)
    K_moment = rs[1] * K_ξ + rs[2] * K_η + rs[3] * (K - K_ξ - K_η)
    scalar = coeffs.scalar * (coeffs.I2 * I2 + u * (rinv + J) + coeffs.KP * K)

    block = MMatrix{3,3,ComplexF64,9}(undef)
    for j in 1:3
        singular = ρ_r + u * rinv * (rmc - rs[j])
        vector = coeffs.vector * (coeffs.I1 * (I1_moment - rs[j] * I1) + singular +
                                  u * (J_moment - rs[j] * J) + coeffs.K * (K_moment - rs[j] * K))
        for i in 1:3
            block[i, j] = coeffs.jω * (ρc2[i] ⋅ vector) - scalar
        end
    end

    if self && !iszero(Zs)
        rs32, rs12 = rs[3] - rs[2], rs[1] - rs[2]
        area = 0.5 * (rs32[1] * rs12[2] - rs32[2] * rs12[1])
        load_factor = Zs / (48 * abs(area))
        ls = (norm(rs32), norm(rs[1] - rs[3]), norm(rs12))
        for j in 1:3, i in 1:3
            if i == j  # Eq. (7-34). The two phase factors cancel on the diagonal.
                block[i, j] += load_factor * (3 * (ls[next[j]]^2 + ls[prev[j]]^2) - ls[j]^2)
            else  # Eq. (7-35)
                block[i, j] += load_factor * (ls[j]^2 + ls[i]^2 - 3 * ls[third[j, i]]^2)
            end
        end
    end
    return LocalInteraction(block)
end

function precompute_interactions(sheet, rwg, vertices, u, coeffs, Zs)
    facepairs = CartesianIndices(rwg.ufpm)
    interactions = Vector{LocalInteraction}(undef, rwg.nufp)
    nchunks = 2 * Threads.nthreads()
    @tasks for iufp in 1:rwg.nufp
        @set scheduler = DynamicScheduler(; nchunks)
        mf, sf = Tuple(facepairs[first(rwg.ufp2fp[iufp])])
        interactions[iufp] = local_interaction(sheet, iufp, vertices[sf], vertices[mf],
                                                u, coeffs, Zs, mf == sf)
    end
    return interactions
end

function face_edges(sheet, rwg, face, floquet_factor)
    edges = @SVector [sheet.fe[i, face] for i in 1:3]
    bfs = @SVector [rwg.ebf[edges[i]] for i in 1:3]
    flags = @SVector [iszero(bfs[i]) ? 0.0im : edge_flag(rwg, face, edges[i], bfs[i], floquet_factor)
                      for i in 1:3]
    return (; bfs, flags)
end

# With no block table, evaluate each physical face pair on demand using
# its UFP's integrals and the actual faces' vertex coordinates.
function scatter_interactions!(sheet, rwg, vertices, edges, interactions, u, coeffs, Zs)
    matrix = rwg.zorymat
    # A source writes only columns for its own RWGs. Keep all testing faces
    # for that source in one task. The two supports of any RWG have different
    # colors, so the @tasks join before advancing to the next group is essential.
    for group in rwg.face_colors
        nchunks = min(length(group), 2 * Threads.nthreads())
        @tasks for sf in group
            @set scheduler = DynamicScheduler(; nchunks)
            source = edges[sf]
            for mf in eachindex(vertices)
                match = edges[mf]
                iufp = rwg.ufpm[mf, sf]
                if isnothing(interactions)
                    block = local_interaction(sheet, iufp, vertices[sf], vertices[mf],
                                              u, coeffs, Zs, mf == sf)
                else
                    block = interactions[iufp]
                end

                for j in 1:3
                    sbf = source.bfs[j]
                    iszero(sbf) && continue
                    for i in 1:3
                        mbf = match.bfs[i]
                        iszero(mbf) && continue
                        # The testing function is conjugated in the inner product.
                        matrix[mbf, sbf] += conj(match.flags[i]) * source.flags[j] * block[i, j]
                    end
                end
            end
        end
    end
    return matrix
end

function assemble!(sheet, rwg, u, units_per_meter, floquet_factor, coeffs, Zs)
    t0 = time_ns()
    faces = 1:facecount(sheet)
    vertices = [vtxcrd(f, sheet) ./ units_per_meter for f in faces]
    edges = [face_edges(sheet, rwg, f, floquet_factor) for f in faces]
    t1 = time_ns()
    interactions = if use_precomputed_blocks(sheet.fufp, length(rwg.ufpm), rwg.nufp)
        precompute_interactions(sheet, rwg, vertices, u, coeffs, Zs)
    else
        nothing
    end
    t2 = time_ns()
    matrix = scatter_interactions!(sheet, rwg, vertices, edges, interactions, u, coeffs, Zs)
    t3 = time_ns()

    # Preserve the combined timer for comparisons with earlier implementations.
    @logfile "      $(round((t1 - t0) / 1e9; digits=6)) seconds for face setup"
    @logfile "      $(round((t2 - t1) / 1e9; digits=6)) seconds for local interaction precomputation"
    @logfile "      $(round((t3 - t2) / 1e9; digits=6)) seconds for global matrix assembly"
    tsec = round((t3 - t0) / 1e9; digits=6)
    @logfile "      $tsec seconds to fill $(size(matrix,1)) × $(size(matrix,2)) matrix entries"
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
    return assemble!(metal, rwgdat, u, units_per_meter, floquet_factor, coeffs, Zs)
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
    return assemble!(apert, rwgdat, u, units_per_meter, floquet_factor, coeffs, 0.0)
end # function


end # module
