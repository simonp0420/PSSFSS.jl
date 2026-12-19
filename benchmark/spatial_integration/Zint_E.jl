module Zint

using StaticArrays: SVector, MVector, @SVector
using ..Sheets: SV2, RWGSheet
using ..Layers: Layer
using ..RWG: RWGData
using ..PGF: jksums, SpatialLattice
using LinearAlgebra: ⋅, norm, ×
using ..UnitVectors: ẑ
using Statistics: mean
using OhMyThreads: @tasks, @set, DynamicScheduler, StaticScheduler

export filljk!, zint

# Quantities shared by all observation faces for one source triangle.
"""
    source_geometry(rs, ξ, η)

Precompute source triangle geometry for reuse across observation faces.

## Arguments:

- `rs`: Position vectors of the three source vertices in boundary order.
- `ξ`, `η`: Paired quadrature coordinates on the reference triangle.

## Return values

A named tuple containing the vertices (`rs`), mapped quadrature points (`points`),
unit edge tangents (`tangents`), outward unit edge normals (`normals`), and
twice the triangle area (`area2`).
"""
function source_geometry(rs, ξ, η)
    rs12 = rs[1] - rs[2]
    rs31 = rs[3] - rs[1]
    area2 = (ẑ × (rs[3] - rs[2])) ⋅ rs12
    unz = area2 < 0 ? -1.0 : 1.0
    points = map((x, y) -> rs[1] + (-rs12) * x + rs31 * y, ξ, η)
    tangents = map((1, 2, 3), (2, 3, 1)) do i, j
        edge = rs[j] - rs[i]
        edge / norm(edge)
    end
    normals = map(t -> -unz * (ẑ × t), tangents)
    return (; rs, points, tangents, normals, area2=abs(area2))
end

"""
    filljk!(metal::RWGSheet, rwgdat::RWGData, closed::Bool)

Compute matrices of frequency-independent integrals needed in filling
the generalized impedance matrix.

## Arguments:

- `metal`: A variable of `RWGSheet` containing the face
  information, unit cell incremental phase shifts, and
  Green's function smoothing parameter.
- `rwgdat`:  A variable of type `RWGData` from which we make
  use of the arrays `ufpm` and `ufp2fp`.
- `closed`:    A logical flag which, if true, instructs this function
  to perform singularity extraction and analytic integration
  for all source triangles. If false then analytic singularity
  integration is performed ONLY for the case when source and
  observation triangles are the same.

##  Outputs:

- `metal`:  The following fields of `metal` are modified:
  `J`, `J_ξ`, `J_η`, `K`, `K_ξ`, `K_η`.  These are matrices
  of face-pair scalar integrals defined in Equations
  (7.22) through (7.27) of the theory documentation. Note these
  integrals are unitless.  Also modified are the fields `ρ_r` (the
  vector of singular vector integrals defined in Equation (B.3b),
  divided by twice the source triangle area to make them unitless,
  and `rinv`, a vector of singular scalar integrals defined in Eq.
  (B.3a), divided by u times twice the source triangle
  area to make them unitless.

"""
function filljk!(metal::RWGSheet, rwgdat::RWGData, closed::Bool)
    ξ = SVector(0.33333333333333330, 0.10128650732345633, 0.79742698535308730,
        0.10128650732345633, 0.47014206410511505, 0.05971587178976989,
        0.47014206410511505)
    η = SVector(0.33333333333333333, 0.79742698535308730, 0.10128650732345633,
        0.10128650732345633, 0.05971587178976989, 0.47014206410511505,
        0.47014206410511505)
    wght = SVector(0.1125, 0.06296959027241358, 0.06296959027241358, 0.06296959027241358,
        0.06619707639425308, 0.06619707639425308, 0.06619707639425308)

    next = (2, 3, 1)

    nface = size(metal.fe, 2) # Number of faces in triangulated sheet.
    nufp = rwgdat.nufp # Number of unique face pairs
    # Each pair overwrites all eight outputs, including when extraction is off.
    buffer(a) = length(a) == nufp ? a : similar(a, nufp)
    J, J_ξ, J_η = buffer(metal.J), buffer(metal.J_ξ), buffer(metal.J_η)
    K, K_ξ, K_η = buffer(metal.K), buffer(metal.K_ξ), buffer(metal.K_η)
    ρ_r, rinv = buffer(metal.ρ_r), buffer(metal.rinv)

    i2s = CartesianIndices((nface, nface))

    ulocal = metal.u  # Obtain smoothing parameter in units that
    #                 # are consistent with metal's length units.
    us1 = ulocal * metal.s₁
    us2 = ulocal * metal.s₂
    lattice = SpatialLattice(us1, us2, metal.ψ₁, metal.ψ₂)
    sources = [source_geometry(vtxcrd(f, metal), ξ, η) for f in 1:nface]
    centroids = [mean(s.rs) for s in sources]

    nthr = Threads.nthreads()
    nchunks = 2 * nthr
    @tasks for iufp in 1:rwgdat.nufp   # Loop over each unique face pair
        @set scheduler=(DynamicScheduler(; nchunks))

        ifmifs = rwgdat.ufp2fp[iufp][1]  # Obtain index into face/face matrix
        rowcol = i2s[ifmifs]
        ifm, ifs = rowcol[1], rowcol[2] # indices of match and source triangles
        (; rs, points, tangents, normals, area2) = sources[ifs]
        rmc = centroids[ifm]
        self_tri = ifm == ifs
        clsflg = self_tri || closed  # Extract if self or if always

        j0 = jξ = jη = zero(ComplexF64)
        k0 = kξ = kη = zero(ComplexF64)
        @inbounds for i ∈ eachindex(ξ)   # Loop for numerical integration
            uρ00 = ulocal * (rmc - points[i])
            Jsum, Ksum = jksums(uρ00, lattice, clsflg)
            # Accumulate results of numerical integration:
            Jsumwght = Jsum * wght[i]
            jξ += Jsumwght * ξ[i]
            jη += Jsumwght * η[i]
            j0 += Jsumwght
            Ksumwght = Ksum * wght[i]
            kξ += Ksumwght * ξ[i]
            kη += Ksumwght * η[i]
            k0 += Ksumwght
        end
        J[iufp], J_ξ[iufp], J_η[iufp] = j0, jξ, jη
        K[iufp], K_ξ[iufp], K_η[iufp] = k0, kξ, kη

        ρr = zero(SV2)
        ri = 0.0
        if clsflg
            # compute closed-form of singular integrals from Eqs (B.3)
            @inbounds for i ∈ 1:3  # Keep the edge sums in source order.
                ip1 = next[i]  # Next edge in cyclic list.
                lvec = tangents[i]
                uvec = normals[i]

                # Compute signed perp. distance from observation point to edge #i
                p0 = uvec ⋅ (rs[i] - rmc)
                p0sq = p0 * p0

                # Compute lplus and lminus as defined in the reference
                lp = lvec ⋅ (rs[ip1] - rmc)
                lm = lvec ⋅ (rs[i] - rmc)
                ledge = lp - lm   # Length of the edge

                pplus = sqrt(p0sq + lp * lp)
                pminus = sqrt(p0sq + lm * lm)

                # Check for special case of observation point on extension of edge #i
                if abs(p0 / ledge) < 1e-4
                    p0 = 0.0
                    factor = lp * pplus - lm * pminus
                else
                    factor = p0 * log((pplus + lp) / (pminus + lm))
                    ri += factor
                    factor = factor * p0 + pplus * lp - pminus * lm
                end
                ρr += uvec * factor
            end
            ρr *= 0.5
            ρr /= area2
            ri /= (area2 * ulocal)
        end
        ρ_r[iufp], rinv[iufp] = ρr, ri
    end

    metal.J = J
    metal.J_ξ = J_ξ
    metal.J_η = J_η
    metal.K = K
    metal.K_ξ = K_ξ
    metal.K_η = K_η
    metal.ρ_r = ρ_r
    metal.rinv = rinv

    return nothing
end


"""
 Return the coordinates (in local units) of the triangle vertices for face iface.
"""
@inline function vtxcrd(iface, metal)
    #vi = @view metal.fv[:, iface] # Vertex indices
    @SVector [metal.ρ[metal.fv[i, iface]] for i in 1:3]
end


"""
    zint(Σm1_func, Σm2_func, rs, rmc)  --> (I1, I1_ξ, I1_η, I2)

Compute frequency-dependent integrals needed to fill the generalized impedance matrix.

## Arguments

- `Σm1_func`, `Σm2_func`:  Functions that evaluate the modal series.
- `rs`:  Vector of length three containing the source triangle vertices in meters.
         Each vertex is a 2-vector such as a StaticArrays SV2.
- `rmc`  A 2-vector containing the field observation (match) point in meters.

## Return Values:

- `I1`, `I1_ξ`, `I1_η`, `I2`: Complex, frequency-dependent, spectral integrals defined
                              by Eqs (7.22a), (7.27), and (7.32a).  Their units are (1/m).
"""
@inline function zint(Σm1_func::F1, Σm2_func::F2, rs, rmc) where {F1<:Function, F2<:Function}
    ξ = SVector(0.33333333333333330, 0.10128650732345633, 0.79742698535308730,
        0.10128650732345633, 0.47014206410511505, 0.05971587178976989,
        0.47014206410511505)
    η = SVector(0.33333333333333333, 0.79742698535308730, 0.10128650732345633,
        0.10128650732345633, 0.05971587178976989, 0.47014206410511505,
        0.47014206410511505)
    wght = SVector(0.1125, 0.06296959027241358, 0.06296959027241358, 0.06296959027241358,
        0.06619707639425308, 0.06619707639425308, 0.06619707639425308)

    I1_ξ = zero(ComplexF64)
    I1_η = zero(ComplexF64)
    I1 = zero(ComplexF64)
    I2 = zero(ComplexF64)

    rs21 = rs[2] - rs[1]
    rs31 = rs[3] - rs[1]
    @inbounds @simd for i ∈ eachindex(ξ)
        rt = rs[1] + rs21 * ξ[i] + rs31 * η[i] # Source point
        ρdif = rmc - rt
        sig1 = Σm1_func(ρdif)
        sig2 = Σm2_func(ρdif)
        sig1wght = sig1 * wght[i]
        I1_ξ += sig1wght * ξ[i]
        I1_η += sig1wght * η[i]
        I1 += sig1wght
        I2 += sig2 * wght[i]
    end
    return (I1, I1_ξ, I1_η, I2)
end  # function

end # module
