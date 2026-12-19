# Loaded inside the candidate PGF module by quadrature.jl.
using StaticArrays: MVector, SVector

function batch_sums(points::SVector{7,SV2}, lattice, extract)
    js = MVector{7,ComplexF64}(undef)
    ks = similar(js)
    @inbounds for i in 1:7
        js[i],ks[i] = central(points[i],extract)
    end
    active = 0x7f
    distances = last(tlv[])
    @inbounds for r in 1:jkringmax
        for i in 1:7
            bit = 0x01 << (i-1)
            iszero(active & bit) && continue
            jr,kr = _jkring(r,points[i],lattice,distances)
            js[i] += jr
            ks[i] += kr
            if r > 5 && max(abs(jr/js[i]),abs(kr/ks[i])) < 1e-8
                active &= ~bit
            end
        end
        iszero(active) && break
    end
    iszero(active) || @warn "Unconverged quadrature points" active maxlog=10
    return SVector(js),SVector(ks)
end
