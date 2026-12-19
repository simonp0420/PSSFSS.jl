function jksums(uρ⃗₀₀, lattice, extract, convtest=1e-8)
    rmin = 5 # min number rings to sum over
    small = 1e-5  # Test value for small-argument approximation

    uρ₀₀ = norm(uρ⃗₀₀)
    rterm = exp(-uρ₀₀)
    ksum = complex(rterm)
    if extract
        if uρ₀₀ ≤ small
            jsum = complex((-uρ₀₀ / 6 + 0.5) * uρ₀₀ - 1) # Small argument extraction formula
        else
            jsum = complex((rterm - 1) / uρ₀₀)  # Large argument extraction formula
        end
    else
        jsum = complex(rterm / uρ₀₀)  # No extraction formula
    end

    # Begin loop over summation lattice rings.
    rsave = 0
    conv = 0.0
    converged = false # Establish scope outside loop
    for r in 1:jkringmax
        rsave = r
        jring, kring = _jkring(r, uρ⃗₀₀, lattice)
        jsum += jring
        ksum += kring
        # Test for convergence if we're far enough along:
        if r > rmin
            conv = max(abs(jring / jsum), abs(kring / ksum))
            converged = conv < convtest
            converged && break
        end
    end
    converged || @warn "Exceeded maximum number of loops." rsave conv maxlog = 10
    return (jsum, ksum)
end

_jkring(r, x, args::Tuple) = _jkring(r, x, args...)

function _jkring(r::Int, x::SV2, lattice::SpatialLattice)
    offset = 4r * (r - 1)
    _, distances = tlv[]
    # Each ring has 8r points. Fixed groups of eight let the compiler
    # unroll the independent norms without reordering the reduction.
    @inbounds for i in 1:8:8r, j in 0:7
        distances[i+j] = norm(x - lattice.shifts[offset + i+j])
    end
    return _sumring(r, distances, isempty(lattice.sines), lattice, offset)
end

