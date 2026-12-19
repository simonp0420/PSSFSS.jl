    # Keep the common path free of the per-point scaled-norm branch.
    # Preserve the two rounded squares and their sum before taking sqrt.
    exceptional = false
    @inbounds for i in 1:8r
        dx, dy = x - lattice.shifts[offset + i]
        d = sqrt(dx * dx + dy * dy)
        distances[i] = d
        exceptional |= !(isfinite(d) & (d > 0))
    end
    if exceptional
        @inbounds for i in 1:8r
            distances[i] = norm(x - lattice.shifts[offset + i])
        end
    end
