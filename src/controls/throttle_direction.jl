"""
    throttle_controls(thrust, max_thrust)

Convert Cartesian columns to dimensionless [τ, dx, dy, dz]. Thrust and limit
must use the same units. A coast inherits the nearest firing direction
(earlier on ties), or the first axis for an entirely unpowered arc.
"""
function throttle_controls(thrust::AbstractMatrix, max_thrust)
    # thrust (3 × N), max_thrust — same force units / 推力履歴と上限は同じ力の単位
    # q (4 × N) — throttle and direction / 無次元のスロットルと方向
    size(thrust, 1) == 3 || throw(DimensionMismatch("expected three Cartesian rows"))
    check_thrust_limit(max_thrust)
    max_thrust > 0 || throw(ArgumentError("a positive thrust limit is required"))
    magnitudes = [norm(v) for v in eachcol(thrust)]
    all(x -> isfinite(x) && x <= max_thrust * (1 + 8 * eps()), magnitudes) ||
        throw(ArgumentError("initial thrust must be finite and within max_thrust"))
    on = findall(>(0), magnitudes)
    q = zeros(4, size(thrust, 2))
    for k in eachindex(magnitudes)
        if isempty(on)
            q[2, k] = 1
            continue
        end
        idx = searchsortedfirst(on, k)
        left, right = on[max(1, idx - 1)], on[min(end, idx)]
        j = k - left <= right - k ? left : right
        q[1, k] = min(1, magnitudes[k] / max_thrust)
        q[2:4, k] = thrust[:, j] ./ magnitudes[j]
    end
    return q
end

function throttle_feasible(u, tol)
    return all(isfinite, u) && -tol <= u[1] <= 1 + tol && norm(view(u, 2:4)) <= 1 + tol
end
