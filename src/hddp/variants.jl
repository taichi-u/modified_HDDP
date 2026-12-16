# Optional Part 2 variants. Scaling is S = D⁻¹ in model units.
# 式 (11),(12) の逆スケール。無限の境界は1、距離ゼロは正の微小値で保護。
function step_scale(mode, fixed, H, gradient, z, lower, upper)
    mode == :fixed && return fixed
    mode == :hessian && return inv.(sqrt.(max.(abs.(diag(H)), eps(Float64))))
    mode == :affine || throw(ArgumentError("unknown trust scaling"))
    return map(eachindex(z)) do i
        distance = gradient[i] < 0 ? upper[i] - z[i] : z[i] - lower[i]
        isfinite(distance) ? sqrt(max(distance, eps(Float64))) : 1.
    end
end

# Eq. (8), the B block of Eq. (7a). Only accepted state changes count.
# 前回採択した状態増分で状態ゲインの寄与を制限する。
function guard_feedback!(B, A, δx, η)
    cap = η * norm(A)
    size_estimate = norm(B * δx)
    if size_estimate > cap
        B .*= cap / size_estimate
    end
    return B
end

# Part 2 §3.4, Eq. (13). Only test the filter in the outer acceptance band.
# 費用 h と違反 f の両方が既存の点以上なら外側の帯域では棄却する。
function filter_accept!(entries, h, f; inner = false)
    if any(a <= h && b <= f for (a, b) in entries)
        return inner
    end
    filter!(q -> q[1] < h || q[2] < f, entries)
    push!(entries, (h, f))
    return true
end
