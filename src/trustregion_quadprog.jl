
using Logging
using LinearAlgebra
"""
Trust Region Quadratic Programming

# Description
   minimize q(s) = g' s + 0.5 s' h_mat s
   subject to ||s||₂ <= Δ

# Reference
    Algorithm 7.3.6 (p.199) in Trust Region Methods (Conn et al., 2000)

# Arguments
- `h_mat` : Hessian matrix
- `g` : gradient vector
- `Δ` : trust region radius

# Keyword Arguments
- `option.λ_max` : maximum value of λ (default value is 1.0e+25)
- `option.κ_easy` : coefficient for Step 4 (default value is 1.0e-3)
- `option.max_iter` : maximum iteration (default value is 1000)

# Returns
- `h_mat_mod` : modified Hessian matrix
- `status` : status of the solution
- `s` : solution vector
"""
function trustregion_quadprog(h_mat, g, Δ, option)
    n = length(g)
    size(h_mat) == (n, n) || throw(DimensionMismatch("QP dimensions do not match"))
    fail(status) = (copy(h_mat), status, fill(NaN, n))
    if !all(isfinite, h_mat) || !all(isfinite, g) || !isfinite(Δ)
        return fail(:inf_nan)
    end
    Δ > 0 || return fail(:invalid_radius)
    n == 0 && return copy(h_mat), :optimal, copy(g)

    # Keep the positive definite Newton iteration. Singular problems need
    # the minimum eigenspace, including when the minimum eigenvalue is zero.
    chol = cholesky(h_mat, check=false)
    if !issuccess(chol) || minimum(abs, diag(chol.L)) <= sqrt(eps(Float64)) * maximum(abs, diag(chol.L))
        return spectral_trustregion(h_mat, g, Δ, option)
    end

    λ = 0.0
    shifted = h_mat
    # Solve with the factor itself. Rebuilding L*L' can make the system
    # singular by roundoff when the active controls have low rank.
    s = -(chol \ g)
    for i in 0:option.max_iter
        radius = norm(s)
        isfinite(radius) || return fail(:inf_nan)
        if (iszero(λ) && radius <= Δ) || abs(radius - Δ) <= option.κ_easy * Δ
            return shifted, :optimal, s
        end
        i == option.max_iter && break
        w = chol.L \ s
        λ += (radius - Δ) / Δ * (dot(s, s) / dot(w, w))
        isfinite(λ) || return fail(:inf_nan)
        λ <= option.λ_max || return fail(:max_lambda)
        shifted = h_mat + λ * I
        all(isfinite, shifted) || return fail(:inf_nan)
        chol = cholesky(shifted, check=false)
        issuccess(chol) || return fail(:cholesky_fail)
        s = -(chol \ g)
    end
    return fail(:max_iter)
end

# Solve (H + λI)s = -g in the eigenbasis. Work in offsets from the
# smallest admissible shift so small nonzero nullspace gradients survive.
function spectral_trustregion(H, g, Δ, option)
    d, V = eigen(Symmetric(H))
    b = V' * g
    λ₀ = max(0.0, -first(d))
    λ₀ <= option.λ_max || return H, :max_lambda, fill(NaN, length(g))
    a = d .+ λ₀
    tol = length(d) * eps(Float64)
    kernel = a .<= tol * maximum(abs, d)
    a[kernel] .= 0
    z = zeros(eltype(b), length(b))
    z[.!kernel] .= -b[.!kernel] ./ a[.!kernel]
    if norm(b[kernel]) <= tol * norm(b) && norm(z) <= Δ
        # A flat convex minimum can stay inside the ball. With negative
        # curvature, add the missing boundary component (the hard case).
        if λ₀ > 0
            z[1] = -copysign(Δ * sqrt(max(0, 1 - (norm(z) / Δ)^2)), b[1])
        end
        shift = λ₀
    else
        lo = 0.0
        hi = min(norm(b) / Δ, option.λ_max - λ₀)
        if !(isfinite(hi) && hi > 0)
            return H, :max_lambda, fill(NaN, length(g))
        end
        # The step norm decreases monotonically with the shift.
        z .= -b ./ (a .+ hi)
        norm(z) <= Δ * (1 + tol) || return H, :max_lambda, fill(NaN, length(g))
        target = min(option.κ_easy, sqrt(eps(Float64))) * Δ
        for _ in 1:option.max_iter
            abs(norm(z) - Δ) <= target && break
            mid = (lo + hi) / 2
            trial = -b ./ (a .+ mid)
            if norm(trial) > Δ
                lo = mid
            else
                hi = mid
                z = trial
            end
        end
        abs(norm(z) - Δ) <= target || return H, :max_iter, fill(NaN, length(g))
        shift = λ₀ + hi
    end
    shifted = H + shift * I
    s = V * z
    if !all(isfinite, shifted) || !all(isfinite, s)
        return H, :inf_nan, fill(NaN, length(g))
    end
    return shifted, :optimal, s
end
