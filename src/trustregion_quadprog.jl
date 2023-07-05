
using Logging
using LinearAlgebra
"""
Trust Region Quadratic Programming

# Describtions
   minimize q(s) = g' s + 0.5 s' h_mat s
   subject to ||s||₂ <= Δ

# Reference
    Algorithm 7.3.6 (p.199) in Trust Region Methods (Conn et al., 2000)

# Arguments
- `h_mat` : Hessian matrix
- `g` : gradient vector
- `Δ` : trust region radius

# Keyward Arguments
- `option.λ₁⁺` : coefficient for Step 1 (default value is 1.0e-3)
- `option.λ_max` : maximum value of λ (default value is 1.0e+25)
- `option.κ_easy` : coefficient for Step 4 (default value is 1.0e-3)
- `option.nearly_zero` : small value (default value is 1.0e-15)
- `option.max_iter` : maximum iteration (default value is 1000)

# Returns
- `h_mat_mod` : modified Hessian matrix
- `status` : status of the solution
- `s` : solution vector
"""
function trustregion_quadprog(h_mat, g, Δ, option)
    # Step 0: Initialization of Parameters
    n = size(h_mat, 1)
    λ = 0.0
    status = :optimal

    if sum(isinf.(h_mat)) > 0 || sum(isnan.(h_mat)) > 0
        @warn "function trustregion_quadprog(): the Hessiam matrix `h_mat` has inf/nan number"
        h_mat_mod = copy(h_mat)
        status = :inf_nan
        s = NaN
    else
        # Step 1 and 2: Cholesky Decomposition
        chol = cholesky(h_mat, check=false)

        if !issuccess(chol)
            # Step 1
            eig_set = eigen(h_mat)
            λ = -minimum(eig_set.values) * (1.0 + option.λ₁⁺)
            # Step 2
            chol = cholesky(h_mat + λ * Matrix{Float64}(I, n, n), check=false)
        end
        if !issuccess(chol)
            @warn "function trustregion_quadprog(): Cholesky decomposition fails. (λ = " * string(λ) * ", eigen_min = " * string(minimum(eig_set.values)) * ")"
            h_mat_mod = copy(h_mat)
            status = :cholesky_fail
            s = NaN
        else
            # Solve: L.'*L*s = -g (STEP 2 of Algorithm 7.3.1, p.185)
            l_mat = chol.L
            s = -(l_mat * l_mat') \ g

            # Step 3: Inactive Constraints??
            if norm(s) <= Δ
                if abs(λ) < option.nearly_zero || abs(norm(s) - Δ) < option.nearly_zero
                    # Step 3a
                    # Stop
                else
                    # Step 3b
                    # Compute an eigenvector u1 corresponding to λ1
                    eig_set = eigen(h_mat)
                    eig_min, ind = findmin(eig_set.values)
                    λ = -copy(eig_min)
                    u1 = eig_set.vectors[:, ind]

                    # Solve Quadratic Formula
                    c1 = dot(s, u1)
                    c2 = dot(s, s) - Δ^2
                    if (c1^2 - c2) > 0
                        α = -c1 .+ [sqrt(c1^2 - c2), -sqrt(c1^2 - c2)]
                        ind_min = findmin([dot(g, s + α[1] * u1) + 0.5 * dot(s + α[1] * u1, h_mat * (s + α[1] * u1)),
                            dot(g, s + α[2] * u1) + 0.5 * dot(s + α[2] * u1, h_mat * (s + α[2] * u1))])[2]
                        s = s + α[ind_min] * u1
                    elseif (c1^2 - c2) == 0
                        s = s - c1 * u1
                    else
                        @warn "function trustregion_quadprog(): NO solution in quadratic formula."
                    end
                end

            else
                # Step 4: Newton's Method
                count = 0
                while abs(norm(s) - Δ) > (option.κ_easy * Δ)
                    # Step 5: Update λ
                    w = l_mat \ s
                    λ = λ + (norm(s) - Δ) / Δ * (dot(s, s) / dot(w, w))

                    # Step 6: Factorize H + λI
                    chol = cholesky(h_mat + λ * Matrix{Float64}(I, n, n), check=false)
                    l_mat = chol.L
                    if !issuccess(chol)
                        @warn "function trustregion_quadprog(): Cholesky decomposition fails. (λ = " * string(λ) * ")"
                        h_mat_mod = copy(h_mat)
                        status = :cholesky_fail
                        s = NaN
                        break
                    end
                    s = -(h_mat + λ * Matrix{Float64}(I, n, n)) \ g

                    count += 1
                    if count > option.max_iter
                        @warn "function trustregion_quadprog(): Maximum iteration reached."
                        status = :max_iter
                        break
                    end
                end
            end

            h_mat_mod = h_mat + λ * Matrix{Float64}(I, n, n)
            if abs(λ) > option.λ_max
                @warn "function trustregion_quadprog(): λ is too large. (λ = " * string(λ) * ")"
                status = :max_lambda
            end
        end
    end

    # status = :optimal

    return h_mat_mod, status, s #, λ
end