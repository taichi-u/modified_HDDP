# Reconstruct an inertial time series and check the original Cartesian control ball.
# 局所制御と保存した推力から元の7状態を再構成し、慣性座標で最適性を検算する。
function replay_orbit(dir, tag, i)
    ref = only(load_policy_from_toml(joinpath(dir, "$tag-policy.toml")).phases).ref
    days, N, Tmax, paper_kg = REV_CASES[i]
    dt = days * DAY * V / (L * N)
    X, F = zeros(7, N + 1), zeros(3, N)
    X[:, 1] = EARTH
    total_dv = 0.
    open(joinpath(dir, "$tag.csv"), "w") do io
        for k in 1:N
            x, u = X[:, k], ref.u[:, k]
            frame = rtn_frame(x)
            @test frame' * frame ≈ I atol = 2e-14
            @test 0 <= u[1] <= 1
            @test elements(x) ≈ ref.x[:, k] atol = 1e-10
            F[:, k] = Tmax * u[1] * (frame * heading(u))
            Fx_N, Fy_N, Fz_N = F[:, k]
            magnitude_N = norm(F[:, k])
            @test magnitude_N <= Tmax + 1e-14
            speed = delta_v(x, magnitude_N, dt)
            total_dv += V * speed
            d = iszero(magnitude_N) ? frame[:, 2] : F[:, k] / magnitude_N
            X[:, k + 1] = impulse(x, d, speed, dt)
            write_row(io, (; k, start_day = days * ((k - 1) / N), end_day = days * (k / N),
                Fx_N, Fy_N, Fz_N, magnitude_N, mass_in_kg = x[7] * M, mass_out_kg = X[7, k + 1] * M))
        end
    end
    x = X[:, end]
    @test elements(x) ≈ ref.x[:, end] atol = 1e-10
    @test x[7] ≈ exp(-total_dv / (G0 * 2000)) atol = 1e-13
    da, e² = circular(x)
    @test e² ≈ sum(abs2, elements(x)[2:3]) atol = 1e-22
    slopes = inertial_errors(X, F, dt, Tmax, ref.λ)
    open(joinpath(dir, "$tag-slopes.csv"), "w") do io
        foreach(row -> write_row(io, row), slopes)
    end
    coasts = [row.kind == :coast for row in slopes]
    coast_arcs = count(diff([0; Int.(coasts)]) .== 1)
    r, v = x[1:3], x[4:6]
    return (; case_id = i, days, intervals = N, Tmax_N = Tmax, peak_N = maximum(norm, eachcol(F)),
        paper_kg, mass_kg = x[7] * M, delta_kg = x[7] * M - paper_kg, dv_km_s = total_dv,
        da_km = da * L, eccentricity = sqrt(e²), radius_error_km = (norm(r) - R_TARGET) * L,
        radial_m_s = dot(r, v) / norm(r) * V * 1000, coast_arcs, coast_stages = count(coasts),
        min_slope = minimum(row.min_slope for row in slopes if row.kind == :coast),
        inertial_error = maximum(row.error for row in slopes))
end

# L = 1 − mf/M + λᵀψ. Independent derivatives in inertial coordinates.
# 離散随伴に平滑化、ペナルティ、正則化を入れず、推力 q と質量消費率 τ を別々に微分。
function inertial_errors(X, F, dt, Tmax, λ)
    function terminal(x)
        a, c, b, m = elements(x)
        return 1 - m + dot(λ, [a - 1, c, b])
    end
    p = ForwardDiff.gradient(terminal, X[:, end])
    rows = NamedTuple[]
    for k in reverse(axes(F, 2))
        q = F[:, k] / Tmax
        τ = norm(q)
        y = [X[:, k]; q; τ]
        step(y) = equivalent_impulse(y[1:7], y[8:10], y[11], Tmax, dt)
        @test step(y) ≈ X[:, k + 1] atol = 2e-13
        g = ForwardDiff.gradient(z -> dot(p, step(z)), y)
        p, a, b = g[1:7], g[8:10], g[11]
        min_slope = b - norm(a)
        kind = iszero(τ) ? :coast : τ >= 1 - 1e-12 ? :full : :interior
        if kind == :coast
            # min over all directions, plus finite differences along the steepest.
            # 惰行中は全方向の最小傾きを求め、最悪方向へ実際に摂動して検算。
            d = -normalize(a)
            function merit(h)
                x = X[:, k]
                for j in k:size(F, 2)
                    force = j == k ? Tmax * h * d : F[:, j]
                    speed = delta_v(x, norm(force), dt)
                    x = impulse(x, iszero(speed) ? d : normalize(force), speed, dt)
                end
                return terminal(x)
            end
            δ = 1e-5
            fd = (-3 * merit(0.) + 4 * merit(δ) - merit(2δ)) / (2δ)
            @test abs(fd - min_slope) < 1e-8
            @test min_slope > 0
            err = max(0., -min_slope)
        else
            n = q / τ
            radial = b + dot(a, n)
            tangent = norm(a - n * dot(a, n))
            if kind == :full
                @test radial < 0
            end
            err = max(tangent, kind == :full ? max(0., radial) : abs(radial))
            fd = NaN
        end
        push!(rows, (; k, kind, throttle = τ, mass_term = b, norm_g = norm(a), min_slope,
                     coast_fd = fd, error = err))
    end
    return reverse(rows)
end
