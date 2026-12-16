# julia --project=. examples/paper/propagation/check.jl CONTINUOUS_DIRECTORY
include(joinpath(@__DIR__, "run.jl"))

function check_controls(i, arc)
    # g = ∂L/∂(τd) and b = ∂L/∂τ treating the two arguments independently.
    # 推力ベクトルと流量を独立に変え、惰行中も全方向への微小噴射を調べる。
    days, N, Tmax, _ = REV_CASES[i]
    dt = days * DAY * V / (L * N)
    step(y) = continuous_rtn(local_state(y[1:4]), y[5:7], y[8], Tmax, dt, :continuous_thrust; amplitude = 1.)
    p = [arc.λ; -1.]
    firing, full = 0, 0
    coast_slope, full_slope, interior_error, alignment = Inf, -Inf, 0., 0.
    for k in N:-1:1
        q = arc.u[:, k]
        τ, d = q[1], q[4] * heading(q)
        y = [arc.x[:, k]; τ * d; τ]
        @test step(y) ≈ arc.x[:, k + 1] atol = 2e-13
        grad = ForwardDiff.gradient(v -> dot(p, step(v)), y)
        p, g, b = grad[1:4], grad[5:7], grad[8]
        switching = b - norm(g)
        if iszero(τ)
            @test arc.x[4, k+1] == arc.x[4, k]
            coast_slope = min(coast_slope, switching)
        else
            @test norm(d) ≈ 1. atol = 1e-12
            alignment = max(alignment, norm(g + norm(g)*d))
            firing += 1
            if τ == 1.
                full += 1
                full_slope = max(full_slope, switching)
            else
                interior_error = max(interior_error, abs(switching))
            end
        end
    end
    return (; firing, full, coast = N - firing, min_coast = coast_slope, max_full = full_slope,
            max_interior = interior_error, alignment)
end

function check_continuous(dir)
    open(joinpath(dir, "controls-check.csv"), "w") do io
        for i in eachindex(REV_CASES)
            file = joinpath(dir, "case$i-policy.toml")
            @test dynamics_settings(file).propagation == :continuous_thrust
            arc = only(load_policy_from_toml(file).phases).ref
            s = propagate_seed(four_case(i, :polar; arc.u, propagation = :sundman))
            Δs = s - arc.x[:, end]
            row = (; case_id = i, sundman_da_difference_km = Δs[1] * R_TARGET * L,
                sundman_de = norm(Δs[2:3]), sundman_dm_kg = M * Δs[4], check_controls(i, arc)...)
            write_row(io, row)
            println(row)
            flush(stdout)
            @test norm(Δs, Inf) < 1e-10
            @test row.min_coast > 0 && row.max_full < 0
            @test max(row.max_interior, row.alignment) <= TIGHT.kkt_residual
        end
    end
end

check_continuous(only(ARGS))
