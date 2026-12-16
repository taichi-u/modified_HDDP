# Independent first-order check for the zero-leak Cartesian thrust ball.
# 推力ゼロで方向座標が退化するので、全方向の片側微分を随伴法で検算する。
include(joinpath(@__DIR__, "orbits.jl"))
using ForwardDiff

function check_coasts(dir; tag = "mars-free", limit = 1., outname = "coasts.csv", basis = "frames.toml")
    out = joinpath(dir, outname)
    ispath(out) && error("existing file: $out")
    saved = load_policy_from_toml(joinpath(dir, "$tag-policy.toml"))
    arc = only(saved.phases).ref
    bases = TOML.parsefile(joinpath(dir, basis))["column_major_3x3"]
    days, N, Tmax, _ = MARS_CASE
    dt = days * DAY * V / (L * N)
    forces = [parse.(Float64, split(line, ',')[4:6]) for line in
              readlines(joinpath(dir, "$tag.csv"))[2:end]]
    @test length(forces) == length(bases) == N
    # p = ∂(1 − m_f/M + λᵀψ)/∂x, q = F/Tmax, τ = ‖q‖. All are dimensionless.
    # q と τ を独立に微分し、τ = ‖q‖ の片側微分を後から合成する。
    p = [arc.λ; -1.]
    rows = NamedTuple[]
    for k in N:-1:1
        u = arc.u[:, k]
        n = normalize(reshape(bases[k], 3, 3) * [1.; u[2:3]])
        τ = u[1]  # F / 0.5 N, upper bound = limit / 元の力単位を維持する
        q = τ * n
        @test Tmax * q ≈ forces[k] atol = 1e-14
        function transition(y)
            x, v, a = y[1:7], y[8:10], y[11]
            dv = delta_v(x, Tmax, dt)
            rv = kepler(x[1:3], x[4:6] + dv * v, dt)
            return [rv; x[7] * exp(-V * dv * a / (G0 * 2000))]
        end
        y = [arc.x[:, k]; q; τ]
        @test transition(y) ≈ arc.x[:, k + 1] atol = 1e-12
        grad = ForwardDiff.gradient(a -> dot(p, transition(a)), y)
        p, g, b = grad[1:7], grad[8:10], grad[11]
        # min_{‖d‖=1} gᵀd + b = b − ‖g‖. At positive throttle also check alignment.
        # 無推力での最小傾き。推力が正なら方向の停留性と上下限も検査する。
        slope = b - norm(g)
        radial = b + dot(g, n)
        tangent = norm(g - n * dot(g, n))
        kind = iszero(τ) ? :coast : τ >= limit - 1e-12 ? :full : :interior
        residual = kind == :coast ? max(0., -slope) :
                max(tangent, kind == :full ? max(0., radial) : abs(radial))
        @test residual <= TIGHT.kkt_residual
        if kind == :coast
            # Verify the worst direction against a forward difference / 最悪方向を片側差分で照合。
            d = iszero(norm(g)) ? [1., 0., 0.] : -normalize(g)
            function merit(h)
                x = arc.x[:, k]
                for j in k:N
                    force = j == k ? Tmax * h * d : forces[j]
                    speed = delta_v(x, norm(force), dt)
                    x = impulse(x, iszero(speed) ? d : normalize(force), speed, dt)
                end
                return 1 - x[7] + dot(arc.λ, target_error(0, x))
            end
            h = 1e-5
            fd = (-3 * merit(0.) + 4 * merit(h) - merit(2h)) / (2h)
            @test abs(slope - fd) < 1e-7
        else
            fd = NaN
        end
        push!(rows, (; k, kind, throttle = τ, mass_term = b, norm_g = norm(g),
            min_slope = slope, coast_fd = fd, first_order_error = residual))
    end
    @test any(row -> row.kind == :coast, rows)
    open(out, "w") do io
        foreach(row -> write_row(io, row), reverse(rows))
    end
    println("Minimum coast slope = ", minimum(row.min_slope for row in rows if row.kind == :coast))
    println("Maximum first-order error = ", maximum(row.first_order_error for row in rows))
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    @testset "Zero-leak directional derivatives" begin
        check_coasts(only(ARGS))
    end
end
