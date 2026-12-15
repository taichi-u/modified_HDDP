# At each slot, differentiate the terminal Lagrangian with respect to q = τd and τ
# separately. g is the thrust gradient and b is the marginal propellant cost.
# 終端ラグランジアンの離散随伴。運動に効く q と消費に効く τ を別々に微分する。
function direction_audit(dir, i, arc)
    days, N, Tmax, _ = REV_CASES[i]
    dt = days * DAY * V / (L * N)
    p = [arc.λ; -1.]
    rows = NamedTuple[]
    function step(y)
        x = local_state(y[1:4])
        return elements(equivalent_impulse(x, y[5:7], y[8], Tmax, dt))
    end
    for k in N:-1:1
        u = arc.u[:, k]
        τ, d = u[1], u[4] * heading(u)
        y = [arc.x[:, k]; τ * d; τ]
        @test step(y) ≈ arc.x[:, k + 1] atol = 2e-13
        grad = ForwardDiff.gradient(z -> dot(p, step(z)), y)
        p, g, b = grad[1:4], grad[5:7], grad[8]
        @test norm(g) > 0
        switching = b - norm(g)
        kind = iszero(τ) ? :coast : τ == 1 ? :full : :interior
        if iszero(τ)
            # No normalization required on a coast / 惰行中の d は任意。
            @test arc.x[4, k + 1] == arc.x[4, k]
            @test switching > 0
            alignment = NaN
        else
            # Check the fourth variable BEFORE reusing the unit-direction replay.
            # 単位方向での再伝播の前に、噴射時の ρ が実際に1になったことを確認。
            @test u[4] == 1
            @test abs(norm(d) - 1) <= 4eps()
            @test arc.x[4, k + 1] < arc.x[4, k]
            alignment = norm(d + g / norm(g))
            @test norm(g) * alignment <= TIGHT.kkt_residual
            @test kind == :full ? switching < 0 : abs(switching) <= TIGHT.kkt_residual
        end
        push!(rows, (; k, kind, throttle = τ, dR = d[1], dT = d[2], dN = d[3], rho = u[4],
            d_norm = norm(d), norm_g = norm(g), b, switching, alignment,
            mass_drop_kg = M * (arc.x[4, k] - arc.x[4, k + 1])))
    end
    open(joinpath(dir, "case$i-direction.csv"), "w") do io
        foreach(r -> write_row(io, r), reverse(rows))
    end
    burning = filter(r -> r.kind != :coast, rows)
    return (; firing = length(burning), full = count(r -> r.kind == :full, rows),
        interior = count(r -> r.kind == :interior, rows), min_g = minimum(r.norm_g for r in rows),
        max_norm_error = maximum(abs(r.d_norm - 1) for r in burning),
        max_alignment = maximum(r.alignment for r in burning))
end

function test_commands()
    @test_throws DimensionMismatch four_case(1, :cartesian; u = zeros(3, 40))
    @test_throws ArgumentError four_case(1, :cartesian; u = repeat([.5, 0., 1.01, 0.], 1, 40))
    @test_throws ArgumentError four_case(1, :polar; weight = -1.)
    s = elements(EARTH)
    for i in 1:4
        p = only(four_case(i, :cartesian).phases)
        polar = only(four_case(i, :polar).phases)
        @test p.dynamics(s, [0., 0., 0., 0.], p.w, 1) == p.dynamics(s, [0., 0., 1., 0.], p.w, 1)
        for τ in (0., .3, 1.), ρ in (0., .7, 1.)
            u = [τ, .2, -.4, ρ]
            d = ρ * heading(u)
            y = p.dynamics(s, [τ; d], p.w, 1)
            @test y ≈ polar.dynamics(s, u, p.w, 1) atol = 1e-14
            @test y[4] == p.dynamics(s, [τ; heading(u)], p.w, 1)[4]
            @test y[4] == s[4] || τ > 0
            @test p.inequalities(s, [τ; d], p.w, 1)[1] ≈ ρ^2 - 1 atol = 1e-14
        end
    end
end
