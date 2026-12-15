# Spectrum with respect to [r/R*, v/V*]. Use a fixed tolerance to report numerical rank.
# 無次元化した6状態に対する終端ヤコビアン。目標円軌道とその近傍を比較。
function terminal_check(dir)
    scale = [fill(R_TARGET, 3); fill(V_TARGET, 3)]
    open(joinpath(dir, "jacobian.csv"), "w") do io
        for e in (0., 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, .1)
            # Periapsis on an ellipse with a = R_TARGET / 長半径を固定した楕円の近点
            x = local_state([1., e, 0., 1.])
            y = x[1:6] ./ scale
            for mode in (:paper, :relative, :split)
                function constraint(y)
                    state = [y .* scale; 1.]
                    mode == :paper && return circular(state)
                    mode == :relative && return circular(state) ./ [R_TARGET, 1.]
                    return elements(state)[1:3] - [1., 0., 0.]
                end
                G = ForwardDiff.jacobian(constraint, y)
                s = svdvals(G)
                r = rank(G; atol = 1e-12)
                if iszero(e)
                    @test r == (mode == :split ? 3 : 1)
                end
                @test norm(constraint(y)) ≈ (mode == :split ? e : e^2) atol = 1e-14
                write_row(io, (; eccentricity = e, mode, rows = size(G, 1), rank = r,
                    smax = first(s), smin = last(s), condition = r < length(s) ? Inf : first(s)/last(s),
                    penalty_at_sigma1 = sum(abs2, constraint(y))))
            end
        end
    end
end

# J, λᵢψᵢ and σψᵢ², in units of the initial mass. Zero running cost.
# 初期質量で無次元化した消費量・乗数項・ペナルティ項。区間費用はゼロ。
function log_terms(io, i, label, x, λ, σ, paper)
    a, c, b, m = elements(x)
    Δa, e² = circular(x)
    ψ = paper ? [Δa, e², 0.] : [a - 1, c, b]
    @test Δa ≈ R_TARGET * (a - 1) atol = 1e-13
    @test e² ≈ c^2 + b^2 atol = 1e-14
    J = 1 - m
    dual, penalty = λ .* ψ, σ .* ψ.^2
    merit = J + sum(dual) + sum(penalty)
    write_row(io, (; case_id = i, label, mass_kg = M * m, da_km = Δa * L, eccentricity = sqrt(e²),
        J, sigma = σ, psi1 = ψ[1], psi2 = ψ[2], psi3 = ψ[3], lambda1 = λ[1], lambda2 = λ[2],
        lambda3 = λ[3], dual1 = dual[1], dual2 = dual[2], dual3 = dual[3],
        penalty1 = penalty[1], penalty2 = penalty[2], penalty3 = penalty[3], merit))
    return merit
end

function seed_terms(io, i)
    prob = multirev_case(REV_CASES[i])
    z = last(solve(prob; max_minor_iter = 0))
    x = only(z.phases).x[:, end]
    log_terms(io, i, :original, x, zeros(3), .001, true)
    log_terms(io, i, :original_split, x, zeros(3), 1., false)
    for ε in (.01, 0.)
        prob = reduced_case(i, ε)
        z = last(solve(prob; max_minor_iter = 0))
        x = local_state(only(z.phases).x[:, end])
        for frame in (:inertial, :rtn)
            alt = comparison_case(i, frame, :split, ε, spiral_seed(i), ones(3), 1., ones(3), ones(3))
            initial = last(solve(alt; max_minor_iter = 0))
            @test initial.f ≈ z.f atol = 1e-11
            @test initial.cost ≈ z.cost atol = 1e-11
            @test initial.residual ≈ z.residual atol = 1e-11
        end
        label = iszero(ε) ? :seed_physical : :seed_smooth
        score = log_terms(io, i, label, x, zeros(3), 1., false)
        @test score ≈ z.cost + z.f^2 atol = 1e-12
    end
end
