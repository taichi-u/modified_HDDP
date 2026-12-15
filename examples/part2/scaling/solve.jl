# Multi-revolution HDDP homotopy. Keep every throttle and direction free.
# 多周回の平滑化継続。惰行と噴射の切替位置を指定しない。
include(joinpath(@__DIR__, "model.jl"))

const EXPLORE = (; expected_reduction = 1e-10, primal_feasibility = 1e-8, kkt_residual = 1e-7)

# Record the actual point, including failures. Do not reuse metrics of an earlier sweep.
# 返却点の未評価の指標は NaN とし、前の反復の指標を流用しない。
function summary_row(status, trace, z)
    @test z.method == :recursive_hddp
    if z.termination_reason == :criteria_met
        @test !isnothing(z.optimality)
        @test all(getproperty(z.optimality, k) <= v for (k, v) in pairs(z.criteria))
    end
    metric(k) = isnothing(z.optimality) ? NaN : getproperty(z.optimality, k)
    return (; status, z.termination_reason, z.failure_reason, z.quality, z.second_order,
            checks = length(trace), accepted = count(r -> r.accepted, trace),
        f = z.f, violation = z.violation, cost = z.cost, dual = z.dual, sigma_out = z.σ,
        expected = metric(:expected_reduction), primal = metric(:primal_feasibility),
        stationarity = metric(:stationarity), dual_feasibility = metric(:dual_feasibility),
        complementarity = metric(:complementarity), kkt = metric(:kkt_residual),
        curvature = metric(:minimum_reduced_eigenvalue))
end

function run_path(io, i; levels = 43, σ = 1., cap = 100, polish = 300)
    u, λ = nothing, zeros(3)
    for j in 0:(levels + 1)
        final = j == levels + 1
        ε = final ? 0. : .01 * .7^j
        Δ = .01
        prob = reduced_case(i, ε; u, λ)
        status, trace, z = solve(prob; σ, Δ_ini = Δ, Δ_max = .1, ϵ2 = .5, cutoff = 1e-12,
            safeguards = true, max_minor_iter = final ? polish : cap, record_policy = final,
            optimality = final ? TIGHT : EXPLORE)
        arc = only(z.phases)
        peak = maximum(arc.u[1, :])
        @test all(>(0.), arc.x[4, :])
        @test z.f ≈ norm(arc.x[1:3, end] - [1., 0., 0.]) atol = 1e-14
        report = summary_row(status, trace, z)
        row = (; case_id = i, step = j, epsilon = ε, radius = Δ, sigma = σ,
            mass_kg = M * arc.x[4, end], peak, report...)
        write_row(io, row)
        println((; i, j, ε, status, report.checks, row.mass_kg, z.f, report.kkt))
        flush(stdout)
        final && return status, z
        # A finite intermediate point may initialize the next stage. It is not a solution.
        # 中間段が停止しても返却点を初期推定に使う。収束数には含めない。
        u = arc.u
        λ = arc.λ
    end
end
