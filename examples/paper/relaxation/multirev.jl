# Part 2 Table 4, case 1. Check the true eccentricity and semimajor axis.
# 表4のケース1。無次元の二乗離心率だけでなく離心率と長半径の誤差を出力する。
include(joinpath(@__DIR__, "orbits.jl"))

const REV_LOOSE = (; ROUGH..., kkt_residual = .003)
const REV_REFINE = (; expected_reduction = 1e-7, primal_feasibility = 1e-6,
                    kkt_residual = 1e-4, minimum_reduced_eigenvalue = 1e-11)

function rev_trial(io, label, ε, Δ, criteria, cap, previous = nothing)
    u = λ = nothing
    if !isnothing(previous)
        arc = only(previous.phases)
        u, λ = copy(arc.u), arc.λ
        for q in eachcol(u)
            q ./= max(1., norm(q))
        end
    end
    # ε = 0 is used only from a seed with every q nonzero / 全区間で非ゼロの初期値からのみ開始。
    if iszero(ε)
        @test minimum(norm, eachcol(u)) > 0
    end
    status, trace, z = solve(cartesian(1, ε; u, λ); σ = 1., Δ_ini = Δ, Δ_max = .1, ϵ2 = .5,
        cutoff = iszero(ε) || criteria == REV_REFINE ? 1e-11 : 1e-8, safeguards = true,
        max_minor_iter = cap, optimality = criteria)
    report = diagnostics(1, status, trace, z)
    arc = only(z.phases)
    physical = last(solve(cartesian(1, 0.; u = arc.u); max_minor_iter = 0))
    x = only(physical.phases).x[:, end]
    da, e2 = circular(x)
    @test hypot(da, e2) ≈ physical.f
    @test x[7] * M >= report.mass_kg - 1e-8
    if iszero(ε)
        @test physical.f ≈ z.f
        @test minimum(norm, eachcol(arc.u)) > 0
    end
    row = (; label, epsilon = ε, radius = Δ, cap, report..., peak = maximum(norm, eachcol(arc.u)),
        replay_f = physical.f, replay_kg = x[7] * M, da_km = da * L, eccentricity = sqrt(e2))
    write_row(io, row)
    println((; label, ε, status, report.checks, row.replay_f, row.da_km, row.eccentricity))
    flush(stdout)
    return status, z
end

function rev_study(dir)
    file = joinpath(dir, "multirev.csv")
    ispath(file) && error("existing file: $file")
    mkpath(dir)
    open(file, "w") do io
        status, z = rev_trial(io, :start, .01, .03, ROUGH, 500)
        @test z.termination_reason == :criteria_met
        for ε in (.007, 1e-4, 1e-5, 1e-6, 1e-8, 1e-10)
            status, z = rev_trial(io, :reduce, ε, .01, REV_LOOSE, 180, z)
            z.termination_reason == :criteria_met || error("case 1 stopped at ε=$ε ($status)")
        end
        status, trial = rev_trial(io, :zero, 0., .001, REV_LOOSE, 150, z)
        @test trial.termination_reason == :criteria_met
        @test trial.f < 1.5e-4
        check_policy(dir, "rev1-zero", trial)
        rev_trial(io, :zero_strict, 0., .001, REV_REFINE, 500, z)
        status, fine = rev_trial(io, :refine, 1e-10, .01, REV_REFINE, 1600, z)
        @test fine.f < trial.f
        fine.termination_reason == :criteria_met && check_policy(dir, "rev1-refine", fine)
        for (label, criteria) in ((:recheck, REV_LOOSE), (:recheck_strict, REV_REFINE))
            status, finish = rev_trial(io, label, 0., .0003, criteria, 400, fine)
            finish.termination_reason == :criteria_met && check_policy(dir, "rev1-$label", finish)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    @testset "Case 1 continuation and eccentricity" begin
        rev_study(only(ARGS))
    end
end
