# Run from the repository root, using the project and its resolved dependencies.
# The baseline in before.toml was measured on d4c3f39.
using HybridDifferentialDynamicProgramming, Test, LinearAlgebra, TOML
const root = normpath(joinpath(@__DIR__, "..", "..", ".."))
const data = joinpath(root, "data")
const baseline = TOML.parsefile(joinpath(@__DIR__, "before.toml"))
const measured = Dict{String,Any}()

function measure(tag, model, input; options...)
    st, t, z = solve(HDDP(model, input); options..., is_silent=true)
    xf = z.x_all[:, end]
    err = norm(phase_constraint_func(model, xf, z.p), Inf)
    cost = last(t, :cost)[2]
    peak = maximum(abs, z.u_all)
    predicted = dynamics_func(model, z.x_all[:, 1:end-1], z.u_all, NaN, z.p)
    dyn = maximum(abs, predicted - z.x_all[:, 2:end])
    recomputed = sum(stage_cost_func(model, z.x_all, z.u_all, NaN, z.p)) + phase_cost_func(model, xf, z.p)
    old = baseline[tag]
    dx = maximum(abs, vec(z.x_all) - old["state"])
    du = maximum(abs, vec(z.u_all) - old["u"])
    println(tag, "  J=", cost, "  maximum |dx|=", dx, "  maximum |du|=", du,
            "  terminal=", err, "  peak=", peak, "  attempts=", length(t[:cost])-1)
    @test st == :solved
    @test dyn < 1e-12
    @test cost ≈ recomputed atol=1e-12
    @test err < get(options, :tol_feasible, 1e-10)
    @test peak <= model.params.max_thrust + 1e-10
    if tag == "bound"
        c = (10 / (2 * .15 * .25) - .8 * sum(12:19)) / sum(abs2, 1:11)
        target = clamp.(c .* (19:-1:-19), -.8, .8)
        @test vec(z.u_all) ≈ target atol=1e-8
        @test cost ≈ sum(abs2, target) atol=1e-10
        @test old["peak"] > peak
    else
        @test cost ≈ old["cost"] atol=1e-10
        @test dx < (tag == "lqr" ? 1e-10 : 1e-5)
        @test du < (tag == "lqr" ? 1e-10 : 1e-5)
    end
    measured[tag] = Dict("cost"=>cost, "error"=>err, "peak"=>peak, "trace"=>length(t[:cost]),
                         "state"=>vec(z.x_all), "u"=>vec(z.u_all), "dyn"=>dyn, "status"=>string(st))
    return z
end

@testset "Compare with d4c3f39 and the bounded analytic solution" begin
    init = load_trjdata_from_toml(joinpath(@__DIR__, "../../../examples/analytical/lqr/iniguess001.toml"))
    cfg = load_config_from_toml(joinpath(@__DIR__, "../../../examples/analytical/lqr/hddp001.toml"))
    z = measure("lqr", LQR(), init; cfg...)
    println("State change norm = ", norm(z.x_all .- z.x_all[:, 1]))
    measure("bound", LQR(cxf=[.1,.1],max_thrust=.8), init; max_minor_iter=1000,
            trust_region=(; Δ_ini=1.e5), forward=(; is_saturated=false))
    other = load_trjdata_from_toml(joinpath(@__DIR__, "../../../examples/analytical/double_integrator/iniguess001.toml"))
    d = measure("double", DoubleIntegrator(), other; max_minor_iter=1000)
    measure("reopt", DoubleIntegrator(), generate_trjdata(d; title="Reoptimization"))
    for x in ([-1e-8, 0.], [1e-8, 0.], [6.85e-8, -1e-8])
        ini = deepcopy(init)
        ini["phase"][1]["state_node"] = x
        st, t, sol = solve(HDDP(LQR(), ini); is_silent=true)
        r = norm(sol.x_all[:, end], Inf)
        @test st == :solved && r < 1e-10
        println(x, "  terminal=", r, "  checks=", length(t[:cost]))
    end
end

if "--save" in ARGS
    open(joinpath(@__DIR__, "after.toml"), "w") do io
        TOML.print(io, measured; sorted=true)
    end
end
