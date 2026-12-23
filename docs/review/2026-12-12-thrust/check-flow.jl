# Isolate mass-flow smoothing from the choice of optimizer. Use the same
# physical forces, grid, target and initial state for each pair of rollouts.
module FixedCommands
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML

const data = normpath(joinpath(@__DIR__, "..", "..", "..", "data"))

function replay(input, formulation, forces_N)
    model = TwoBodyProblem(; input.model.params..., control_formulation=formulation)
    p = model.params
    scale = 1000 * p.msf * p.lsf / p.tsf^2
    guess = Dict("phase"=>[Dict("state_node"=>copy(input.x0), "static_param"=>input.p,
        "control_fwd"=>collect.(eachrow(forces_N ./ scale)),
        "lagrange_multiplier"=>zeros(6))])
    problem = HDDP(model, guess)
    @test problem.x0 == input.x0 && p.xf_target == input.model.params.xf_target
    st, _, z = solve(problem; max_minor_iter=0, is_silent=true)
    @test st == :max_minor_iter
    h = thrust_history(model, z)
    @test maximum(abs, h.components_N - forces_N) < 1e-14
    @test maximum(abs, h.predicted_mass_used_kg - h.mass_used_kg) < 1e-10
    r = phase_constraint_func(model, z.x_all[:,end], z.p)
    return h, sum(h.mass_used_kg), norm(r, Inf), norm(r[1:3], Inf) * p.lsf
end

function compare(root, name)
    msjl = startswith(name, "msjl")
    if msjl
        base = joinpath(@__DIR__, "../../../examples/missions/two_arc_rendezvous")
        input = load_msjl_case(joinpath(base,"config001.toml"), joinpath(base,"iniguess001.toml"),
                               joinpath(base,"hddp001.toml")).problem
    else
        input = HDDP(TwoBodyProblem(), load_trjdata_from_toml(joinpath(data,"twobody_traj_iniguess001.toml")))
    end
    rows = readlines(joinpath(root,name,"thrust.csv"))[2:end]
    csv = hcat((parse.(Float64, split(line, ',')) for line in rows)...)
    force = csv[3:5,:]
    @test size(force,2) == input.n_stage
    three, m3, r3, x3 = replay(input, :cartesian, force)
    four, m4, r4, x4 = replay(input, :magnitude_relaxed_direction, force)
    @test three.elapsed_s == four.elapsed_s == [0.; csv[2,:]]
    @test csv[1,:] == three.elapsed_s[1:end-1]
    @test four.magnitude_N ≈ four.flow_equivalent_N atol=1e-14
    @test (endswith(name,"native") ? m4 : m3) ≈ sum(csv[8,:]) atol=1e-9
    @test m3 > m4 > 0
    off = iszero.(csv[6,:])
    @test all(iszero, four.mass_used_kg[off])
    # Independent SI expression with the original Cartesian smoothing
    # constant in N². Rationalize the subtraction near full thrust.
    epsilon = msjl ? 1e-3 : 1e-8
    exhaust = (msjl ? 9.81 : 9.8) * 2000
    f = norm.(eachcol(force))
    extra = (csv[2,:]-csv[1,:]) .* epsilon ./ ((sqrt.(f.^2 .+ epsilon) .+ f) .* exhaust)
    @test maximum(abs, three.mass_used_kg - four.mass_used_kg - extra) < 1e-10
    @test sum(extra) ≈ m3 - m4 atol=1e-9
    if !msjl
        source_is_native = endswith(name, "native")
        @test (source_is_native ? r4 : r3) < 1e-7
        @test (source_is_native ? r3 : r4) > 1e-7
        @test (source_is_native ? x3 : x4) > 200
    end
    if name == "transfer-native"
        @test count(off) == 17
        @test sum(extra[off])*1000 ≈ 65.3447388 atol=1e-6
        @test sum(extra[.!off])*1000 ≈ 0.0143337 atol=1e-6
    end
    return Dict("intervals"=>length(rows), "zero_intervals"=>count(off),
        "cartesian_used_kg"=>m3, "native_used_kg"=>m4,
        "cartesian_residual_inf_scaled"=>r3, "native_residual_inf_scaled"=>r4,
        "cartesian_position_inf_km"=>x3, "native_position_inf_km"=>x4,
        "extra_g"=>1000 * sum(extra), "extra_zero_g"=>1000 * sum(extra[off]),
        "extra_powered_g"=>1000 * sum(extra[.!off]))
end

function compare_flows(root, output=nothing)
    !isnothing(output) && ispath(output) && throw(ArgumentError("choose a new output file"))
    result = Dict{String,Any}()
    @testset "Same physical commands with two mass laws" begin
        for name in ("transfer-native", "transfer-cartesian", "msjl-native", "msjl-cartesian")
            @testset "$name" begin
                result[name] = compare(root,name)
            end
        end
    end
    TOML.print(stdout, result; sorted=true)
    isnothing(output) || open(io -> TOML.print(io,result;sorted=true),output,"w")
    return result
end

if abspath(PROGRAM_FILE) == @__FILE__
    1 <= length(ARGS) <= 2 || throw(ArgumentError("pass the results directory and optional new TOML path"))
    compare_flows(ARGS...)
end
end
