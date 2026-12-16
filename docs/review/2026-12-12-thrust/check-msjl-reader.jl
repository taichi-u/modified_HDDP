# Optional: pass MSJL f978752, then optionally the check-msjl-examples output directory.
# Only the public example files in this repository are used as inputs.
module MSJLReaderCheck
using HybridDifferentialDynamicProgramming, Test, LinearAlgebra, TOML
const H = HybridDifferentialDynamicProgramming
const data = normpath(joinpath(@__DIR__,"..","..","..","examples", "missions", "two_arc_rendezvous"))

# Isolate the reference control functions and TOML reader. The full module
# also loads a debugger, SPICE, plotting and nonlinear solver dependencies.
# Verify both files before evaluating the reference's code.
module MultipleShooting
using LinearAlgebra, SHA
function reference_source(name, digest)
    path = joinpath(abspath(ARGS[1]),"src","util",name)
    source = replace(read(path,String),"\r\n"=>"\n")
    bytes2hex(sha256(source)) == digest ||
        error("Expected the MSJL reader at f978752, file $name differs")
    return path, source
end

length(ARGS) in (1, 2) || error("Pass the root of an MSJL checkout at f978752 and optional results")
let
    controls, impl = reference_source("control_formulation.jl",
        "fd32211fbc6285ef65d530061e11d77082a4d7d427c3ce7bef2f123a12906908")
    utils, source = reference_source("trjopt_util.jl",
        "6d81d5e5052ce7f599f6936047444dd1db26fe22dee22f517be8832fccae25c3")
    # Skip 'using Infiltrator' and stop before build_dynsys.
    lines = split(source,'\n')
    @assert startswith(lines[416],"function build_dynsys")
    include_string(@__MODULE__,impl,controls)
    include_string(@__MODULE__,join(lines[2:415],"\n"),utils)
end
end
const MS = MultipleShooting

function roundtrip(case)
    cartesian = case in (:legacy,:cartesian_rows,:cartesian_back)
    file = joinpath(data,cartesian ? "config001.toml" : "config-native001.toml")
    settings = joinpath(data,case in (:cartesian_rows,:cartesian_back) ? "hddp001.toml" : "hddp-native001.toml")
    config = H.msjl_toml(file)
    aux = MS.initialize_auxdata(config,Vector{Dict{String,Any}}(config["phase"]))
    guess = H.msjl_toml(joinpath(data,"iniguess001.toml"))
    phase = only(guess["phase"])
    if case in (:cartesian_back,:native_back)
        phase["control_formulation"] = "magnitude_relaxed_direction"
        phase["control_fwd"] = [.25,0.,0.,0.,0.,.25]
        phase["native_control_fwd"] = [.5,1.,0.,0., .5,0.,0.,1.]
        phase["tau_back"] = [0.,1.]
        phase["tof_back"] = -900.
        phase["control_back"] = [.1,0.,0.]
        phase["native_control_back"] = [.4,.5,0.,0.]
    elseif case in (:slack,:coast)
        phase["control_formulation"] = "magnitude_relaxed_direction"
        phase["native_control_fwd"] = [0.,.1,-.3,.5, case == :slack ? .5 : 0.,0.,.5,0.]
        phase["control_fwd"] = [0.,0.,0.,case == :slack ? .125 : 0.,0.,0.]
    elseif case in (:backward,:column)
        phase["tau_back"] = [0.,.5,1.]
        phase["tof_back"] = -10.
        phase["control_back"] = [0.,.2,0.,.1,0.,.1]
        case == :column && (phase["physical_control_layout"] = "column_major")
    elseif case in (:rows,:rows_column,:cartesian_rows)
        phase["control_fwd"] = [[.1,.2],[-.03,.04],[.01,-.02]]
        phase["tau_back"] = [0.,.25,1.]
        phase["tof_back"] = -10.
        phase["control_back"] = [[.1,0.],[0.,.2],[.05,0.]]
        case == :rows_column && (phase["physical_control_layout"] = "column_major")
    elseif case == :integers
        phase["tau_fwd"] = [0,1]
        phase["control_fwd"] = [.1,-.03,.01]
        phase["tau_back"] = [0,1]
        phase["tof_back"] = -600.
        phase["control_back"] = [.1,0.,.05]
    end
    mktempdir() do dir
        input = joinpath(dir,"case.toml")
        open(io -> TOML.print(io,guess),input,"w")
        c = load_msjl_case(file,input,settings)
        q = c.problem.u_all_guess
        parsed = TOML.parsefile(input)
        # Feed the reference reader its typed in-memory representation
        # for cases its own TOML path does not support. Always check the
        # actual unmodified serialized output independently below.
        if case in (:rows,:rows_column,:cartesian_rows)
            @test parsed["phase"][1]["control_fwd"] isa Vector{Any}
            if cartesian
                @test_throws AssertionError MS.validate_phase_variables(MS.build_phase_variables(parsed,aux))
            else
                @test_throws MethodError MS.build_phase_variables(parsed,aux)
            end
            parsed = guess
        elseif case == :integers
            @test_throws ErrorException MS.validate_phase_variables(MS.build_phase_variables(parsed,aux))
            for key in ("tau_fwd","tau_back")
                parsed["phase"][1][key] = Float64.(phase[key])
            end
        end
        original = MS.build_phase_variables(parsed,aux)
        MS.validate_phase_variables(original)
        model, x = c.problem.model, c.problem.x0
        @test MS.physical_thrust(original[1]["control_fwd"],aux[1]) ≈ c.force .* cartesian_thrust(model,q)
        if !cartesian
            @test q ≈ original[1]["control_fwd"]
            for u in eachcol(q)
                params = H.make_propagator(model,[x;u],true).kwargs
                T, h = MS.thrust_and_massflow(u,aux[1])
                F, flow = H.Dynamics.thrust_and_flow(u,params)
                @test T ≈ F
                @test h ≈ flow
                A,_ = H.Dynamics.time_partials!(zeros(11),[x;u],params)
                @test A[1:7,8:11] ≈ MS.control_partials(x[7],u,h,aux[1]) atol=1e-14
                @test A[4:6,8:11] .* x[7] ≈ last(MS.thrust_control_jacobian(u,aux[1]))
            end
        end
        if case in (:native,:legacy)
            st,t,z = solve(c.problem;c.options...)
            @test is_converged(st)
        else
            st,t,z = solve(c.problem;max_minor_iter=0,is_silent=true)
            @test st == :max_iterations
        end
        files = save_msjl_result(c,st,t,z,joinpath(dir,"output"))
        d = TOML.parsefile(files.supplement)["diagnostics"]
        @test abs(d["mass_balance_error_kg"]) < 5e-12
        @test d["coast_mass_loss_kg"] == 0.0
        case == :slack && (@test d["relaxation_gap_kg"] > 0.)
        saved = load_msjl_case(file,files.guess,files.supplement)
        @test saved.problem.u_all_guess ≈ z.u_all
        saved_file = TOML.parsefile(files.guess)
        fields = only(saved_file["phase"])
        @test fields["tau_fwd"] isa Vector{Float64}
        @test fields["control_fwd"] isa Vector{Float64}
        @test fields["tau_fwd"] == phase["tau_fwd"]
        @test fields["tau_back"] == phase["tau_back"]
        out = MS.build_phase_variables(saved_file,aux)
        MS.validate_phase_variables(out)
        @test MS.physical_thrust(out[1]["control_fwd"],aux[1]) ≈ cartesian_thrust(model,z.u_all)*c.force
        @test out[1]["control_back"] ≈ original[1]["control_back"]
        if case in (:cartesian_back,:native_back)
            @test fields["native_control_back"] == phase["native_control_back"]
            @test vec(MS.physical_thrust(out[1]["control_back"],aux[1])) == [.1,0.,0.]
            bad = deepcopy(guess)
            only(bad["phase"])["native_control_back"] = [.4,0.,.5,0.]
            alternate = MS.build_phase_variables(bad,aux)
            @test vec(MS.physical_thrust(alternate[1]["control_back"],aux[1])) == [0.,.1,0.]
            open(io->TOML.print(io,bad),input,"w")
            @test_throws ArgumentError load_msjl_case(file,input,settings)
        end
        !cartesian && (@test out[1]["control_fwd"] == z.u_all)
    end
end

@testset "MSJL reference reader and force law f978752" verbose=true begin
    for case in (:native,:legacy,:coast,:slack,:backward,:column,:rows,:rows_column,:cartesian_rows,:integers,
                 :cartesian_back,:native_back)
        @testset "$case" begin
            roundtrip(case)
        end
    end
end

if length(ARGS) == 2
    include(joinpath(@__DIR__, "../../../scripts/msjl-examples.jl"))
    @testset "MSJL reads every input and returned guess" begin
        for e in MSJLExamples.example_catalog
            @testset "$(e.title)" begin
                dir = joinpath(ARGS[2], e.id)
                cfg = TOML.parsefile(joinpath(dir, "config001.toml"))
                aux = MS.initialize_auxdata(cfg, Vector{Dict{String, Any}}(cfg["phase"]))
                for path in (dir, joinpath(dir, "result"))
                    doc = TOML.parsefile(joinpath(path, "iniguess001.toml"))
                    arcs = MS.build_phase_variables(doc, aux)
                    MS.validate_phase_variables(arcs)
                    @test length(arcs) == length(aux)
                    for (i, arc) in enumerate(arcs), side in ("fwd", "back")
                        ph = doc["phase"][i]
                        key = "control_" * side
                        u = arc[key]
                        isempty(u) && continue
                        F = MS.physical_thrust(u, aux[i])
                        @test vec(permutedims(F)) ≈ ph[key] atol=1e-14
                        @test arc["tau_" * side] == ph["tau_" * side]
                        @test arc["tof_" * side] == ph["tof_" * side]
                        if haskey(ph, "native_" * key)
                            @test vec(u) == ph["native_" * key]
                        end
                    end
                end
            end
        end
    end
end
end
