module SnapshotReview
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
include(joinpath(@__DIR__, "..", "..", "..", "comparison", "Comparison.jl"))
using .Comparison

function run(directory)
    BLAS.set_num_threads(1)
    mkdir(directory)
    results=Dict{String,Any}()
    @testset "Long-policy TOML and nominal parity" begin
        for (name,C,tmax) in (("twobody_traj_iniguess001",TwoBodyProblem,5.),
                ("twobodysundman_traj_optimal103",TwoBodySundman,.07),
                ("destiny_spiral_optimal203",DestinySpiral,.04))
            p=HDDP(C(control_formulation=:magnitude_relaxed_direction,max_thrust=tmax),
                   load_trjdata_from_toml(joinpath(pwd(),"data",name*".toml")))
            # Compare identical short runs. No convergence claim is made here.
            a=solve_reference(p;max_minor_iter=2,is_silent=true,record_policy=false)
            b=solve_reference(p;max_minor_iter=2,is_silent=true,record_policy=true)
            @test a[1]==b[1]
            @test all(k -> getfield(a[3],k)==getfield(b[3],k),(:x_all,:u_all,:p,:λ))
            s=b[3].policy
            @test s !== nothing && s.method==:linearized
            @test s.x_ref==b[3].x_all
            file=joinpath(directory,"policy-"*name*".toml")
            save_policy_to_toml(s,file)
            loaded=load_policy_from_toml(file)
            @test all(k -> getfield(s,k)==getfield(loaded,k),fieldnames(PolicySnapshot))
            results[name] = Dict("status"=>string(b[1]), "intervals"=>p.n_stage,
                "gamma_shape"=>collect(size(s.γ_all)), "snapshot_bytes"=>Base.summarysize(s),
                "toml_bytes"=>filesize(file))
        end
    end
    open(io->TOML.print(io,results;sorted=true),joinpath(directory,"summary.toml"),"w")
end

if abspath(PROGRAM_FILE)==@__FILE__
    run(only(ARGS))
end
end
