# Compare the current implementation with the six Cartesian propagations
# and two-stage optimization recorded before this change (46a4447).
using HybridDifferentialDynamicProgramming, LinearAlgebra, Test, TOML
const H = HybridDifferentialDynamicProgramming

function compare_cartesian()
    reference = TOML.parsefile(joinpath(@__DIR__,"cartesian-46a4447.toml"))
    x = [1.,.01,.2,.05,.95,-.2,1.]
    @testset "Cartesian states and derivatives at 46a4447" begin
        for (name,C) in (("time",TwoBodyProblem), ("sundman",TwoBodySundman), ("spiral",DestinySpiral))
            m = C(;lsf=1e5, tsf=1e5, msf=1e3, Δt=.03, Δν=.03, μ=1., isp=.02, max_thrust=.1)
            for (tag,u) in (("coast",zeros(3)), ("powered",[.01,-.02,.03]))
                ref = reference[name*"_"*tag]
                y = dynamics_func(m,x,u,NaN,Float64[])
                d = dynamics_func_diff(m,x,u,NaN,Float64[],H.DiffFxup(7,3,0,1))
                errors = (maximum(abs,y-ref["x"]),
                    maximum(abs,vcat(vec(d.dx),vec(d.du))-ref["jac"]),
                    maximum(abs,vcat(vec(d.dxx),vec(d.dxu),vec(d.duu))-ref["hess"]))
                println(name," / ",tag,"   max errors (state, Jacobian, Hessian) = ",errors)
                @test errors[1] < 1e-12
                @test errors[2] < 1e-12
                @test errors[3] < 1e-12
            end
        end
        root = joinpath(@__DIR__,"..","..","..","examples", "missions", "two_arc_rendezvous")
        c = load_msjl_case(joinpath(root,"config001.toml"),joinpath(root,"iniguess001.toml"),
                           joinpath(root,"hddp001.toml"))
        st,t,z = solve(c.problem;c.options...)
        ref = reference["msjl"]
        @test string(st) == ref["status"] == "solved"
        @test vec(z.x_all) ≈ ref["x"] atol=1e-11
        @test vec(z.u_all) ≈ ref["u"] atol=1e-11
        @test last(t,:cost)[2] ≈ ref["cost"] atol=1e-11
        @test last(t,:phase_constraint)[2] ≈ ref["residual"] atol=1e-11
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare_cartesian()
end
