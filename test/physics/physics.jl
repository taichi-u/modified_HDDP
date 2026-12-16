@testset "Physical consistency and workspace ownership" begin
    H = HybridDifferentialDynamicProgramming
    D = H.Dynamics
    @testset "Batch propagation and endpoint-only storage" begin
        a = [1., .15, .04, 0., .97, .22, 1.]
        b = [1., .14, .05, 0., .98, .21, 1.]
        for C in (TwoBodyProblem,TwoBodySundman,DestinySpiral),
            mode in (:cartesian,:magnitude_relaxed_direction)
            m = C(μ=1.,lsf=1e5,tsf=1e5,msf=1e3,isp=.02,Δν=.08,Δt=.08,
                  max_thrust=.1,control_formulation=mode)
            u = mode==:cartesian ? [.01 0.; -.02 0.; .03 0.] : [.4 0.;.6 0.;.8 0.;0. 1.]
            x=hcat(a,b)
            val=dynamics_func(m,x,u,0.,[])
            @test size(val)==(7,2)
            @test val==hcat((dynamics_func(m,x[:,k],u[:,k],0.,[]) for k in 1:2)...)
            @test dynamics_func(m,hcat(x,b),u,0.,[])==val
            @test size(dynamics_func(m,x[:,1:1],u[:,1:1],0.,[]))==(7,1)
            @test_throws DimensionMismatch dynamics_func(m,x[:,1:1],u,0.,[])
            @test_throws DimensionMismatch dynamics_func(m,x[1:6,:],u,0.,[])
            arc=H.make_propagator(m,[a;u[:,1]],false)
            @test !hasproperty(arc.kwargs,:d2η_dy2)
            full=D.propagate(arc)
            @test length(first(full))>1
            @test val[:,1]==full[2][1:7,end]
            n=size(u,1)
            df=dynamics_func_diff(m,x,u,0.,[],H.DiffFxup(7,n,0,2))
            _,_,f,s = D.propagate(H.make_propagator(m,[a;u[:,1]],true))
            @test df.dx[:,:,1] == f[1:7,1:7,end]
            @test df.dxu[:,:,:,1] == s[1:7,1:7,8:end,end]
        end
    end

    @testset "No terminal stage charge or undefined central force" begin
        m=DestinySpiral(r_min=.8,barrier_param=.03)
        x=[.91,.12,-.1,.1,.5,-.1,1.]
        X=repeat(x,1,4)
        X[1,4]=.62
        costs=stage_cost_func(m,X,zeros(3,3),0.,[])
        @test length(costs)==3
        @test costs==stage_cost_func(m,X[:,1:3],zeros(3,3),0.,[])
        @test all(==(H.spiral_barrier(m.params,x)),costs)
        f(y)=only(stage_cost_func(m,y,zeros(3,1),0.,[]))
        dl=stage_cost_func_diff(m,X,zeros(3,3),0.,[],H.DiffLxup(7,3,0,3))
        @test dl.dx[:,2] ≈ ForwardDiff.gradient(f,x) atol=1e-13
        @test dl.dxx[:,:,2] ≈ ForwardDiff.hessian(f,x) atol=1e-12
        @test_throws ArgumentError DestinySpiral(μ=0.)
        for C in (D.TwoBodyPropagator,D.TwoBodySundmanPropagator)
            @test_throws ArgumentError C([x;zeros(3)],(0.,.1);μ=-1.)
        end
    end

    @testset "Reuse of the projection buffers" begin
        y=[.01,.02]
        K=reshape(cos.(1.:32.),2,16)
        v=[.2,.3,-.2,.3, 0.,0.,0.,0., 1.4,1.,.1,.1, .8,.2,.2,.1]
        b=ones(2)
        obj,z,r,M=Comparison.thrust_dual(y,v,K,b)
        s=v-K'*y
        @test r ≈ K*z-b
        @test obj ≈ dot(s,z)-dot(z,z)/2+dot(b,y)
        @test M ≈ M' atol=1e-14
        @test eigmin(Symmetric(M)) >= -1e-14
        for k in 1:4:length(v)
            j=k:k+3
            @test z[j] == first(Comparison.project_thrust_cone(s[j]))
        end
        @test Comparison.thrust_dual(y,v,K,b)==(obj,z,r,M)
        # Changing the next evaluation must not modify an earlier result.
        stored=copy(z)
        Comparison.thrust_dual(-y,-v,K,b)
        @test z == stored
    end
end
