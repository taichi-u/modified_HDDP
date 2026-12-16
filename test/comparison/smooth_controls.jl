# For a double integrator with symmetric control bounds the equality
# constraints reduce to sum(u)=0 and 0.0375 sum((N-k) u[k])=10.
# Odd symmetry about k=(N+1)/2 handles velocity. The remaining Lagrange
# multiplier is a scalar. Solve its monotone position equation by bisection.
function integrator_reference(n,limit,smoothing)
    w=collect((n-1)/2:-1:-(n-1)/2)
    threshold=limit/hypot(limit,sqrt(smoothing))
    function input(y)
        abs(y)>=threshold && return copysign(limit,y)
        sqrt(smoothing)*y/sqrt(1-y^2)
    end
    lo,hi=0.,2.
    for _ in 1:80
        t=(lo+hi)/2
        if .0375dot(w,input.(t .* w)) < 10
            lo=t
        else
            hi=t
        end
    end
    return input.(((lo+hi)/2) .* w)
end

@testset "Double integrator with smoothed fuel and bounded controls" begin
    H=HybridDifferentialDynamicProgramming
    for (n,lim,sm) in ((39,1.,1e-6),(39,1.,1e-8),(40,.9,1e-4))
        m=DoubleIntegrator(eps=sm,max_thrust=lim)
        u=integrator_reference(n,lim,sm)
        J=sum(hypot.(u,sqrt(sm)))
        @test abs(sum(u)) < 1e-12
        @test .0375dot(n .- (1:n),u) ≈ 10. atol=1e-8
        for dir in (:forward,:backward,:split)
            split=dir==:split
            phases=split ? [ShootingPhase(m,zeros(1,20)),ShootingPhase(m,zeros(1,n-20);direction=:backward)] :
                           [ShootingPhase(m,zeros(1,n);direction=dir)]
            start=[-10.,0.]
            nodes=split ? [start,[StaticParameter(:x,-4.),StaticParameter(:v,1.)],zeros(2)] :
                          [start,zeros(2)]
            f=MultiPhaseProblem(phases,nodes)
            st,t,z=solve_shooting(f;is_silent=true)
            @test st==:solved
            @test last(t,:stationarity_gap)[2]<1e-8
            @test norm(z.residual,Inf)<1e-9
            commands=vec(hcat((a.u_all for a in z.phases)...))
            @test maximum(abs,commands)<=lim
            @test maximum(abs,commands-u)<1e-7
            @test abs(z.cost-J)<1e-7
            @test all(a->a.policy.method==:linearized,z.phases)
        end
    end
    for dir in (:forward,:backward)
        arc=ShootingPhase(DoubleIntegrator(max_thrust=.5),zeros(1,39);direction=dir)
        f=MultiPhaseProblem([arc],[[-10.,0.],zeros(2)])
        st,t,z=solve_shooting(f;is_silent=true,max_minor_iter=8)
        @test st!=:solved && norm(z.residual,Inf)>1e-3
        @test maximum(abs,only(z.phases).u_all)<=.5
    end
    @testset "Mixed stage costs and a shared boundary" begin
        params=(;a_mat=Matrix{Float64}(I,2,2),b_mat=[0.,1.])
        for dir in (:forward,:backward)
            a=ShootingPhase(LQR(;params...),zeros(1,1);direction=dir)
            b=ShootingPhase(DoubleIntegrator(;params...),zeros(1,1);direction=dir)
            f=MultiPhaseProblem([a,b],[[0.,0.],[0.,StaticParameter(:v,.65;scale=1.)],[0.,1.]])
            st,t,z=solve_shooting(f;is_silent=true)
            u,v=map(q->only(q.u_all),z.phases)
            @test st==:solved
            @test u+v ≈ 1. atol=1e-9
            @test z.parameters.v ≈ u atol=1e-9
            @test 2u ≈ v/hypot(v,.001) atol=3e-8
            @test z.cost ≈ u^2+hypot(v,.001) atol=1e-12
        end
    end
    @testset "Implicit control derivative and signed dual" begin
        m=DoubleIntegrator(eps=1e-6,cu=1.4)
        for r in (0.,-.5,1.,-1.2,3.),scale in (.5,1.,2.)
            u,d=Comparison.smooth_control(r,m.params,scale)
            @test u ≈ -first(Comparison.smooth_control(-r,m.params,scale)) atol=1e-14
            @test clamp(r-scale*1.4u/hypot(u,.001),-1.,1.) ≈ u atol=2e-12
            hi,lo=(first(Comparison.smooth_control(r+step,m.params,scale)) for step in (1e-7,-1e-7))
            @test (hi-lo)/2e-7 ≈ d atol=1e-8
        end
        arc=ShootingPhase(m,zeros(1,4);direction=:backward)
        f=MultiPhaseProblem([arc],[zeros(2),zeros(2)])
        layout=Comparison.ShootingLayout(f)
        v=[.2,-.3,.4,1.]
        K=[.3 -.4 .1 .7; .3 -.1 .7 -.2]
        y=[.6,-.2]
        b=[.1,.5]
        fun=w->Comparison.shooting_dual(f,layout,w,v,K,b,.5)
        _,u,e,M=fun(y)
        for j in 1:2
            step=zeros(2)
            step[j]=1e-6
            hi,lo=fun(y+step),fun(y-step)
            @test -e[j] ≈ (hi[1]-lo[1])/2e-6 atol=1e-8
            @test -M[:,j] ≈ (hi[3]-lo[3])/2e-6 atol=1e-8
        end
    end
end
