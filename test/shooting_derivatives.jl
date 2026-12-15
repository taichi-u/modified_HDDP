@testset "Derivatives of the complete shooting residual and merit" begin
    H=HybridDifferentialDynamicProgramming
    function finite_difference(f,y,h=2e-6)
        hcat(map(eachindex(y)) do j
            d=zeros(length(y))
            d[j]=h
            (f(y+d)-f(y-d))/(2h)
        end...)
    end
    for dir in (:forward,:backward), native in (false,true)
        model=TwoBodyProblem(μ=.8,lsf=20.,tsf=4.,msf=2.,isp=12.,g0=1.,max_thrust=.12,
            control_formulation=native ? :magnitude_relaxed_direction : :cartesian)
        controls=native ? [.4 .55; .4 .5; -.5 .3; .2 -.2] : [.04 .05;-.03 .02;.03 -.03]
        tm=StaticParameter(:T,1.3;lower=.1)
        t0=StaticParameter(:epoch,80.;scale=3.)
        m0=StaticParameter(:start,8.;lower=1.)
        mf=StaticParameter(:finish,7.99;lower=1.)
        v0=StaticParameter(:v0,1.)
        vf=StaticParameter(:vf,1.2)
        x=StaticParameter(:shared,20.)
        a=ShootingPhase(model,controls;direction=dir,duration_s=tm)
        f=MultiPhaseProblem([a],[[x,5.,3.,v0,4.,3.,m0],[x,4.,2.,vf,4.,2.,mf]];
            epoch_s=t0,objective=b->.1*b.p.start*b.p.T+b.p.v0*b.p.vf,
            equalities=b->[b.epoch_s[end]-82.,b.p.finish^2-b.p.start])
        layout=Comparison.ShootingLayout(f)
        y=copy(layout.y0)
        z=Comparison.shooting_rollout(f,layout,y)
        G,g=Comparison.shooting_derivatives(f,layout,y,z)
        numeric=finite_difference(y) do v
            point=Comparison.shooting_rollout(f,layout,v)
            [point.cost;point.residual]
        end
        @test maximum(abs,g-numeric[1,:]) < 2e-8
        @test maximum(abs,G-numeric[2:end,:]) < 2e-8
        @test norm(g[layout.controls[1]])>0
        @test norm(G[:,f.index[:T]])>0 && norm(G[:,f.index[:epoch]])>0
        @test norm(G[:,f.index[:shared]])>0
        # Test the Schur matrix at a smooth point of a nontrivial projection.
        y[end-1]=1.1
        K=reshape(sin.(1.:3length(y)),3,length(y))
        b=ones(3)
        λ=[.1,-.1,.3]
        dual=w->Comparison.shooting_dual(f,layout,w,y,K,b)
        val,d,e,M=dual(λ)
        @test all(isfinite,d) && isfinite(val)
        @test M ≈ M' atol=1e-12
        @test eigmin(Symmetric(M)) > -1e-12
        @test M ≈ -finite_difference(w->dual(w)[3],λ) atol=1e-8
        @test e ≈ -vec(finite_difference(w->[dual(w)[1]],λ)) atol=1e-8
    end
    @testset "Different state scales and a common interface" begin
        form=:magnitude_relaxed_direction
        a=TwoBodyProblem(lsf=10.,tsf=1.,msf=1.,μ=0.,isp=1.,g0=1.,max_thrust=.001,control_formulation=form)
        b=TwoBodyProblem(lsf=20.,tsf=2.,msf=2.,μ=0.,isp=.5,g0=1.,max_thrust=.001,control_formulation=form)
        arcs=[ShootingPhase(m,zeros(4,2);direction=d,optimize_controls=false,duration_s=T)
            for (m,d,T) in ((a,:forward,2.),(b,:backward,3.))]
        mid=[StaticParameter(:rx,5.),0.,0.,1.,0.,0.,StaticParameter(:mass,3.;lower=1.)]
        f=MultiPhaseProblem(arcs,[[1.,0.,0.,1.,0.,0.,4.],mid,[6.,0.,0.,1.,0.,0.,4.]])
        st,t,z=solve_shooting(f;is_silent=true)
        @test st == :solved
        @test z.p ≈ [3.,4.] atol=1e-10
        @test z.epoch_s == [0.,2.,5.]
        @test z.phases[1].x_all[:,end].*Comparison.state_units(a) ≈ z.phases[2].x_all[:,1].*Comparison.state_units(b) atol=1e-10
        @test all(i->iszero(thrust_history(arcs[i],z,i).mass_used_kg),1:2)
    end
end
