# The local subproblem uses a scalar proximal term on scaled parameters
# and controls. Eliminate all control columns by projection, then solve a
# dual system whose dimension is the number of matching equations.
function ball_project!(z,D,s,radius)
    r=norm(s)
    z .= s
    if r <= radius
        for i in axes(D,1)
            D[i,i]=1.
        end
    else
        z .*= radius/r
        for j in axes(D,2), i in axes(D,1)
            D[i,j]=radius/r*((i==j)-(s[i]/r)*(s[j]/r))
        end
    end
end

function control_blocks!(x, D, a, s)
    if a.model isa LinearModel
        # The scalar clamp is exact even when radius/r would round upward.
        lim=a.model.params.max_thrust
        x[1]=clamp(s[1],-lim,lim)
        D[1,1]=abs(s[1])<=lim
    elseif uses_throttle(a.model)
        project_thrust_cone!(x,D,s)
    else
        fill!(D,0.)
        ball_project!(x,D,s,1.)
    end
end

# Proximal subproblem for the smooth absolute-value stage cost. The exact
# curvature ranges from cu/sqrt(eps) to almost zero. A single gradient
# step size can then stall even after the boundary conditions are met.
function smooth_control(s, p, scale)
    r=abs(s)
    m=p.max_thrust
    a=p.cu*scale
    if r >= m+a*m/sqrt(m*m+p.eps)
        return copysign(m,s), 0.
    end
    lo,hi=0.,min(m,r)
    x=clamp(r-a,lo,hi)
    # The scalar first-order condition is strictly increasing. Keep a
    # bracket so a near-saturated iterate never leaves the control ball.
    for _ in 1:60
        h=sqrt(x*x+p.eps)
        d=1/(1+a*p.eps/h^3)
        f=x+a*x/h-r
        step=f*d
        abs(step) <= 4eps()*max(1.,x) && return copysign(x,s),d
        if f>0
            hi=x
        else
            lo=x
        end
        trial=x-step
        x=lo<trial<hi ? trial : (lo+hi)/2
    end
    return copysign(x,s),1/(1+a*p.eps/(x*x+p.eps)^1.5)
end

function shoot_project!(x, prob, layout, s, K=nothing, M=nothing, prox=nothing)
    # The extra arguments request the small Schur matrix K DΠ K'.
    for j in eachindex(layout.lower)
        lo,hi = layout.lower[j],layout.upper[j]
        x[j]=clamp(s[j],lo,hi)
        if !isnothing(K) && lo <= s[j] <= hi
            row=view(K,:,j)
            BLAS.ger!(1.,row,row,M)
        end
    end
    for (i,a) in enumerate(prob.phases)
        idx=layout.controls[i]
        isempty(idx) && continue
        nu=size(a.controls,1)
        D=zeros(nu,nu)
        W=isnothing(K) ? nothing : Matrix{Float64}(undef,size(K,1),nu)
        for j in first(idx):nu:last(idx)
            u=j:j+nu-1
            if !isnothing(prox) && a.model isa DoubleIntegrator
                p=a.model.params
                x[j],D[1,1]=smooth_control(s[j],p,prox.scale)
                prox.cost[]+=p.cu*sqrt(x[j]^2+p.eps)
            else
                control_blocks!(view(x,u),D,a,view(s,u))
            end
            if !isnothing(K)
                block=view(K,:,u)
                mul!(W,block,D)
                mul!(M,W,block',1.,1.)
            end
        end
    end
    return x
end

function shooting_dual(prob,layout,y,v,K,b,scale=nothing)
    s=v-K'*y
    M=zeros(length(y),length(y))
    prox=isnothing(scale) ? nothing : (;scale,cost=Ref(0.))
    z=shoot_project!(similar(s),prob,layout,s,K,M,prox)
    penalty=isnothing(prox) ? 0. : scale*prox.cost[]
    return dot(s,z)-dot(z,z)/2+dot(b,y)-penalty, z, K*z-b, M
end

function shoot_step(prob,layout,y,r,G,g,λ,weight,γ,active)
    v=y-g/weight
    # Treat the nonlinear control cost exactly inside the dual. Remove
    # only those gradient entries already accounted for by that cost.
    prox_scale=nothing
    for (i,a) in enumerate(prob.phases)
        a.model isa DoubleIntegrator && !isempty(layout.controls[i]) || continue
        prox_scale=inv(weight)
        idx=layout.controls[i]
        @views v[idx] .= y[idx]
    end
    multiplier=zeros(length(r))
    if isempty(active)
        prox=isnothing(prox_scale) ? nothing : (;scale=prox_scale,cost=Ref(0.))
        trial=shoot_project!(similar(v),prob,layout,v,nothing,nothing,prox)
    else
        dual=let scale=prox_scale
            (u,d,K,b)->shooting_dual(prob,layout,u,d,K,b,scale)
        end
        A,e,scale=G[active,:],r[active],γ[active]
        trial,w,err=project_terminal(v,A,y,e,λ[active]./weight,dual; extended=true, scale)
        multiplier[active] .= weight .* w
        # When a full correction is incompatible with the control bounds,
        # seek a partial feasibility step without the objective gradient.
        if err > 1e-7
            best=norm((e+A*(trial-y)).*scale)
            feasible_dual=(u,d,K,b)->shooting_dual(prob,layout,u,d,K,b)
            for ratio in (1.,.5,.25,.125,.0625)
                d,w,err=project_terminal(y,A,y,ratio*e,zeros(length(active)),
                                         feasible_dual; extended=true, scale)
                loss=norm((e+A*(d-y)).*scale)
                if loss < best
                    best,trial=loss,d
                    multiplier[active] .= weight .* w
                end
                err < 1e-7 && break
            end
        end
    end
    return trial-y, multiplier
end

function stationarity(prob,layout,y,G,g,λ)
    # A projected KKT residual independent of the current trial step length.
    s = y-(g+G'*λ)
    return norm(y-shoot_project!(similar(s),prob,layout,s),Inf)
end

function local_feedback!(prob, layout, z, iter)
    nx=size(z.nodes,1)
    for (i,a) in enumerate(prob.phases)
        t=z.phases[i]
        nu,n=size(t.u_all)
        fixed=isempty(layout.controls[i])
        J=Array{Float64}(undef,nx,nx+nu,fixed ? 0 : n)
        !fixed && linearize!(J,a,t,z.durations_s[i])
        W=zeros(nx,length(z.λ))
        for j in 1:nx
            W[j,(i-1)*nx+j]=1.
        end
        g=W*z.λ
        if a.model isa TwoBodyProblem
            g[7] -= propagation_sign(a)*a.model.params.cmf*a.model.params.msf
        end
        t.policy = linearized_policy(t,J,g,Matrix{Float64}(I,nx,nx),W,iter,
                a.direction,uses_throttle(a.model); fixed) do qx,qu,qxx,quu,k
            if a.model isa LinearModel
                d,h=linear_cost_terms(a.model,t.u_all[1,k])
                qu[1]+=d
                quu[1,1]+=h
            end
        end
    end
end

function shoot_trial(prob,layout,y)
    try
        z=shooting_rollout(prob,layout,y)
        isfinite(z.cost) && all(isfinite,z.residual) && return z
    catch e
        e isa Dynamics.PropagationError || e isa DomainError || rethrow()
    end
    return nothing
end

"""
    solve(prob::MultiPhaseProblem; max_minor_iter=200, tol_feasible=1e-9,
          tol_optimal=1e-8, record_policy=true, is_silent=false,
          initial_multipliers=nothing, initial_weight=1.0)

Joint multiple shooting with a projected, regularized equality step, an L1
merit test and backtracking. Residuals are in each phase's model units and
the units of user equalities. Stationarity uses a projected gradient in
the scaled decision variables. The objective and residual are evaluated
on the returned trajectories, including on failure. An optional multiplier
vector follows the order of the matching residuals, then the callback rows.
"""
function solve(prob::MultiPhaseProblem; max_minor_iter::Integer=200, tol_feasible=1e-9,
               tol_optimal=1e-8, record_policy::Bool=true, is_silent=false,
               initial_weight=1.0, initial_multipliers=nothing)
    !(max_minor_iter isa Bool) && max_minor_iter >= 0 &&
        all(x->x isa Real && !(x isa Bool) && 0<Float64(x)<Inf,
            (initial_weight,tol_feasible,tol_optimal)) || throw(ArgumentError("invalid solver settings"))
    layout=ShootingLayout(prob)
    y=copy(layout.y0)
    trace=MVHistory()
    z=shooting_rollout(prob,layout,y)
    λ=z.λ
    if !isnothing(initial_multipliers)
        initial_multipliers isa AbstractVector && length(initial_multipliers)==length(λ) &&
            all(v->v isa Real && !(v isa Bool) && isfinite(Float64(v)),initial_multipliers) ||
            throw(ArgumentError("expected one finite multiplier per equality"))
        λ .= initial_multipliers
        for t in z.phases
            t.λ .= λ
        end
    end
    status=:max_minor_iter
    weight=Float64(initial_weight)
    iter=0
    linear=first(prob.phases).model isa LinearModel
    smooth=any(a->a.model isa DoubleIntegrator && a.optimize_controls,prob.phases)
    decrease=smooth ? .25 : .75
    use_secant=(linear && !smooth) || all(isempty,layout.controls)
    old_y=old_g=nothing
    if !isfinite(z.cost) || !all(isfinite,z.residual)
        return :nonfinite_model,trace,z
    end
    while iter < max_minor_iter
        iter += 1
        G,g=shooting_derivatives(prob,layout,y,z)
        if !all(isfinite,G) || !all(isfinite,g)
            status=:nonfinite_model
            break
        end
        if use_secant && !isnothing(old_y)
            # Secant curvature of the reduced objective, exact for an isotropic
            # quadratic. Avoid increasing the step indefinitely near a minimum.
            step=y-old_y
            curvature=dot(g-old_g,step)/max(eps()^2,dot(step,step))
            if isfinite(curvature) && curvature>0
                weight=clamp(curvature,.2weight,5weight)
            end
        end
        use_secant && ((old_y,old_g)=(y,g))
        # A matching row can be stationary at an apsis. Dividing its ODE
        # roundoff by a vanishing derivative swamps the other equations.
        # Use the same weights for the projection, restoration and merit.
        # The floor limits amplified roundoff to O(eps()^(2/3)). Only
        # constant rows leave the subproblem. All rows still count in r.
        row_norm=norm.(eachrow(G))
        active=findall(!iszero,row_norm)
        γ=1 ./ max.(cbrt(eps()),row_norm)
        accepted=false
        gap=Inf
        alpha=0.
        # Increase the proximal weight if the tangent subproblem or the
        # nonlinear merit test rejects the first proposed step.
        for retry in 0:5
            dy,μ=shoot_step(prob,layout,y,z.residual,G,g,λ,weight,γ,active)
            gap=stationarity(prob,layout,y,G,g,μ)
            r=norm(z.residual,Inf)
            if r <= tol_feasible && gap <= tol_optimal
                status=:solved
                λ=μ
                break
            end
            norm(dy,Inf) <= 16eps()*max(1.,norm(y,Inf)) && break
            penalty=max(1.,1.25norm(μ./γ,Inf))
            v=norm(γ.*z.residual,1)
            slope=dot(g,dy)+penalty*(norm(γ.*(z.residual+G*dy),1)-v)
            alpha=1.
            for backtrack in 0:28
                trial_y=y+alpha*dy
                # Guard the last ulp in x + α (x_trial-x) at a bound.
                trial_y=shoot_project!(similar(trial_y),prob,layout,trial_y)
                trial=shoot_trial(prob,layout,trial_y)
                if !isnothing(trial)
                    change=trial.cost-z.cost+penalty*(norm(γ.*trial.residual,1)-v)
                    noise=linear ? 2eps()*max(1.,abs(z.cost)) : 128eps()*max(1.,abs(z.cost),penalty*max(1.,v))
                    # Once both points are feasible, compare Lagrangians
                    # to keep ODE roundoff out of the L1 merit test.
                    feasible = max(r,norm(trial.residual,Inf)) <= tol_feasible
                    lagrange = trial.cost-z.cost+dot(μ,trial.residual-z.residual)
                    if (feasible && lagrange <= noise) || change <= min(0.,.01alpha*slope)+noise ||
                       (r > tol_feasible && norm(γ.*trial.residual,1) <= .25v)
                        y,z,λ=trial_y,trial,μ
                        accepted=true
                        weight=clamp(weight*(alpha==1 ? decrease : min(4.,.8/alpha)),1e-7,1e12)
                        break
                    end
                end
                alpha/=2
            end
            accepted && break
            weight=min(10weight,1e12)
        end
        push!(trace,:update,iter,accepted)
        push!(trace,:cost,iter,z.cost)
        push!(trace,:phase_constraint,iter,norm(z.residual,Inf))
        push!(trace,:stationarity_gap,iter,gap)
        push!(trace,:step_fraction,iter,accepted ? alpha : 0.)
        if !is_silent
            @printf("Shooting %4d  J=%+.10e  |r|∞=%.3e  gap(before)=%.3e  α=%.3e\n",
                    iter,z.cost,norm(z.residual,Inf),gap,accepted ? alpha : 0.)
        end
        status == :solved && break
        if !accepted
            status=:no_progress
            break
        end
    end
    z.λ .= λ
    for t in z.phases
        t.λ .= λ
    end
    if iter>0 && record_policy && status != :nonfinite_model
        local_feedback!(prob,layout,z,iter)
    end
    return status,trace,z
end

# Physical outputs use the optimized durations, not the nominal model Δt.
function thrust_history(a::ShootingPhase{<:TwoBodyProblem}, z::MultiPhaseTrajectory, i::Integer)
    p=a.model.params
    t=z.phases[i]
    m=TwoBodyProblem(;p...,Δt=z.durations_s[i]/(size(t.u_all,2)*p.tsf))
    return thrust_history(m,t)
end
