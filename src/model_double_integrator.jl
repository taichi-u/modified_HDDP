module DoubleIntegrator
using LinearAlgebra

export stage_cost_func
export stage_cost_func_diff
export phase_cost_func
export phase_cost_func_diff
export dynamics_func
export dynamics_func_diff
export stage_constraint_func
export stage_constraint_func_diff
export phase_constraint_func
export phase_constraint_func_diff

""" 
Stage Cost Function of Double Integrator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `cu`: Coefficient of stage cost.
- `eps`: Small value.

# Example
```
> u = ones(5)
> stage_cost_func(NaN,u,NaN,NaN)
5-element Vector{Float64}:
1.000000499999875
1.000000499999875
1.000000499999875
1.000000499999875
1.000000499999875
```
"""
function stage_cost_func(x_all,u_all,t_all,p;cu = 1.0, eps=1.0e-6)
    l = cu * sqrt.(u_all.^2 .+ eps)
    return l
end

function stage_cost_func_diff(x_all,u_all,t_all,p,dl;cu = 1.0, eps=1.0e-6)
    # Pre calculation
    u_norm = sqrt.(u_all.^2 .+ eps)

    # Derivatives of stage cost
    dl.dx .= 0.0
    dl.du = cu * u_all ./ u_norm
    dl.dp .= 0.0
    dl.dxx .= 0.0
    dl.duu[1,1,:] = cu * (eps ./ u_norm.^3)
    dl.dxu .= 0.0
    dl.dpp .= 0.0
    dl.dxp .= 0.0
    dl.dup .= 0.0

    return dl
end


"""
Phase Cost Function of Double Integrator Problem

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `cxf`: Coefficient of phase cost.
- `xf_target`: Target final state vectors.

# Example
```
> xf = ones(2)
> phase_cost_func(xf,NaN)
20000.0
```
"""
function phase_cost_func(xf,p;cxf = [1.0e1, 1.0e1], xf_target =[0.0, 0.0])
    ϕ = cxf' * (xf - xf_target).^2
    return ϕ
end

function phase_cost_func_diff(xf,p,dϕ;cxf = [1.0e1, 1.0e1], xf_target =[0.0, 0.0])
    dϕ.dx = 2.0*cxf .* (xf - xf_target)
    dϕ.dxx = 2.0*diagm(cxf)
    return dϕ
end

# function phase_cost_func(xf,p,dϕ::Diffϕx;cxf = [1.0e4, 1.0e4], xf_target =[0.0, 0.0])
#     ϕ = cxf' * (xf - xf_target).^2
#     dϕ.dx = 2.0*cxf .* (xf - xf_target)
#     dϕ.dxx = diagm(cxf)
#     return ϕ, dϕ
# end


"""
Dynamics Function of Double Integrator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `a_mat`: Coefficient Matrix A.
- `b_mat`: Coefficient Matrix B.

# Example
```
> x_all = [-2.0 -2.0 -1.9625
>          0.0 0.25 0.5]
> u_all = [1.0 1.0 1.0]
> dynamics_func(x_all,u_all,NaN,NaN)
2×3 Matrix{Float64}:
 -2.0   -1.9625  -1.8875
  0.25   0.5      0.75
```
"""
function dynamics_func(x_all::Array{Float64,2},u_all::Array{Float64,2},t_all,p;a_mat=[1.0 0.15; 0.0 1.0], b_mat=[0; 0.25])

    x_next_all = a_mat * x_all +  b_mat * u_all

    return x_next_all
end

function dynamics_func(x::Array{Float64,1},u::Array{Float64,1},t,p;a_mat=[1.0 0.15; 0.0 1.0], b_mat=[0; 0.25])

    x_next =  a_mat*x + b_mat*u[1] # TODO: 1次元にのみ対応している状態

    return x_next
end

function dynamics_func_diff(x_all,u_all,t_all,p,df; a_mat=[1.0 0.15; 0.0 1.0], b_mat=[0; 0.25])

    n_stage = size(x_all,2)

    df.dx = repeat(a_mat,outer=(1,1,n_stage))
    df.du = repeat(b_mat,outer=(1,1,n_stage))
    df.dp .= 0.0
    df.dxx .= 0.0
    df.duu .= 0.0
    df.dxu .= 0.0
    df.dpp .= 0.0
    df.dxp .= 0.0
    df.dup .= 0.0

    return df
end


""" 
Stage Constraint Function of Double Integrator Problem

# Arguments
- `x_all`: All state vectors along trajectory.
- `u_all`: All control vectors along trajectory.
- `t_all`: All time along trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `u_ub`: Upper bound of control inputs
- `need_diff`: Binary flag whether differential calculation is needed (true) or not (false)

# Example
```
> x_all = [-2.0 0.0 
>          -2.0 0.03333
>          -1.98889 0.06666]
> u_all = [1.0,1.0,0.0]
> stage_constraint_func_lqr(x_all, u_all, NaN; u_ub = 1.0, need_diff = true)
([0.0, 0.0, -1.0], [0.0 0.0; 0.0 0.0; 0.0 0.0], [2.0, 2.0, 0.0])
```
"""
function stage_constraint_func(x_all,u_all,t_all,p; u_ub = 1.0)
    g_all = vcat(u_all .- u_ub, -u_all .- u_ub)
    return g_all
end

function stage_constraint_func_diff(x_all,u_all,t_all,p,dg; a_mat=[1.0 0.15; 0.0 1.0], b_mat=[0; 0.25])
    dg.dx .= 0.0
    dg.du[1,1,:] .= 1.0
    dg.du[2,1,:] .= -1.0
    dg.dp .= 0.0
    return dg
end

# function stage_constraint_func(x_all,u_all,t_all,p; u_ub = 1.0)
#     g_all = u_all.^2 .- u_ub^2
#     return g_all
# end

# function stage_constraint_func_diff(x_all,u_all,t_all,p,dg; a_mat=[1.0 0.15; 0.0 1.0], b_mat=[0; 0.25])
#     dg.dx .= 0.0
#     dg.du[1,1,:] .= 2.0 * u_all[1,:]
#     dg.dp .= 0.0
#     return dg
# end

""" 
Phase Constraint Function

# Arguments
- `xf`: Final state vectors on trajectory.
- `p`: Static parameters.

# Keyword Arguments
- `xf_target`: Target final state vectors.

# Example
```
> xf = ones(2)
> phase_constraint_func_lqr(xf, NaN, need_diff=true)
([1.0, 1.0], [1.0 0.0; 0.0 1.0], [0.0 0.0; 0.0 0.0;;; 0.0 0.0; 0.0 0.0])
```
"""
function phase_constraint_func(xf, p; xf_target=[0.0, 0.0])
    ψ = xf - xf_target
    return ψ
end

function phase_constraint_func_diff(xf, p, dψ; xf_target=[0.0, 0.0])
    dψ.dx .= 0.0
    dψ.dx[1:2,1:2] = Matrix{Float64}(I, 2, 2)
    dψ.dxx .= 0.0
    return dψ
end

end # module DoubleIntegrator