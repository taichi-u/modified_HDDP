# Local feedback for a solver without a quadratic backward pass. One LQ
# sweep with frozen parameters, linearized transitions and a proximal cost
# ρ/2 ||δu||². H is a terminal Gauss-Newton metric. W = ∂²V/∂x∂λ.
# This is an auxiliary controller, never presented as a projected iteration.
function linearized_policy(stage!, traj, J, g, H, W, iter, direction, cone;
                           regularization = 1.0, fixed = false)
    nx = size(traj.x_all, 1)
    nu, n = size(traj.u_all)
    law = ControlPolicy(nu, nx, length(traj.λ), n)
    if !fixed
        # Only the previous and next values of g,H,W are live. The solves
        # overwrite the output slices, reusing one Cholesky factor per step.
        riccati!(stage!, law, J, copy(g), Matrix(H), Matrix(W), regularization, direction)
    end
    return PolicySnapshot(law.α_all, law.β_all, law.γ_all, copy(traj.x_all), copy(traj.u_all),
        copy(traj.λ), zeros(length(traj.λ)), copy(traj.p), iter, :linearized,
        fixed ? :fixed : :postsolve, direction, cone ? :cone : :native, Inf, true, regularization)
end

function riccati!(stage!, law, J, Vx, Vxx, Vxλ, ρ, direction)
    # Vx (nx), Vxx (nx × nx), Vxλ (nx × nc) — value derivatives / 価値関数の微分
    # fx, fu — state and input Jacobians in model units / モデル単位の状態・制御ヤコビ行列
    # α stores Qu until the solve. β and γ hold the feedback gains.
    # 連立方程式を解くまでは α の領域に Qu を保持し、β と γ に各ゲインを格納する。
    nx, nu, n = length(Vx), size(law.α_all, 1), size(law.α_all, 2)
    Qx, Qxx, next_Vxλ = similar(Vx), similar(Vxx), similar(Vxλ)
    Qux, Quu = zeros(nu, nx), zeros(nu, nu)
    fxT_Vxx, fuT_Vxx = similar(Vxx), similar(Qux)
    for k in (direction == :forward ? (n:-1:1) : (1:n))
        fx, fu = view(J, :, 1:nx, k), view(J, :, nx + 1:nx + nu, k)
        α, β, γ = view(law.α_all, :, k), view(law.β_all, :, :, k), view(law.γ_all, :, :, k)
        mul!(fxT_Vxx, fx', Vxx)
        mul!(fuT_Vxx, fu', Vxx)
        mul!(Qxx, fxT_Vxx, fx)
        mul!(Qux, fuT_Vxx, fx)
        mul!(Quu, fuT_Vxx, fu)
        for i in 1:nu
            Quu[i, i] += ρ
        end
        mul!(Qx, fx', Vx)
        mul!(α, fu', Vx)
        stage!(Qx, α, Qxx, Quu, k)
        R = cholesky!(Symmetric(Quu))
        α .*= -1.
        β .= .-Qux
        mul!(γ, fu', Vxλ, -1., 0.)
        ldiv!(R, α)
        ldiv!(R, β)
        ldiv!(R, γ)
        mul!(Qx, Qux', α, 1., 1.)
        mul!(Qxx, Qux', β, 1., 1.)
        for j in 2:nx, i in 1:j - 1
            Qxx[i, j] = Qxx[j, i] = (Qxx[i, j] + Qxx[j, i]) / 2
        end
        mul!(next_Vxλ, fx', Vxλ)
        mul!(next_Vxλ, Qux', γ, 1., 1.)
        Vx, Qx = Qx, Vx
        Vxx, Qxx = Qxx, Vxx
        Vxλ, next_Vxλ = next_Vxλ, Vxλ
    end
    return law
end

function reference_control(model, s::PolicySnapshot, k::Integer, x; Δλ = s.Δλ)
    s.coordinates == :cone || return policy_control(model, s, k, x; Δλ)
    uses_throttle(model) || throw(ArgumentError("cone policy needs a four-control model"))
    u = s.u_ref[:, k]
    s.outcome == :fixed && return u
    δu = policy_delta(s, k, x; Δλ)
    all(isfinite, δu) || throw(ArgumentError("nonfinite policy increment"))
    w, _ = project_thrust_cone([u[1]; u[1] * u[2:4]] + δu)
    return vec(native_step!(zeros(4, 1), w, reshape(u, 4, 1)))
end
