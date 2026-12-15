# Independent second variation on the smooth, active face.
# 上限での推力率と厳密な惰行方向を除き、終端等式に接する方向の二次変分を計算。
function face_curvature(i, arc)
    p = only(reduced_case(i, 0.; u = arc.u, λ = arc.λ).phases)
    N = size(arc.u, 2)
    # At full thrust the two angles vary. Interior controls keep all 3 coordinates.
    # 上限では2角、内点では3変数。惰行の角度は物理的な自由度を持たない。
    active = [iszero(τ) ? (1:0) : τ == 1 ? (2:3) : (1:3) for τ in arc.u[1, :]]
    d = sum(length, active)
    P = zeros(4, N + 1)
    P[:, end] = [arc.λ; -1.]
    local_map(y, k) = p.dynamics(y[1:4], y[5:7], p.w, k)
    jac = Matrix{Float64}[]
    for k in N:-1:1
        y = [arc.x[:, k]; arc.u[:, k]]
        D = ForwardDiff.jacobian(z -> local_map(z, k), y)
        push!(jac, D)
        P[:, k] = D[:, 1:4]' * P[:, k + 1]
    end
    # Y = ∂[s_k; u_k]/∂v, v stacks free controls. Terminal cost/constraints are affine.
    # v は残る制御を縦に連結したもの。終端費用と等式は状態に対しアフィン。
    Y, H = zeros(7, d), zeros(d, d)
    j = 0
    for k in 1:N
        Y[5:7, :] .= 0.
        for r in active[k]
            j += 1
            Y[4 + r, j] = 1.
        end
        y = [arc.x[:, k]; arc.u[:, k]]
        B = ForwardDiff.hessian(z -> dot(P[:, k + 1], local_map(z, k)), y)
        H .+= Y' * (B * Y)
        Y[1:4, :] = jac[N + 1 - k] * Y
    end
    G = Y[1:3, :]
    Z = nullspace(G)
    S = Symmetric(Z' * H * Z)
    spectrum = eigen(S)
    v = Z * spectrum.vectors[:, 1]
    @test rank(G) == 3
    @test norm(G * v) < 1e-11
    # Central differences of the Lagrangian at fixed multipliers, not the augmented cost.
    # 乗数一定のラグランジアンを中心差分で検算。ペナルティは含めない。
    function value(t)
        x = arc.x[:, 1]
        j = 0
        for k in 1:N
            u = arc.u[:, k]
            for r in active[k]
                j += 1
                u[r] += t * v[j]
            end
            x = p.dynamics(x, u, p.w, k)
        end
        return 1 - x[4] + dot(arc.λ, x[1:3] - [1., 0., 0.])
    end
    h = 1e-3
    fd = (value(h) - 2 * value(0.) + value(-h)) / h^2
    return (; free_dim = d, tangent_dim = size(Z, 2), smin_G = minimum(svdvals(G)),
        stationarity_face = norm(Y[1:4, :]' * P[:, end], Inf),
        min_face = minimum(spectrum.values), max_face = maximum(spectrum.values), fd)
end
