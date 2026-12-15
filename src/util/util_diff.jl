"""
Struct defines the derivatives of the stage cost function L.
"""
struct DiffLxup
    dx::Array{Float64, 2}
    du::Array{Float64, 2}
    dp::Array{Float64, 2}
    dxx::Array{Float64, 3}
    duu::Array{Float64, 3}
    dxu::Array{Float64, 3}
    dpp::Array{Float64, 3}
    dxp::Array{Float64, 3}
    dup::Array{Float64, 3}

    """
    Constructor of DiffLxup.
    """
    function DiffLxup(nₓ, nᵤ, nₚ, n_stage)
        dx = zeros(nₓ, n_stage)
        du = zeros(nᵤ, n_stage)
        dp = zeros(nₚ, n_stage)
        dxx = zeros(nₓ, nₓ, n_stage)
        duu = zeros(nᵤ, nᵤ, n_stage)
        dxu = zeros(nₓ, nᵤ, n_stage)
        dpp = zeros(nₚ, nₚ, n_stage)
        dxp = zeros(nₓ, nₚ, n_stage)
        dup = zeros(nᵤ, nₚ, n_stage)

        new(dx, du, dp, dxx, duu, dxu, dpp, dxp, dup)
    end
end


"""
Struct defines the derivatives of the dynamics function F.
"""
struct DiffFxup
    # dx = fx, du = fu — transition Jacobians / 状態・制御に関する遷移微分
    # dxu = fxu — output × state × control × interval / 出力 × 状態 × 制御 × 区間
    dx::Array{Float64, 3}
    du::Array{Float64, 3}
    dp::Array{Float64, 3}
    dxx::Array{Float64, 4}
    duu::Array{Float64, 4}
    dxu::Array{Float64, 4}
    dpp::Array{Float64, 4}
    dxp::Array{Float64, 4}
    dup::Array{Float64, 4}

    """
    Constructor of DiffFxup.
    """
    function DiffFxup(nₓ, nᵤ, nₚ, n_stage)
        dx = zeros(nₓ, nₓ, n_stage)
        du = zeros(nₓ, nᵤ, n_stage)
        dp = zeros(nₓ, nₚ, n_stage)
        dxx = zeros(nₓ, nₓ, nₓ, n_stage)
        duu = zeros(nₓ, nᵤ, nᵤ, n_stage)
        dxu = zeros(nₓ, nₓ, nᵤ, n_stage)
        dpp = zeros(nₓ, nₚ, nₚ, n_stage)
        dxp = zeros(nₓ, nₓ, nₚ, n_stage)
        dup = zeros(nₓ, nᵤ, nₚ, n_stage)

        new(dx, du, dp, dxx, duu, dxu, dpp, dxp, dup)
    end
end

"""
Struct defines the derivatives of the phase cost function ϕ.
"""
struct Diffϕx
    dx::Array{Float64, 1}
    dxx::Array{Float64, 2}

    """
    Constructor of Diffϕx.
    """
    function Diffϕx(nₓ)
        dx = zeros(nₓ)
        dxx = zeros(nₓ, nₓ)

        new(dx, dxx)
    end
end

"""
Struct defines the derivatives of the stage cost function L.
"""
struct DiffGxup
    dx::Array{Float64, 3}
    du::Array{Float64, 3}
    dp::Array{Float64, 3}

    """
    Constructor of DiffGxup.
    """
    function DiffGxup(nₓ, nᵤ, nₚ, n_g, n_stage)
        dx = zeros(n_g, nₓ, n_stage)
        du = zeros(n_g, nᵤ, n_stage)
        dp = zeros(n_g, nₚ, n_stage)

        new(dx, du, dp)
    end
end

"""
Struct defines the derivatives of the phase constraint function ψ.
"""
struct Diffψx
    dx::Array{Float64, 2}
    dxx::Array{Float64, 3}

    """
    Constructor of Diffψx.
    """
    function Diffψx(n_λ, nₓ)
        dx = zeros(n_λ, nₓ)
        dxx = zeros(n_λ, nₓ, nₓ)

        new(dx, dxx)
    end
end


"""
Struct defines the derivatives of the cost-to-go function V.
"""
struct DiffVxλ
    # Vx, Vλ, Vxx, Vλλ, Vxλ — value derivatives / 価値関数の微分。最終軸は節点。
    dx::Array{Float64, 2}
    dλ::Array{Float64, 2}
    dxx::Array{Float64, 3}
    dλλ::Array{Float64, 3}
    dxλ::Array{Float64, 3}

    """
    Constructor of DiffVxλ.
    """
    function DiffVxλ(nₓ, n_λ, n_stage)
        dx = zeros(nₓ, n_stage + 1)
        dλ = zeros(n_λ, n_stage + 1)
        dxx = zeros(nₓ, nₓ, n_stage + 1)
        dλλ = zeros(n_λ, n_λ, n_stage + 1)
        dxλ = zeros(nₓ, n_λ, n_stage + 1)

        new(dx, dλ, dxx, dλλ, dxλ)
    end
end
