"""
Struct defines the derivatives of the stage cost function L.
"""
struct DiffLxup
    dx::Array{Float64,2}
    du::Array{Float64,2}
    dp::Array{Float64,2}
    dxx::Array{Float64,3}
    duu::Array{Float64,3}
    dxu::Array{Float64,3}
    dpp::Array{Float64,3}
    dxp::Array{Float64,3}
    dup::Array{Float64,3}

    """
    Constructor of DiffLxup.
    """
    function DiffLxup(n_stage, nₓ, nᵤ, nₚ)
        dx = zeros(n_stage, nₓ)
        du = zeros(n_stage, nᵤ)
        dp = zeros(n_stage, nₚ)
        dxx = zeros(n_stage, nₓ, nₓ)
        duu = zeros(n_stage, nᵤ, nᵤ)
        dxu = zeros(n_stage, nₓ, nᵤ)
        dpp = zeros(n_stage, nₚ, nₚ)
        dxp = zeros(n_stage, nₓ, nₚ)
        dup = zeros(n_stage, nᵤ, nₚ)

        new(dx, du, dp, dxx, duu, dxu, dpp, dxp, dup)
    end
end


"""
Struct defines the derivatives of the dynamics function F.
"""
struct DiffFxup
    dx::Array{Float64,3}
    du::Array{Float64,3}
    dp::Array{Float64,3}
    dxx::Array{Float64,4}
    duu::Array{Float64,4}
    dxu::Array{Float64,4}
    dpp::Array{Float64,4}
    dxp::Array{Float64,4}
    dup::Array{Float64,4}

    """
    Constructor of DiffFxup.
    """
    function DiffFxup(n_stage, nₓ, nᵤ, nₚ)
        dx = zeros(n_stage, nₓ, nₓ)
        du = zeros(n_stage, nₓ, nᵤ)
        dp = zeros(n_stage, nₓ, nₚ)
        dxx = zeros(n_stage, nₓ, nₓ, nₓ)
        duu = zeros(n_stage, nₓ, nᵤ, nᵤ)
        dxu = zeros(n_stage, nₓ, nₓ, nᵤ)
        dpp = zeros(n_stage, nₓ, nₚ, nₚ)
        dxp = zeros(n_stage, nₓ, nₓ, nₚ)
        dup = zeros(n_stage, nₓ, nᵤ, nₚ)

        new(dx, du, dp, dxx, duu, dxu, dpp, dxp, dup)
    end
end

"""
Struct defines the derivatives of the cost-to-go function V.
"""
struct DiffVx
    dx::Array{Float64,2}
    dxx::Array{Float64,3}

    """
    Constructor of DiffVx.
    """
    function DiffVx(n_stage, nₓ)
        dx = zeros(n_stage, nₓ)
        dxx = zeros(n_stage, nₓ, nₓ)

        new(dx, dxx)
    end
end

"""
Struct defines the derivatives of the phase cost function ϕ.
"""
struct Diffϕx
    dx::Array{Float64,1}
    dxx::Array{Float64,2}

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
Struct defines the derivatives of the phase constraint function ψ.
"""
struct Diffψx
    dx::Array{Float64,2}
    dxx::Array{Float64,3}

    """
    Constructor of Diffψx.
    """
    function Diffψx(n_constraint, nₓ)
        dx = zeros(n_constraint, nₓ)
        dxx = zeros(n_constraint, nₓ, nₓ)

        new(dx, dxx)
    end
end