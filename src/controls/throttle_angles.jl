export thrust_heading, angle_command

"""Unit vector for azimuth θ measured from +y toward +x and elevation ϕ [rad]."""
function thrust_heading(θ, ϕ)
    # In RTN, zero angles point along T / RTN 座標では両角ゼロで接線方向。
    return [sin(θ) * cos(ϕ), cos(θ) * cos(ϕ), sin(ϕ)]
end

"""Convert [τ, θ, ϕ, ρ] into [τ, d₁, d₂, d₃] for TwoBodyMap(command=angle_command)."""
function angle_command(u, k)
    length(u) == 4 || throw(DimensionMismatch("expected throttle, two angles and direction length"))
    # τ, ρ dimensionless, angles [rad] / 推力率と方向長は無次元、角度はラジアン。
    return [u[1]; u[4] * thrust_heading(u[2], u[3])]
end
