# [fixed_angle] lives in the HDDP supplement. MSJL always sees seconds and N.
# 角度刻みはHDDP専用。MSJLの時刻・推力は秒・Nで保持する。
function msjl_angular_model(common, extra)
    f = extra["fixed_angle"]
    f isa AbstractDict || throw(ArgumentError("expected [fixed_angle]"))
    !haskey(extra, "target_rv") || throw(ArgumentError("fixed_angle conflicts with target_rv"))
    kind = get(f, "terminal", nothing)
    equatorial = kind == "equatorial_orbit"
    equatorial || kind == "far_node" || throw(ArgumentError("unknown fixed_angle terminal"))
    required = equatorial ? ("radius_km", "speed_km_s") :
                          ("node_radius_km", "minimum_radius_km", "barrier_width_km")
    check_msjl_keys(f, ("terminal", "step_rad", required...), "fixed_angle")
    value(key) = msjl_positive(get(f, key, nothing), key)
    # Δν [rad] per interval, R [km], V [km/s] / 区間角度、距離・速度基準量
    Δν = value("step_rad")
    R, V = common.lsf, common.lsf / common.tsf
    nc = equatorial ? 5 : 1
    cxf = msjl_vector(get(extra, "cxf", ones(nc)), nc, "cxf")
    cmf = only(msjl_vector([get(extra, "cmf", 1.)], 1, "cmf"))
    if equatorial
        xf_target = [value("radius_km") / R, value("speed_km_s") / V]
        return TwoBodySundman(; common..., Δν, xf_target, cxf, cmf)
    end
    return DestinySpiral(; common..., Δν, cmf, cxf,
        xf_target = value("node_radius_km") / R, r_min = value("minimum_radius_km") / R,
        barrier_param = value("barrier_width_km") / R)
end

angular_residual_names(::TwoBodySundman) =
    ["radius_squared", "speed_squared", "position_dot_velocity", "z", "vz"]
angular_residual_names(::DestinySpiral) = ["far_node_equation"]

function set_msjl_clock!(phase, elapsed_s)
    # t(ν) comes from quadrature, including coasts. MSJL knots are time fractions.
    # 惰行でも dt/dν を積分。等角度の格子を物理時間の区間比に変換する。
    tof = msjl_positive(last(elapsed_s), "integrated duration")
    tau = elapsed_s ./ tof
    first(tau) == 0 && all(>(0), diff(tau)) ||
        throw(ArgumentError("invalid integrated MSJL grid"))
    phase["tof_fwd"] = tof
    phase["tau_fwd"] = tau
    return phase
end
