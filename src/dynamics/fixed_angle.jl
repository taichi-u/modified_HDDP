# Fixed Δν [rad], distinct from a Sundman step with a prescribed duration.
# 角度一定の既存モデル。実時間を指定する Sundman 写像と区別する。
struct FixedAngleMap{M<:AngularModel} <: Function
    model::M
end

(F::FixedAngleMap)(x, u, w, k) = low_thrust_step(F.model, x, u)

function stage_transition(F::FixedAngleMap, q, ix, iw, k)
    isempty(iw) || throw(ArgumentError("fixed-angle adapter expects fixed parameters"))
    # Φ, Ψ include constant control rows / 一次・二次感度の状態出力だけを使う。
    prop = make_propagator(F.model, q, true)
    _, _, Φ, Ψ = propagate(prop; save_everystep = false, save_start = false)
    return TransitionJet(Φ[ix, :, end], Ψ[ix, :, :, end])
end
