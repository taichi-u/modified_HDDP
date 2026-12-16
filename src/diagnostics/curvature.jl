# The local quadratic sweep linearizes g. A binding curved row needs the term
# μ∇²g, and lagged closure does not test every cross term in this sweep.
# 非線形の有効行と遅延循環の交差項は現行の局所曲率だけで二次確認済みにしない。
function local_curvature_applicable(jets, limits, max_stage_constraint)
    !isnothing(jets.edge) && !iszero(jets.edge.Hay) && return false
    return max_stage_constraint < -limits.inequality_feasibility
end
