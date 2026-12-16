export HDDPWorkspace

"""
    HDDPWorkspace(; storage = :store)

Reusable scratch for one solve at a time. :store caches interval derivatives
until the trajectory changes. :recompute regenerates them when accessed.
A returned trajectory and its policy never alias these buffers.
"""
struct HDDPWorkspace
    storage::Symbol
    stages::Vector{Vector{StageJet}}
    products::Dict{Tuple{Int, Int}, Matrix{Float64}}
    function HDDPWorkspace(; storage = :store)
        storage in (:store, :recompute) || throw(ArgumentError("storage must be :store or :recompute"))
        new(storage, Vector{StageJet}[], Dict{Tuple{Int, Int}, Matrix{Float64}}())
    end
end

# D'Vzz has size n × m. Reuse one dense scratch per shape, including boundaries.
# D'Vzz は n 行 m 列。境界も含めて形状ごとに作業行列を再利用する。
function product_buffer(workspace, D)
    shape = reverse(size(D))
    return get!(workspace.products, shape) do
        Matrix{Float64}(undef, shape)
    end
end

struct RecomputedStages <: AbstractVector{StageJet}
    phase::HDDPPhase
    point::PhasePoint
    carried::Vector{Float64}
end
Base.size(s::RecomputedStages) = (size(s.point.u, 2),)
Base.getindex(s::RecomputedStages, k::Int) = stage_jet(s.phase, s.point, s.carried, k)

function stage_sequences!(workspace, phases, points, carry)
    r(i) = carry ? carried(points, i) : Float64[]
    if workspace.storage == :recompute
        return [RecomputedStages(p, points[i], r(i)) for (i, p) in enumerate(phases)]
    end
    stages = workspace.stages
    resize!(stages, length(phases))
    for (i, p) in enumerate(phases)
        isassigned(stages, i) || (stages[i] = StageJet[])
        cache = resize!(stages[i], size(p.u, 2))
        variables = r(i)
        for k in eachindex(cache)
            cache[k] = stage_jet(p, points[i], variables, k)
        end
    end
    return stages
end

"""Release cached derivatives and matrix scratch after the last solve."""
function Base.empty!(workspace::HDDPWorkspace)
    empty!(workspace.stages)
    empty!(workspace.products)
    return workspace
end
