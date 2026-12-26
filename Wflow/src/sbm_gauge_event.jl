# Follow the river graph (including reservoir releases), then the actual
# land inflow lists shared by overland and lateral subsurface routing.
function gauge_selection(network, outlets)
    (; order, upstream_nodes) = network
    needed = falses(length(order))
    needed[outlets] .= true
    for row in reverse(eachindex(order))
        node = order[row]
        needed[node] || continue
        sources = network isa NetworkRiver ? inneighbors(network.graph, node) : upstream_nodes[row]
        for source in sources
            needed[source] = true
        end
    end
    cells = findall(needed)
    index = zeros(Int, length(order))
    index[cells] .= eachindex(cells)
    return (; cells, index)
end

function gauge_network(network, selection)
    (; cells, index) = selection
    graph, labels = induced_subgraph(network.graph, cells)
    labels == cells || error("Unexpected graph relabeling")
    rows = findall(node -> !iszero(index[node]), network.order)
    order = index[network.order[rows]]
    upstream_nodes = [index[network.upstream_nodes[row]] for row in rows]
    any(sources -> 0 in sources, upstream_nodes) && error("Incomplete upstream selection")
    indices = network.indices[cells]
    reverse_indices = zeros(Int, size(network.reverse_indices))
    reverse_indices[indices] .= eachindex(cells)
    return (;
        indices, reverse_indices, graph, order, upstream_nodes,
        streamorder = network.streamorder[cells],
        local_drain_direction = network.local_drain_direction[cells],
        order_of_subdomains = [[1]], order_subdomain = [order],
        subdomain_indices = [collect(eachindex(order))],
    )
end

# Project cell-wise records once at setup. Preserve aliased buffers, e.g.
# vegetation shared by interception and soil, and channel discharge views.
function gauge_fields(seen, selection, @nospecialize(x))
    (; cells, index) = selection
    if x isa Vector
        isempty(x) && return copy(x)
        length(x) == length(index) || error("Expected a cell-wise field")
        return get!(seen, x) do
            x[cells]
        end
    elseif x isa ReservoirModel
        reservoir = deepcopy(x)
        for name in (:precipitation, :evaporation)
            seen[getfield(x.boundary_conditions, name)] =
                getfield(reservoir.boundary_conditions, name)
        end
        return reservoir
    elseif x isa WaveBatchPlan
        return nothing
    elseif x isa Number || isnothing(x)
        return x
    end
    T = typeof(x)
    parentmodule(T) === (@__MODULE__) || error("Unsupported field of type $T")
    fields = Any[]
    for name in fieldnames(T)
        value = getfield(x, name)
        if name === :n
            value == length(index) || error("Unexpected cell count in $T")
            push!(fields, length(cells))
        else
            push!(fields, gauge_fields(seen, selection, value))
        end
    end
    return T(fields...)
end

# No reader or writer is attached. This reduced domain cannot produce a
# restart or grid output for the source model.
struct GaugeReplayModel{R, L} <: AbstractModel{SbmModel}
    config::Config
    domain::Domain
    routing::R
    land::L
    mass_balance::NoMassBalance
    clock::Clock
end

function gauge_model(model, sites)
    (; domain, routing, config) = model
    (; overland_flow, river_flow, subsurface_flow) = routing
    (; river, drain, well) = subsurface_flow.boundary_conditions
    if !(overland_flow isa OverlandFlowModel{KinematicWave}) ||
            !(river_flow isa RiverFlowModel{KinematicWave, Nothing}) ||
            any(m -> m.timestepping.adaptive, (overland_flow, river_flow, subsurface_flow)) ||
            !isnothing(river) || !isnothing(drain) || !isnothing(well) ||
            !(model.mass_balance isa NoMassBalance) || config.model.drain__flag ||
            Threads.nthreads() != 1
        throw(ArgumentError(
            "gauge replay requires serial fixed-step kinematic waves, recharge only and no mass balance",
        ))
    end
    ln = domain.land.network
    rn = domain.river.network
    reservoirs = domain.reservoir.network
    # Keep the whole reservoir system and each release destination. This
    # also preserves the original indices of reservoir forcing and curves.
    outlets = collect(Int, sites)
    checkbounds(rn.order, outlets)
    for node in reservoirs.river_indices
        push!(outlets, node)
        append!(outlets, outneighbors(rn.graph, node))
    end
    channels = gauge_selection(rn, outlets)
    hills = gauge_selection(ln, rn.land_indices[channels.cells])
    land_net = NetworkLand(; modelsize = ln.modelsize, gauge_network(ln, hills)...)
    rows = land_routing_rows(land_net)
    @reset land_net.subdomain_indices = [rows]
    @reset land_net.order_subdomain = [land_net.order[rows]]
    river_net = NetworkRiver(;
        land_indices = hills.index[rn.land_indices[channels.cells]],
        reservoir_indices = rn.reservoir_indices[channels.cells],
        gauge_network(rn, channels)...,
    )
    @reset reservoirs.land_indices = hills.index[reservoirs.land_indices]
    @reset reservoirs.river_indices = channels.index[reservoirs.river_indices]
    seen = IdDict()
    region = Domain(;
        land = DomainLand(land_net, gauge_fields(seen, hills, domain.land.parameters)),
        river = DomainRiver(river_net, gauge_fields(seen, channels, domain.river.parameters)),
        reservoir = DomainReservoir(reservoirs),
    )
    land = gauge_fields(seen, hills, model.land)
    slope = gauge_fields(seen, hills, overland_flow)
    ssf = gauge_fields(seen, hills, subsurface_flow)
    channel = gauge_fields(seen, channels, river_flow)
    if !isnothing(overland_flow.timestepping.wave_batch)
        @reset slope.timestepping.wave_batch =
            wave_batch_plan(land_net, overland_flow.timestepping.wave_batch.path)
    end
    if !isnothing(river_flow.timestepping.wave_batch)
        @reset channel.timestepping.wave_batch =
            wave_batch_plan(river_net, river_flow.timestepping.wave_batch.path)
    end
    local_model = GaugeReplayModel(
        deepcopy(config), region, Routing(slope, channel, ssf), land, model.mass_balance,
        deepcopy(model.clock),
    )
    return local_model, hills.cells, channels.index[sites], seen
end

struct SbmGaugeEvent{E}
    event::E
    land_indices::Vector{Int}
    river_indices::Vector{Int}
    land_count::Int
    multiplier::Vector{Float64}
end

"""
    prepare_gauge_event!(source::SbmEvent, sites)

Build a compact replay for one or more internal river indices. Retain the
upstream union, reservoirs and their release destinations. Prime canopy and
snow on the full grid and return the source to its checkpoint. Requires
`reuse_canopy = true` and fixed-step serial kinematic routing without mass
balance or extra groundwater boundaries. Rebuild after changes to the
checkpoint, forcing, domain or fixed parameters. The source owns its files.
"""
function prepare_gauge_event!(source::SbmEvent, sites::AbstractVector{Int})
    isempty(sites) && throw(ArgumentError("expected at least one gauge"))
    source.cache isa CanopySnowCache ||
        throw(ArgumentError("gauge replay requires reuse_canopy=true"))
    reset_event!(source)
    full = source.model
    n = full.land.soil.n
    model, cells, river_indices, seen = gauge_model(full, sites)
    targets = Vector{Float64}[seen[target] for target in source.targets]
    arrays = Tuple{Array, Array}[]
    collect_event_arrays!(arrays, IdDict(), (model.land, model.routing, model.mass_balance))
    inputs = Vector{Vector{Vector{Float64}}}()
    cache = CanopySnowCache(model)
    canopy = event_canopy_cache(full, source.cache)
    project(x) = isnothing(x) ? nothing : x[cells]
    try
        for data in source.inputs
            advance!(full.clock)
            foreach(copyto!, source.targets, data)
            time = full.clock.time
            # Lateral snow transport can cross the gauge boundary. Always
            # evaluate it on the original domain, before projecting its outputs.
            replay_canopy_snow!(
                full.land, full.domain, full.config, full.clock.dt, canopy.cache, time, true,
            )
            before, after = canopy.cache.steps[time]
            cache.steps[time] = (map(project, before), map(project, after))
            # Only land forcing is shortened. Reservoir forcing keeps its original order.
            push!(inputs, map(targets, data) do target, input
                length(target) == length(input) ? copy(input) : input[cells]
            end)
        end
    finally
        reset_event!(source)
    end
    event = SbmEvent(model, source.time, source.iteration, arrays, targets, inputs, cache)
    return SbmGaugeEvent(event, cells, river_indices, n, zeros(length(cells)))
end

"""
    run_gauge_event!(flows, gauge::SbmGaugeEvent, multiplier = 1.0)

Evaluate the selected sites in their original request order. Accept the
same full-domain conductivity multiplier as `run_event!`. For all cells
or a state refresh, use the original full-domain event.
"""
function run_gauge_event!(flows, gauge::SbmGaugeEvent, multiplier::Real = 1.0)
    return run_event!(flows, gauge.event, gauge.river_indices, multiplier)
end

function run_gauge_event!(flows, gauge::SbmGaugeEvent, multiplier::AbstractVector{<:Real})
    axes(multiplier, 1) == Base.OneTo(gauge.land_count) ||
        throw(DimensionMismatch("expected a full-domain conductivity map"))
    all(x -> isfinite(x) && x > 0, multiplier) ||
        throw(ArgumentError("conductivity multipliers must be finite and positive"))
    if eltype(multiplier) !== Float64
        # Retain the caller's arithmetic for high-precision parameters.
        return run_event!(
            flows, gauge.event, gauge.river_indices, view(multiplier, gauge.land_indices),
        )
    end
    for (idx, cell) in enumerate(gauge.land_indices)
        gauge.multiplier[idx] = multiplier[cell]
    end
    return run_event!(flows, gauge.event, gauge.river_indices, gauge.multiplier)
end
