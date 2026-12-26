# Collect dense state buffers once. Keep aliases intact (notably vegetation
# parameters shared by interception and soil) and skip disposable wave scratch.
function collect_event_arrays!(arrays, seen, @nospecialize(x))
    isbitstype(typeof(x)) && return
    x isa WaveBatchPlan && return
    if x isa Array
        haskey(seen, x) && return
        seen[x] = nothing
        if isbitstype(eltype(x))
            push!(arrays, (x, copy(x)))
        else
            for child in x
                collect_event_arrays!(arrays, seen, child)
            end
        end
    elseif x isa Tuple || x isa NamedTuple || parentmodule(typeof(x)) === @__MODULE__
        for i in 1:fieldcount(typeof(x))
            collect_event_arrays!(arrays, seen, getfield(x, i))
        end
    end
    return nothing
end

function event_forcing(model)
    targets = Vector{Float64}[]
    reader = model.reader
    for name in keys(reader.forcing_parameters)
        name in (mover_params..., "atmosphere_air__temperature") ||
            throw(ArgumentError("unsupported event forcing: $name"))
        field, _ = get_field_in_model(model, name; check_allow_dynamic_input = true)
        push!(targets, field)
    end
    for name in keys(reader.cyclic_parameters)
        name == "vegetation__leaf_area_index" ||
            throw(ArgumentError("unsupported cyclic event input: $name"))
        push!(targets, model.land.vegetation_parameters.leaf_area_index)
    end
    if routing_with_reservoirs(model)
        bc = model.routing.river_flow.boundary_conditions.reservoir.boundary_conditions
        push!(targets, bc.precipitation, bc.evaporation)
    end
    return targets
end

"""
    SbmEvent(model, steps; reuse_canopy = false)

Prepare one serial calibration window starting at the current SBM state.
The event owns the supplied model for the duration of calibration. Keep the
domain, configuration and forcing fixed. Only meteorological forcing and
cyclic LAI are supported. Rebuild after a state refresh. The optional canopy
cache requires fixed snow and vegetation inputs. Close the model as usual.
"""
struct SbmEvent{M, T, C}
    model::M
    time::T
    iteration::Int
    arrays::Vector{Tuple{Array, Array}}
    targets::Vector{Vector{Float64}}
    inputs::Vector{Vector{Vector{Float64}}}
    cache::C
end

function reset_event!(event::SbmEvent)
    for (target, source) in event.arrays
        copyto!(target, source)
    end
    event.model.clock.time = event.time
    event.model.clock.iteration = event.iteration
    return nothing
end

function SbmEvent(model::AbstractModel{<:SbmModel}, steps::Int; reuse_canopy = false)
    steps > 0 || throw(ArgumentError("event length must be positive"))
    (; clock, land, routing, mass_balance, config) = model
    do_water_demand(config) && throw(ArgumentError("event replay excludes water demand"))
    routing.subsurface_flow isa LateralSSFModel{KhExponential} ||
        throw(ArgumentError("event replay requires exponential lateral conductivity"))
    targets = event_forcing(model)
    cache = reuse_canopy ? CanopySnowCache(model) : nothing
    arrays = Tuple{Array, Array}[]
    collect_event_arrays!(arrays, IdDict(), (land, routing, mass_balance))
    inputs = Vector{Vector{Float64}}[]
    event = SbmEvent(model, clock.time, clock.iteration, arrays, targets, inputs, cache)
    try
        for _ in 1:steps
            advance!(clock)
            load_dynamic_input!(model)
            push!(inputs, map(copy, targets))
        end
    finally
        reset_event!(event)
    end
    return event
end

"""
    run_event!(flows, event, river_indices, multiplier = 1.0)

Write mean river discharge [m³/s] to a steps × sites matrix. Each call
restores the same initial states. Scale horizontal conductivity and the
associated flow limit by a positive scalar or one multiplier per land cell.
Incoming discharge is held fixed as part of the event checkpoint.
The infiltration split, layer and root-zone moisture diagnostics and total storage are computed
at the end of the window. Cached canopy and snow diagnostics are also fully
restored at the final step. Use ordinary time stepping for daily diagnostic output.
"""
function run_event!(
        flows::AbstractMatrix{Float64}, event::SbmEvent, river_indices::AbstractVector{Int},
        multiplier::Union{Real, AbstractVector{<:Real}} = 1.0,
    )
    (; model, inputs, targets, cache) = event
    size(flows) == (length(inputs), length(river_indices)) ||
        throw(DimensionMismatch("expected steps × river sites"))
    ssf = model.routing.subsurface_flow
    ratio = ssf.parameters.horizontal_to_vertical_hydraulic_conductivity_ratio
    if multiplier isa AbstractVector
        axes(multiplier) == axes(ratio) || throw(DimensionMismatch("expected one multiplier per land cell"))
    end
    all(x -> isfinite(x) && x > 0, multiplier) ||
        throw(ArgumentError("conductivity multipliers must be finite and positive"))
    reset_event!(event)
    cache = event_canopy_cache(model, cache)
    ratio .*= multiplier
    ssf.parameters.kh_profile.kh_0 .*= multiplier
    ssf.variables.q_max .*= multiplier
    q = model.routing.river_flow.variables.q_average
    for (step, data) in enumerate(inputs)
        advance!(model.clock)
        foreach(copyto!, targets, data)
        storage_prev!(model, model.mass_balance)
        update_model!(model, cache, step == length(inputs))
        compute_mass_balance!(model, model.mass_balance)
        for (site, index) in enumerate(river_indices)
            flows[step, site] = q[index]
        end
    end
    return flows
end

"""
    run_events!(flows, events, river_indices, multiplier = 1.0; parallel = true)

Evaluate a single conductivity map across independent SBM windows. Supply one
output matrix and one separately initialized model per event. Do not share
mutable state, cache buffers or outputs across events. Prepare events serially
before running this function. The replay loop performs no NetCDF operations.

With Julia `-t1,2`, one default thread and two interactive threads can work on
three windows while retaining the single-thread routing kernels. Without
interactive threads or with `parallel = false`, replay is sequential.
"""
function run_events!(
        flows::AbstractVector, events::AbstractVector{<:SbmEvent},
        river_indices::AbstractVector{Int}, multiplier::Union{Real, AbstractVector{<:Real}} = 1.0;
        parallel::Bool = true,
    )
    indices = eachindex(flows, events)
    if !parallel || Threads.nthreads(:interactive) == 0 || length(indices) < 2
        for idx in indices
            run_event!(flows[idx], events[idx], river_indices, multiplier)
        end
        return flows
    end
    for idx in indices
        for prev in firstindex(events):(idx - 1)
            if events[idx].model.clock === events[prev].model.clock ||
                    events[idx].model.land.soil.variables.water_table_depth ===
                    events[prev].model.land.soil.variables.water_table_depth
                throw(ArgumentError("parallel events require independent models"))
            end
            Base.mightalias(flows[idx], flows[prev]) &&
                throw(ArgumentError("parallel event outputs must not overlap"))
        end
    end
    @sync for idx in indices
        if idx == first(indices)
            Threads.@spawn :default run_event!(flows[idx], events[idx], river_indices, multiplier)
        else
            Threads.@spawn :interactive run_event!(flows[idx], events[idx], river_indices, multiplier)
        end
    end
    return flows
end
