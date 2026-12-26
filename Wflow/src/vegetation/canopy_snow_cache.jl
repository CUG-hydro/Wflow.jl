"""
    cache = CanopySnowCache(model)
    run_timestep!(model; update_func = cache)

Record canopy and HBV snow outputs on the first pass through a short SBM event.
Reuse the same cache for serial calibration runs starting from the same event state.
Only downstream parameters (e.g. horizontal conductivity) may vary. Build a separate
cache per event and keep domain connectivity fixed. Changes to forcing, snow or
canopy states or parameters require a new cache. Glacier coupling is unsupported.

Each recorded step stores up to 25 Float64 arrays (about 10 MB per 50,000 cells).
"""
struct CanopySnowCache{T, P, I, O}
    parameters::P
    steps::Dict{T, Tuple{I, O}}
end

function canopy_snow_parameters(land, domain, config, dt)
    (; interception, snow, glacier, vegetation_parameters) = land
    snow isa SnowHbvModel && glacier isa NoGlacierModel ||
        throw(ArgumentError("canopy/snow replay requires HBV snow without glaciers"))
    vegetation = vegetation_parameters
    params = snow.parameters
    network = domain.land.network
    # With cyclic LAI, these three arrays are outputs, otherwise they are inputs.
    fixed_canopy = if isnothing(vegetation.leaf_area_index)
        (
            vegetation.canopy_gap_fraction,
            vegetation.maximum_canopy_storage,
            canopy_ratio(interception),
        )
    else
        (
            vegetation.storage_wood,
            vegetation.light_extinction_coefficient,
            vegetation.storage_specific_leaf,
        )
    end
    return (
        dt, typeof(interception), config.model.snow_gravitational_transport__flag,
        network.indices, network.order, network.local_drain_direction,
        network.upstream_nodes.offsets, network.upstream_nodes.sources,
        domain.land.parameters.slope, vegetation.crop_coefficient, fixed_canopy...,
        params.degree_day_factor, params.temperature_threshold_snowfall,
        params.temperature_interval_snowfall, params.temperature_threshold_melt,
        params.water_holding_capacity,
    )
end

canopy_ratio(model::GashInterceptionModel) = model.parameters.evaporation_to_precipitation_ratio
canopy_ratio(::RutterInterceptionModel) = nothing

function canopy_snow_inputs(land)
    forcing = land.atmospheric_forcing
    snow = land.snow.variables
    return (
        forcing.precipitation, forcing.potential_evaporation, forcing.temperature,
        land.vegetation_parameters.leaf_area_index, land.interception.variables.canopy_storage,
        snow.snow_storage, snow.snow_water,
    )
end

function canopy_snow_outputs(land)
    vegetation = land.vegetation_parameters
    canopy = land.interception.variables
    snow = land.snow.variables
    bc = land.snow.boundary_conditions
    ratio = canopy_ratio(land.interception)
    return (
        vegetation.canopy_gap_fraction, vegetation.maximum_canopy_storage,
        canopy.canopy_potevap, canopy.throughfall, canopy.interception_rate,
        canopy.stemflow, canopy.canopy_storage, snow.snow_storage, snow.snow_water,
        snow.snow_water_equivalent, snow.snow_melt, snow.runoff, snow.snow_in,
        snow.snow_out, bc.effective_precip, bc.snow_precip, bc.liquid_precip,
        (isnothing(ratio) ? () : (ratio,))...,
    )
end

function CanopySnowCache(model::AbstractModel{<:SbmModel})
    (; land, domain, config, clock) = model
    parameters = canopy_snow_parameters(land, domain, config, clock.dt)
    inputs = canopy_snow_inputs(land)
    outputs = canopy_snow_outputs(land)
    steps = Dict{typeof(clock.time), Tuple{typeof(inputs), typeof(outputs)}}()
    return CanopySnowCache(deepcopy(parameters), steps)
end

(cache::CanopySnowCache)(model::AbstractModel{<:SbmModel}) = update_model!(model, cache)

# Static parameters stay fixed throughout a replay. Validate them once at
# the event boundary and still check every incoming state and forcing.
struct EventCanopyCache{C}
    cache::C
end

event_canopy_cache(model, ::Nothing) = nothing

function event_canopy_cache(model, cache::CanopySnowCache)
    check_canopy_parameters(model.land, model.domain, model.config, model.clock.dt, cache)
    return EventCanopyCache(cache)
end

function check_canopy_parameters(land, domain, config, dt, cache)
    isequal(cache.parameters, canopy_snow_parameters(land, domain, config, dt)) ||
        throw(ArgumentError("domain or canopy/snow parameters changed; rebuild cache"))
    return nothing
end

function update_canopy_snow!(land, domain, config, dt, cache::CanopySnowCache, time)
    check_canopy_parameters(land, domain, config, dt, cache)
    return replay_canopy_snow!(land, domain, config, dt, cache, time, true)
end

# The common replay case is bitwise identical. Use isequal when byte
# comparison fails to retain its handling of different NaN payloads.
cached_input_equal(a, b) = isequal(a, b)
function cached_input_equal(a::Vector{Float64}, b::Vector{Float64})
    length(a) == length(b) || return false
    match = ccall(:memcmp, Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Csize_t), a, b, sizeof(a))
    return iszero(match) || isequal(a, b)
end

function replay_canopy_snow!(land, domain, config, dt, cache, time, diagnostics)
    inputs = canopy_snow_inputs(land)
    outputs = canopy_snow_outputs(land)
    step = get(cache.steps, time, nothing)
    if isnothing(step)
        snapshot = deepcopy(inputs)
        update_canopy_snow!(land, domain, config, dt, nothing, time)
        cache.steps[time] = (snapshot, map(copy, outputs))
    else
        all(map(cached_input_equal, step[1], inputs)) ||
            throw(ArgumentError("forcing or incoming canopy/snow state changed at $time"))
        if diagnostics || config.model.water_mass_balance__flag
            foreach(copyto!, outputs, step[2])
        else
            # Gap fraction, potential evaporation, interception, canopy storage,
            # solid and liquid snow storage, and runoff drive subsequent updates.
            for i in (1, 3, 5, 7, 8, 9, 12)
                copyto!(outputs[i], step[2][i])
            end
        end
    end
    return nothing
end
