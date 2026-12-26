abstract type AbstractDemandModel end
abstract type AbstractAllocationModel end

"Land hydrology model with SBM soil model"
@with_kw struct LandHydrologySBM{D <: AbstractDemandModel, A <: AbstractAllocationModel} <:
    AbstractLandModel
    atmospheric_forcing::AtmosphericForcing
    vegetation_parameters::VegetationParameters
    interception::AbstractInterceptionModel
    snow::AbstractSnowModel
    land_surface_temperature::AbstractLandSurfaceTemperatureModel
    glacier::AbstractGlacierModel
    runoff::AbstractRunoffModel
    soil::SbmSoilModel
    demand::D
    allocation::A
end

"Initialize land hydrology model with SBM soil model"
function LandHydrologySBM(dataset::NCDataset, config::Config, domain::DomainLand)
    (; indices) = domain.network
    dt = Second(config.time.timestepsecs)
    n = length(indices)

    atmospheric_forcing = AtmosphericForcing(; n)
    do_land_surface_temperature = config.model.land_surface_temperature__flag
    if do_land_surface_temperature
        @reset atmospheric_forcing.wind_speed = fill(MISSING_VALUE, n)
        @reset atmospheric_forcing.net_radiation = fill(MISSING_VALUE, n)
    end
    vegetation_parameters = VegetationParameters(dataset, config, indices)
    if dt >= Hour(23)
        interception =
            GashInterceptionModel(dataset, config, indices, vegetation_parameters)
        @info "Using the Gash interception model since dt >= 23 hours."
    else
        interception = RutterInterceptionModel(vegetation_parameters, n)
        @info "Using the modified Rutter interception model since dt < 23 hours."
    end

    do_snow = config.model.snow__flag
    do_glacier = config.model.glacier__flag
    if do_snow
        snow = SnowHbvModel(dataset, config, indices)
    else
        snow = NoSnowModel(n)
    end
    if do_snow && do_glacier
        glacier_bc = SnowStateBC(; snow_storage = snow.variables.snow_storage)
        glacier = GlacierHbvModel(dataset, config, indices, dt, glacier_bc)
    elseif !do_snow && do_glacier
        @warn string(
            "Glacier processes can be modelled when snow modelling is enabled. To include ",
            "glacier modelling, set `snow__flag` to `true` in the Model section of the TOML file.",
        )
        glacier = NoGlacierModel(n)
    else
        glacier = NoGlacierModel(n)
    end
    runoff = OpenWaterRunoff(; n)

    soil = SbmSoilModel(dataset, config, vegetation_parameters, indices, dt)
    @. vegetation_parameters.rooting_depth =
        min(soil.parameters.soil_thickness * 0.99, vegetation_parameters.rooting_depth)

    if do_water_demand(config)
        allocation = AllocationLandModel(dataset, config, indices)
        demand = DemandModel(dataset, config, indices)
    else
        allocation = NoAllocationLandModel(n)
        demand = NoDemandModel(; n)
    end
    if do_land_surface_temperature
        land_surface_temperature = LandSurfaceTemperatureModel(n)
    else
        land_surface_temperature = NoLandSurfaceTemperatureModel()
    end

    return LandHydrologySBM(;
        atmospheric_forcing,
        vegetation_parameters,
        interception,
        snow,
        land_surface_temperature,
        glacier,
        runoff,
        soil,
        demand,
        allocation,
    )
end

function update_canopy_snow!(land::LandHydrologySBM, domain, config, dt, ::Nothing, time)
    (; interception, snow, atmospheric_forcing) = land
    update_interception_model!(interception, atmospheric_forcing, dt)

    update_bc_snow_model!(snow, (; interception))
    update_snow_model!(snow, atmospheric_forcing, dt)

    if config.model.snow_gravitational_transport__flag
        lateral_snow_transport!(snow, domain.land, dt)
    end
    return nothing
end

include("vegetation/canopy_snow_cache.jl")

# With no demand or reinfiltration, the surface flux reaching soil is independent
# of routing. Only open-water evaporation depends on the previous water depth.
function event_surface_fluxes!(
        land::LandHydrologySBM, routing::Routing, domain::Domain, dt::Float64,
        soil::SbmSoilModel, runoff::OpenWaterRunoff, snow::SnowHbvModel,
        interception::AbstractInterceptionModel,
    )
    (; atmospheric_forcing) = land
    (; canopy_gap_fraction) = land.vegetation_parameters
    (; potential_evaporation) = atmospheric_forcing
    (; potential_transpiration, potential_soilevaporation, water_flux_surface) =
        soil.boundary_conditions
    (; river_fraction, water_fraction) = domain.land.parameters
    (; runoff_land, actual_open_water_evaporation_land, net_runoff_river) = runoff.variables
    (; canopy_potevap, interception_rate) = interception.variables
    # The ordinary snow flux adds zero glacier melt here.
    rain = snow.variables.runoff
    depth = routing.overland_flow.variables.h
    @inbounds for i in eachindex(water_flux_surface)
        water = rain[i] + 0.0
        to_river = min(1.0, river_fraction[i]) * water
        to_land = min(1.0, water_fraction[i]) * water
        runoff_land[i] = to_land
        actual_open_water_evaporation_land[i] =
            water_fraction[i] * min(depth[i] / dt, potential_evaporation[i])
        water_flux_surface[i] = max(water - to_river - to_land + 0.0, 0.0)
        potential_transpiration[i] = max(0.0, canopy_potevap[i] - interception_rate[i])
        fraction = max(canopy_gap_fraction[i] - water_fraction[i] - river_fraction[i], 0.0)
        potential_soilevaporation[i] = fraction * potential_evaporation[i]
    end
    river_depth = routing.river_flow.variables.h
    for (i, cell) in enumerate(domain.river.network.land_indices)
        fraction = river_fraction[cell]
        net_runoff_river[cell] = min(1.0, fraction) * (rain[cell] + 0.0) -
            fraction * min(river_depth[i] / dt, potential_evaporation[cell])
    end
    return nothing
end

"Update land hydrology model with SBM soil model for a single timestep"
function update_land_hydrology_model!(
        land_hydrology_model::LandHydrologySBM,
        routing::Routing,
        domain::Domain,
        config::Config,
        dt::Float64,
        cache = nothing,
        time = nothing,
        diagnostics::Bool = true,
    )
    (; parameters) = domain.land
    (;
        glacier,
        snow,
        land_surface_temperature,
        interception,
        runoff,
        soil,
        demand,
        allocation,
        atmospheric_forcing,
    ) = land_hydrology_model

    if cache isa EventCanopyCache
        replay_canopy_snow!(
            land_hydrology_model, domain, config, dt, cache.cache, time, diagnostics,
        )
    else
        update_canopy_snow!(land_hydrology_model, domain, config, dt, cache, time)
    end

    if !diagnostics && cache isa EventCanopyCache &&
            !config.model.water_mass_balance__flag && !do_water_demand(config) &&
            !config.model.land_surface_water_reinfiltration__flag &&
            land_surface_temperature isa NoLandSurfaceTemperatureModel
        event_surface_fluxes!(
            land_hydrology_model, routing, domain, dt, soil, runoff, snow, interception,
        )
        update_soil_water_flow!(
            soil, atmospheric_forcing, (; snow, runoff, demand), config, dt, false,
        )
        return nothing
    end

    update_glacier_model!(glacier, atmospheric_forcing, dt)

    update_bc_open_water_runoff_model!(
        runoff,
        (; glacier, snow, interception),
        routing,
        domain.river.network,
    )
    update_open_water_runoff_model!(runoff, atmospheric_forcing, parameters, dt)

    if do_water_demand(config)
        (; potential_transpiration) = soil.boundary_conditions
        (; h3_high, h3_low) = soil.parameters
        potential_transpiration!(potential_transpiration, interception)
        @. soil.variables.h3 = feddes_h3(h3_high, h3_low, potential_transpiration)
    end
    update_water_demand_model!(demand, soil, dt)
    update_water_allocation_model!(allocation, demand, routing, domain, dt)

    soil_fraction!(soil, glacier, parameters)
    update_bc_soil_model!(
        soil,
        atmospheric_forcing,
        (; interception, runoff, demand, allocation, overland_flow = routing.overland_flow),
        domain,
        config,
        dt,
    )

    update_soil_water_flow!(
        soil, atmospheric_forcing, (; snow, runoff, demand), config, dt, diagnostics,
    )
    @. soil.variables.actual_evapotranspiration += interception.variables.interception_rate

    # Update land surface temperature if enabled
    wind_measurement_height = config.model.land_surface_wind__speed_reference_height
    update_land_surface_temperature!(
        land_surface_temperature,
        soil,
        atmospheric_forcing,
        parameters,
        wind_measurement_height,
    )
    return nothing
end

"""
Update the total water storage per cell at the end of a timestep.

# Arguments
- `model`: The land hydrology model `LandHydrologySBM` with the SBM soil model.
- `domain`: Containing shared river and land parameters and network information (e.g. active
    indices).
- `routing`: Containing routing models.
"""
function update_total_water_storage!(
        land_hydrology_model::LandHydrologySBM,
        domain::Domain,
        routing::Routing,
    )
    (; overland_flow, river_flow) = routing
    (; interception, snow, glacier, soil, demand) = land_hydrology_model
    (; total_storage, unsaturated_store_depth, saturated_water_depth) = soil.variables

    (; river_fraction, area) = domain.land.parameters
    (; flow_width, flow_length) = domain.river.parameters

    # Set the total storage to zero
    fill!(total_storage, 0)

    # Burn the river routing values
    for (i, index_river) in enumerate(domain.river.network.land_indices)
        total_storage[index_river] = (
            (river_flow.variables.h[i] * flow_width[i] * flow_length[i]) /
                (area[index_river])
        )
    end

    # Add storage from interception, snow and glacier models
    total_storage .+=
        get_snow_storage(snow) .+ get_snow_water(snow) .+
        get_glacier_store(glacier) .* get_glacier_fraction(glacier) .+
        interception.variables.canopy_storage .+ get_water_depth(demand.paddy)

    # Chunk the data for parallel computing
    n = length(unsaturated_store_depth)
    threaded_foreach(1:n; basesize = 1000) do i
        sub_surface = unsaturated_store_depth[i] + saturated_water_depth[i]
        lateral = overland_flow.variables.h[i] * (1 - river_fraction[i])

        # Add everything to the total water storage
        total_storage[i] += sub_surface + lateral
    end
    return nothing
end
