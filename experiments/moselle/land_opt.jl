# Adapted from Wflow.jl v1.0.4 sbm.jl and soil/soil.jl
function land_opt(buf,model,
    routing,
    domain,
    config,
    dt,
)
    (; parameters) = domain.land
    (; glacier, snow, interception, runoff, soil, demand, allocation, atmospheric_forcing) =
        model

    W.update!(interception, atmospheric_forcing)

    W.update_boundary_conditions!(snow, (; interception))
    W.update!(snow, atmospheric_forcing)
    if config.model.snow_gravitational_transport__flag
        W.lateral_snow_transport!(snow, domain.land)
    end

    W.update!(glacier, atmospheric_forcing)

    W.update_boundary_conditions!(
        runoff,
        (; glacier, snow, interception),
        routing,
        domain.river.network,
    )
    W.update!(runoff, atmospheric_forcing, parameters)

    if W.do_water_demand(config)
        (; potential_transpiration) = soil.boundary_conditions
        (; h3_high, h3_low) = soil.parameters
        potential_transpiration .= W.get_potential_transpiration(interception)
        @. soil.variables.h3 = W.feddes_h3(h3_high, h3_low, potential_transpiration, dt)
    end
    W.update_water_demand!(demand, soil)
    W.update_water_allocation!(allocation, demand, routing, domain, dt)

    W.soil_fraction!(soil, glacier, parameters)
    W.update_boundary_conditions!(
        soil,
        atmospheric_forcing,
        (; interception, runoff, demand, allocation),
    )

    soil_opt(buf,soil, atmospheric_forcing, (; snow, runoff, demand), config, dt)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
function soil_opt(buf,model,
    atmospheric_forcing,
    external_models,
    config,
    dt,
)
    (; snow, runoff, demand) = external_models
    (; temperature) = atmospheric_forcing
    (; water_flux_surface) = model.boundary_conditions
    v = model.variables
    p = model.parameters

    # mainly required for external state changes (e.g. through BMI)
    W.update_diagnostic_vars!(model)
    # infiltration
    W.soil_temperature!(model, snow, temperature)
    W.infiltration_reduction_factor!(
        model;
        modelsnow = config.model.snow__flag,
        soil_infiltration_reduction = config.model.soil_infiltration_reduction__flag,
    )
    W.infiltration!(model)
    # unsaturated zone flow
    soil_sweep!(model,buf)
    # soil evaporation and transpiration
    W.soil_evaporation!(model)
    W.transpiration!(model, dt)
    # actual infiltration and excess water
    W.actual_infiltration!(model)
    @. v.excesswater = water_flux_surface - v.actinfilt - v.infiltexcess
    W.actual_infiltration_soil_path!(model)
    @. v.excesswatersoil =
        max(water_flux_surface * (1.0 - p.pathfrac) - v.actinfiltsoil, 0.0)
    @. v.excesswaterpath = max(water_flux_surface * p.pathfrac - v.actinfiltpath, 0.0)
    # recompute the unsaturated store and ustorecapacity (for capillary flux)
    W.ustoredepth!(model)
    @. v.ustorecapacity = p.soilwatercapacity - v.satwaterdepth - v.ustoredepth
    # capillary flux and leakage
    W.capillary_flux!(model)
    W.leakage!(model)
    # recharge rate to the saturated store
    @. v.recharge =
        (v.transfer - v.actcapflux - v.actleakage - v.actevapsat - v.soilevapsat)
    # total actual evapotranspiration
    v.actevap .=
        v.soilevap .+ v.transpiration .+ runoff.variables.ae_openw_r .+
        runoff.variables.ae_openw_l .+ W.get_evaporation(demand.paddy)
    return nothing
end
