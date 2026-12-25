# Adapted from Wflow.jl v1.0.4 sbm.jl and soil/soil.jl
function land4(buf,model,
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
        snow4!(buf,snow, domain.land)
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

    soil4(buf,soil, atmospheric_forcing, (; snow, runoff, demand), config, dt)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
function soil4(buf,model,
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
    diag4!(model)
    # infiltration
    W.soil_temperature!(model, snow, temperature)
    W.infiltration_reduction_factor!(
        model;
        modelsnow = config.model.snow__flag,
        soil_infiltration_reduction = config.model.soil_infiltration_reduction__flag,
    )
    W.infiltration!(model)
    # unsaturated zone flow
    soil_sweep!(model,buf.buf)
    # soil evaporation and transpiration
    W.soil_evaporation!(model)
    W.transpiration!(model, dt)
    # actual infiltration and excess water
    W.actual_infiltration!(model)
    @inbounds for i in eachindex(v.actinfilt)
        a=water_flux_surface[i]
        path=p.pathfrac[i]
        b,c=W.actual_infiltration_soil_path(a,v.actinfilt[i],path,p.infiltcapsoil[i],p.infiltcappath[i],v.f_infiltration_reduction[i])
        v.actinfiltsoil[i]=b;v.actinfiltpath[i]=c
        v.excesswater[i]=a-v.actinfilt[i]-v.infiltexcess[i]
        v.excesswatersoil[i]=max(a*(1.0-path)-b,0.)
        v.excesswaterpath[i]=max(a*path-c,0.)
        u=sum(@view v.ustorelayerdepth[i][1:p.nlayers[i]])
        v.ustoredepth[i]=u
        v.ustorecapacity[i]=p.soilwatercapacity[i]-v.satwaterdepth[i]-u
    end
    W.capillary_flux!(model)
    @inbounds for i in eachindex(v.actleakage)
        v.actleakage[i]=max(0.,min(p.maxleakage[i],min(v.satwaterdepth[i],buf.deep[i])))
        v.recharge[i]=v.transfer[i]-v.actcapflux[i]-v.actleakage[i]-v.actevapsat[i]-v.soilevapsat[i]
    end
    v.actevap .= v.soilevap .+ v.transpiration .+ runoff.variables.ae_openw_r .+ runoff.variables.ae_openw_l .+ W.get_evaporation(demand.paddy)
    nothing
end
