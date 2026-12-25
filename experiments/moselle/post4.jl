# Adapted from Wflow 1.0.4 src/soil/soil.jl, see Wflow-LICENSE.txt
function boundary4!(
    model,
    atmospheric_forcing,
    external_models,
)
    (; interception, runoff, demand, allocation) = external_models
    (; potential_transpiration, water_flux_surface, potential_soilevaporation) =
        model.boundary_conditions

    potential_transpiration .= max.(0.0,interception.variables.canopy_potevap .- interception.variables.interception_rate)

    @. potential_soilevaporation =
        model.parameters.soil_fraction * atmospheric_forcing.potential_evaporation
    W.evaporation!(demand.paddy, potential_soilevaporation)
    potential_soilevaporation .= potential_soilevaporation .- W.get_evaporation(demand.paddy)

    water_flux_surface .=
        max.(
            runoff.boundary_conditions.water_flux_surface .+
            W.get_irrigation_allocated(allocation) .- runoff.variables.runoff_river .-
            runoff.variables.runoff_land .+ W.get_water_depth(demand.paddy),
            0.0,
        )
    return nothing
end
function post4!(model, external_models)
    (; runoff, demand, subsurface_flow) = external_models
    (; runoff_land, ae_openw_l) = runoff.variables
    p = model.parameters
    v = model.variables

    zi = W.get_water_depth(subsurface_flow)
    exfiltsatwater = W.get_exfiltwater(subsurface_flow)
    rootingdepth = W.get_rootingdepth(model)

    n = length(model.variables.zi)
    @inbounds for i=1:n
        depth=zi[i]*1000.0
        ex=exfiltsatwater[i]*1000.0
        ustorelayerthickness = W.set_layerthickness(depth, p.sumlayers[i], p.act_thickl[i])
        n_unsatlayers = W.number_of_active_layers(ustorelayerthickness)
        # exfiltration from ustore
        ustorelayerdepth = v.ustorelayerdepth[i]
        exfiltustore = 0.0
        for k in v.n_unsatlayers[i]:-1:1
            if k <= n_unsatlayers
                exfiltustore = max(
                    0,
                    ustorelayerdepth[k] -
                    ustorelayerthickness[k] * (p.theta_s[i] - p.theta_r[i]),
                )
            else
                exfiltustore = ustorelayerdepth[k]
            end
            ustorelayerdepth =
                Base.setindex(ustorelayerdepth, ustorelayerdepth[k] - exfiltustore, k)
            if k > 1
                ustorelayerdepth = Base.setindex(
                    ustorelayerdepth,
                    ustorelayerdepth[k - 1] + exfiltustore,
                    k - 1,
                )
            end
        end

        ustoredepth = sum(@view ustorelayerdepth[1:n_unsatlayers])
        sbm_runoff = max(
            0.0,
            exfiltustore +
            ex +
            v.excesswater[i] +
            runoff_land[i] +
            v.infiltexcess[i],
        )

        # volumetric water content per soil layer and root zone
        vwc = v.vwc[i]
        vwc_perc = v.vwc_perc[i]
        for k in 1:p.nlayers[i]
            if k <= n_unsatlayers
                vwc = Base.setindex(
                    vwc,
                    (
                        ustorelayerdepth[k] +
                        (p.act_thickl[i][k] - ustorelayerthickness[k]) *
                        (p.theta_s[i] - p.theta_r[i])
                    ) / p.act_thickl[i][k] + p.theta_r[i],
                    k,
                )
            else
                vwc = Base.setindex(vwc, p.theta_s[i], k)
            end
            vwc_perc = Base.setindex(vwc_perc, (vwc[k] / p.theta_s[i]) * 100.0, k)
        end

        rootstore_unsat = 0
        for k in 1:n_unsatlayers
            rootstore_unsat =
                rootstore_unsat +
                min(
                    1.0,
                    (
                        max(0.0, rootingdepth[i] - p.sumlayers[i][k]) /
                        ustorelayerthickness[k]
                    ),
                ) * ustorelayerdepth[k]
        end

        rootstore_sat = max(0.0, rootingdepth[i] - depth) * (p.theta_s[i] - p.theta_r[i])
        rootstore = rootstore_sat + rootstore_unsat
        vwc_root = rootstore / rootingdepth[i] + p.theta_r[i]
        vwc_percroot = (vwc_root / p.theta_s[i]) * 100.0

        satwaterdepth = (p.soilthickness[i] - depth) * (p.theta_s[i] - p.theta_r[i])
        ustorecapacity = p.soilwatercapacity[i] - satwaterdepth - ustoredepth

        # update the outputs and states
        v.n_unsatlayers[i] = n_unsatlayers
        v.ustorelayerdepth[i] = ustorelayerdepth
        v.ustorelayerthickness[i] = ustorelayerthickness
        v.ustorecapacity[i] = ustorecapacity
        v.n_unsatlayers[i] = n_unsatlayers
        v.ustoredepth[i] = ustoredepth
        v.satwaterdepth[i] = satwaterdepth
        v.exfiltsatwater[i] = ex
        v.exfiltustore[i] = exfiltustore
        v.runoff[i] = sbm_runoff
        v.vwc[i] = vwc
        v.vwc_perc[i] = vwc_perc
        v.rootstore[i] = rootstore
        v.vwc_root[i] = vwc_root
        v.vwc_percroot[i] = vwc_percroot
        v.zi[i] = depth
        v.total_soilwater_storage[i] = satwaterdepth + ustoredepth
    end
    # update runoff and net_runoff (the runoff rate depends on the presence of paddy fields
    # and the h_max parameter of a paddy field)
    W.update_runoff!(demand.paddy, v.runoff)
    @. v.net_runoff = v.runoff - ae_openw_l
    return nothing
end
# Adapted from Wflow.jl v1.0.4 sbm.jl and soil/soil.jl
function land_final(buf,model,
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
    boundary4!(
        soil,
        atmospheric_forcing,
        (; interception, runoff, demand, allocation),
    )

    soil4(buf,soil, atmospheric_forcing, (; snow, runoff, demand), config, dt)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
