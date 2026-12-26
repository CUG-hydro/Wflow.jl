# Single-thread Moselle replay. Optional first argument is a spatial multiplier file
# (one Float64 per active cell in Wflow order). No simulation output is written.
using Wflow
using Dates: DateTime
include("sbm_land_timings.jl")
include("sbm_routing_timings.jl")

function stage_event!(
        times, flows, event, site, multiplier, land_step = Wflow.update_land_hydrology_model!,
        ssf_step = Wflow.update_event_subsurface!,
        slope_step = Wflow.update_overland_flow_model!,
    )
    (; model, inputs, targets, cache) = event
    (; land, routing, domain, config, clock, mass_balance) = model
    (; soil, runoff, allocation, demand) = land
    (; overland_flow, river_flow, subsurface_flow) = routing
    (; boundary_conditions) = subsurface_flow
    (; reservoir) = river_flow.boundary_conditions
    @assert !Wflow.do_water_demand(config)
    @assert !config.model.land_surface_water_reinfiltration__flag
    times[1] += @elapsed begin
        Wflow.reset_event!(event)
        cache = Wflow.event_canopy_cache(model, cache)
        subsurface_flow.parameters.horizontal_to_vertical_hydraulic_conductivity_ratio .*= multiplier
        subsurface_flow.parameters.kh_profile.kh_0 .*= multiplier
        subsurface_flow.variables.q_max .*= multiplier
    end
    for (step, data) in enumerate(inputs)
        times[2] += @elapsed begin
            Wflow.advance!(clock)
            foreach(copyto!, targets, data)
            Wflow.storage_prev!(model, mass_balance)
        end
        times[3] += @elapsed land_step(
            land, routing, domain, config, clock.dt, cache, clock.time, step == length(inputs),
        )
        times[4] += @elapsed begin
            Wflow.update_river_storage_stage!(boundary_conditions.river, river_flow)
            boundary_conditions.recharge.variables.rate .= soil.variables.recharge
            Wflow.kh_layered_profile!(soil, subsurface_flow, soil.parameters.kv_profile)
            ssf_step(
                subsurface_flow, soil, domain, clock.dt,
                step == length(inputs) || config.model.water_mass_balance__flag,
            )
        end
        times[5] += @elapsed Wflow.update_soil_water_storage!(
            soil, (; runoff, demand, subsurface_flow), clock.dt, step == length(inputs),
            config.model.water_mass_balance__flag,
        )
        times[6] += @elapsed begin
            Wflow.update_lateral_inflow!(
                overland_flow, (; soil, allocation, subsurface_flow), domain, config, clock.dt,
            )
            slope_step(overland_flow, domain.land, clock.dt)
        end
        times[7] += @elapsed begin
            Wflow.update_lateral_inflow!(
                river_flow, (; allocation = river_flow.allocation, runoff, overland_flow, subsurface_flow),
                domain, clock.dt,
            )
            Wflow.update_inflow!(
                reservoir, river_flow, (; overland_flow, subsurface_flow), domain.reservoir.network,
            )
            Wflow.update_river_flow_model!(river_flow, domain, clock)
        end
        times[8] += @elapsed begin
            step == length(inputs) && Wflow.update_total_water_storage!(model)
            Wflow.compute_mass_balance!(model, mass_balance)
            flows[step] = river_flow.variables.q_average[site]
        end
    end
    return flows
end

function measure_events(
        events, site, multiplier, reference, land_step = Wflow.update_land_hydrology_model!,
        ssf_step = Wflow.update_event_subsurface!,
        slope_step = Wflow.update_overland_flow_model!,
    )
    times = zeros(8)
    for (event, expected) in zip(events, reference)
        flows = stage_event!(
            times, similar(expected), event, site, multiplier, land_step, ssf_step, slope_step,
        )
        @assert isequal(flows, expected)
    end
    return times
end

function benchmark_windows(model, multiplier)
    network = model.domain.river.network
    path = Wflow.input_path(model.config, "staticmaps-moselle.nc")
    site = Wflow.NCDataset(path) do ds
        gauges = Wflow.read_standardized(ds, "wflow_gauges_grdc", (x = :, y = :, time = 1))
        only(findall(isequal(9116084), gauges[network.indices]))
    end
    events = map((34:51, 55:72, 146:163)) do window
        while model.clock.iteration < first(window) - 1
            Wflow.run_timestep!(model; write_model_output = false)
        end
        Wflow.SbmEvent(model, length(window); reuse_canopy = true)
    end
    reference = map(events) do event
        Wflow.run_event!(zeros(length(event.inputs), 1), event, [site], multiplier)
    end
    if get(ENV, "WFLOW_LAND_TIMINGS", "0") == "1"
        return measure_land(events, site, multiplier, reference)
    elseif get(ENV, "WFLOW_ROUTING_TIMINGS", "0") == "1"
        return measure_routing(events, site, multiplier, reference)
    end
    measure_events(events, site, multiplier, reference)
    println("rep,reset,input,land,subsurface,soil_storage,overland,river,output,total_s")
    for rep in 1:5
        GC.gc()
        times = measure_events(events, site, multiplier, reference)
        println(join((rep, times..., sum(times)), ','))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    mktempdir() do dir
        config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
        config.time.endtime = DateTime(2001, 1, 1)
        config.dir_output = dir
        config.model.cold_start__flag = false
        config.model.kinematic_wave__adaptive_time_step_flag = false
        config.model.land_kinematic_wave__time_step = 7200.0
        config.model.river_kinematic_wave__time_step = 3600.0
        config.model.soil_analytical_drainage__flag = true
        config.model.kinematic_wave__halley_flag = true
        model = Wflow.Model(config)
        try
            Wflow.load_fixed_forcing!(model)
            multiplier = isempty(ARGS) ? ones(model.land.soil.n) : parse.(Float64, readlines(only(ARGS)))
            benchmark_windows(model, multiplier)
        finally
            Wflow.close_files(model)
        end
    end
end
