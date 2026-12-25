using Wflow
using Logging: with_logger, NullLogger

function moselle(dir)
    config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
    config.dir_output = dir
    config.model.kinematic_wave__adaptive_time_step_flag = false
    config.model.land_kinematic_wave__time_step = 7200.0
    config.model.river_kinematic_wave__time_step = 3600.0
    config.model.soil_analytical_drainage__flag = true
    config.model.kinematic_wave__halley_flag = true
    return Wflow.Model(config)
end

# Break down run_timestep! and update_model! for the Moselle SBM configuration.
function timed_step!(model, times)
    (; routing, land, domain, clock, config, mass_balance) = model
    (; soil, runoff, demand) = land
    (; subsurface_flow) = routing
    (; boundary_conditions) = subsurface_flow
    times[1] += @elapsed begin
        Wflow.advance!(clock)
        Wflow.load_dynamic_input!(model)
        Wflow.storage_prev!(model, mass_balance)
    end
    times[2] += @elapsed Wflow.update_land_hydrology_model!(
        land, routing, domain, config, clock.dt, nothing, clock.time,
    )
    times[3] += @elapsed begin
        Wflow.update_river_storage_stage!(boundary_conditions.river, routing.river_flow)
        boundary_conditions.recharge.variables.rate .= soil.variables.recharge
        @assert !Wflow.do_water_demand(config)
        Wflow.kh_layered_profile!(soil, subsurface_flow, soil.parameters.kv_profile)
        Wflow.update_subsurface_flow_model!(subsurface_flow, soil, domain, clock.dt)
    end
    times[4] += @elapsed Wflow.update_soil_water_storage!(
        soil, (; runoff, demand, subsurface_flow), clock.dt,
    )
    times[5] += @elapsed Wflow.surface_routing!(model)
    times[6] += @elapsed begin
        Wflow.update_total_water_storage!(model)
        Wflow.compute_mass_balance!(model, mass_balance)
    end
    times[7] += @elapsed Wflow.write_output(model)
    return nothing
end

function profile_stages(days, save)
    mktempdir() do dir
        init = @elapsed model = moselle(dir)
        times = zeros(7)
        try
            for _ in 1:days
                timed_step!(model, times)
            end
            Wflow.write_netcdf_timestep(model, model.writer.endstate_writer)
        finally
            Wflow.close_files(model; delete_output = false)
        end
        if !isnothing(save)
            cp(dir, save)
        end
        println(join((days, init, times...), ','))
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    with_logger(NullLogger()) do
        println("days,init,forcing,land,subsurface,storage,surface,balance,output")
        profile_stages(1, nothing)
        for rep in 1:3
            profile_stages(31, rep == 3 ? get(ARGS, 1, nothing) : nothing)
        end
    end
end
