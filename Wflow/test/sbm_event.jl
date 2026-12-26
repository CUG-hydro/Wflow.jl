@testitem "SBM event replay restores states and conductivity" begin
    mktempdir() do dir
        config = Wflow.Config(joinpath(@__DIR__, "sbm_config.toml"))
        config.dir_output = dir
        model = Wflow.Model(config)
        try
            Wflow.run_timestep!(model; write_model_output = false)
            initial = model.clock.time
            ssf = model.routing.subsurface_flow
            initial_kh = copy(ssf.parameters.kh_profile.kh_0)
            event = Wflow.SbmEvent(model, 2; reuse_canopy = true)
            @test model.clock.time == initial
            sites = [1, 3, 5]
            expected = zeros(2, 3)
            for step in 1:2
                Wflow.run_timestep!(model; write_model_output = false)
                expected[step, :] .= model.routing.river_flow.variables.q_average[sites]
            end
            diagnostics = (
                :actual_infiltration_soil, :actual_infiltration_compacted_soil,
                :excess_water_soil, :excess_water_compacted_soil,
                :total_storage, :volumetric_water_content, :relative_volumetric_water_content,
                :root_zone_storage, :volumetric_water_content_root_zone,
                :relative_volumetric_water_content_root_zone,
            )
            reference = map(field -> copy(getproperty(model.land.soil.variables, field)), diagnostics)
            canopy = map(copy, Wflow.canopy_snow_outputs(model.land))
            flows = similar(expected)
            @test_throws DimensionMismatch Wflow.run_event!(flows, event, sites, [1.0])
            @test_throws ArgumentError Wflow.run_event!(flows, event, sites, -0.5)
            Wflow.run_event!(flows, event, sites, fill(1.25, length(initial_kh)))
            @test ssf.parameters.kh_profile.kh_0 == 1.25 .* initial_kh
            Wflow.run_event!(flows, event, sites)
            @test isequal(flows, expected)
            for (field, values) in zip(diagnostics, reference)
                @test isequal(getproperty(model.land.soil.variables, field), values)
            end
            @test isequal(canopy, Wflow.canopy_snow_outputs(model.land))
            @test ssf.parameters.kh_profile.kh_0 == initial_kh
            # The second step must still check dynamic forcing on replay.
            event.inputs[2][1][1] += 1.0
            @test_throws ArgumentError Wflow.run_event!(flows, event, sites)
            Wflow.reset_event!(event)
            @test model.clock.time == initial
        finally
            Wflow.close_files(model)
        end
    end
end

@testitem "Independent SBM event windows match serial replay" begin
    mktempdir() do dir
        events = Wflow.SbmEvent[]
        try
            for start in (0, 2)
                config = Wflow.Config(joinpath(@__DIR__, "sbm_config.toml"))
                config.dir_output = joinpath(dir, string(start))
                model = Wflow.Model(config)
                for _ in 1:start
                    Wflow.run_timestep!(model; write_model_output = false)
                end
                push!(events, Wflow.SbmEvent(model, 2; reuse_canopy = true))
            end
            sites = [1, 3, 5]
            flows = [zeros(2, length(sites)) for _ in events]
            reference = similar.(flows)
            for multiplier in (1.0, 0.85)
                Wflow.run_events!(reference, events, sites, multiplier; parallel = false)
                Wflow.run_events!(flows, events, sites, multiplier)
                @test isequal(flows, reference)
            end
            @test_throws DimensionMismatch Wflow.run_events!(flows, events[1:1], sites)
            if Threads.nthreads(:interactive) > 0
                @test_throws ArgumentError Wflow.run_events!(flows, fill(first(events), 2), sites)
                @test_throws ArgumentError Wflow.run_events!(fill(first(flows), 2), events, sites)
            end
        finally
            for event in events
                Wflow.close_files(event.model)
            end
        end
    end
end

@testitem "Fixed-step discharge replay restores subsurface diagnostics" begin
    for (balance, step) in ((false, 86400.0), (true, 86400.0), (false, 43200.0))
        mktempdir() do dir
            config = Wflow.Config(joinpath(@__DIR__, "sbm_config.toml"))
            config.dir_output = dir
            config.model.kinematic_wave__adaptive_time_step_flag = false
            config.model.land_kinematic_wave__time_step = 7200.0
            config.model.river_kinematic_wave__time_step = 3600.0
            config.model.subsurface_kinematic_wave__time_step = step
            config.model.water_mass_balance__flag = balance
            model = Wflow.Model(config)
            try
                Wflow.run_timestep!(model; write_model_output = false)
                event = Wflow.SbmEvent(model, 3)
                reference = zeros(3, 3)
                sites = [1, 3, 5]
                for i in 1:3
                    Wflow.run_timestep!(model; write_model_output = false)
                    reference[i, :] .= model.routing.river_flow.variables.q_average[sites]
                end
                ssf = model.routing.subsurface_flow
                diagnostic = deepcopy(ssf.variables)
                recharge = deepcopy(ssf.boundary_conditions.recharge.variables)
                @test isequal(Wflow.run_event!(similar(reference), event, sites), reference)
                for (before, after) in (
                        (diagnostic, ssf.variables),
                        (recharge, ssf.boundary_conditions.recharge.variables),
                    )
                    @test all(
                        field -> isequal(getfield(before, field), getfield(after, field)),
                        fieldnames(typeof(before)),
                    )
                end
            finally
                Wflow.close_files(model)
            end
        end
    end
end
