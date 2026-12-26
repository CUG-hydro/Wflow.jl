@testitem "unit: upstream selection respects pits and unions" begin
    # Rows are in topological order, not storage order. The second basin
    # is disconnected by a pit in the land routing lists.
    order = [4, 2, 1, 5, 3]
    upstream_nodes = [Int[], Int[], [4, 2], Int[], [5]]
    network = Wflow.NetworkLand(; order, upstream_nodes)
    selected = Wflow.gauge_selection(network, [1, 4])
    @test selected.cells == [1, 2, 4]
    @test selected.index == [1, 2, 0, 3, 0]
    @test Wflow.gauge_selection(network, [3, 1]).cells == collect(1:5)
    @test Wflow.cached_input_equal([NaN], [reinterpret(Float64, 0x7ff8000000000001)])
    @test !Wflow.cached_input_equal([-0.0], [0.0])
end

@testitem "Fixed-step gauge replay preserves selected flows and states" begin
    mktempdir() do dir
        config = Wflow.Config(joinpath(@__DIR__, "sbm_config.toml"))
        config.dir_output = dir
        config.model.kinematic_wave__adaptive_time_step_flag = false
        config.model.land_kinematic_wave__time_step = 7200.0
        config.model.river_kinematic_wave__time_step = 3600.0
        config.model.soil_analytical_drainage__flag = true
        config.model.kinematic_wave__halley_flag = true
        model = Wflow.Model(config)
        try
            Wflow.run_timestep!(model; write_model_output = false)
            sites = [2778, 5, 2778]
            n = model.land.soil.n
            @test_throws ArgumentError Wflow.prepare_gauge_event!(Wflow.SbmEvent(model, 1), sites)
            source = Wflow.SbmEvent(model, 3; reuse_canopy = true)
            @test_throws ArgumentError Wflow.prepare_gauge_event!(source, Int[])
            if Threads.nthreads() == 1
                @test_throws BoundsError Wflow.prepare_gauge_event!(source, [0])
                gauge = Wflow.prepare_gauge_event!(source, sites)
                @test model.clock.time == source.time
                @test isempty(setdiff(gauge.land_indices, 1:n))
                @test 0 < length(gauge.land_indices) < n
                reduced = gauge.event.model
                @test reduced.land.soil.parameters.vegetation_parameter_set.canopy_gap_fraction ===
                    reduced.land.vegetation_parameters.canopy_gap_fraction
                @test reduced.land.soil.variables.water_table_depth !==
                    model.land.soil.variables.water_table_depth
                expected = zeros(3, 3)
                actual = similar(expected)
                for multiplier in (0.85, collect(range(0.7, 1.3; length = n)), 1.2)
                    Wflow.run_event!(expected, source, sites, multiplier)
                    Wflow.run_gauge_event!(actual, gauge, multiplier)
                    @test isequal(actual, expected)
                    @test isequal(
                        reduced.land.soil.variables.unsaturated_layer_depth,
                        model.land.soil.variables.unsaturated_layer_depth[gauge.land_indices],
                    )
                    @test isequal(
                        reduced.routing.river_flow.boundary_conditions.reservoir.variables.storage,
                        model.routing.river_flow.boundary_conditions.reservoir.variables.storage,
                    )
                end
                @test_throws DimensionMismatch Wflow.run_gauge_event!(actual, gauge, [1.0])
                @test_throws ArgumentError Wflow.run_gauge_event!(actual, gauge, fill(NaN, n))
                @test_throws DimensionMismatch Wflow.run_gauge_event!(zeros(3, 1), gauge)
            else
                @test_throws ArgumentError Wflow.prepare_gauge_event!(source, sites)
            end
        finally
            Wflow.close_files(model)
        end
    end
end
