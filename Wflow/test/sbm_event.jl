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
            storage = copy(model.land.soil.variables.total_storage)
            flows = similar(expected)
            @test_throws DimensionMismatch Wflow.run_event!(flows, event, sites, [1.0])
            @test_throws ArgumentError Wflow.run_event!(flows, event, sites, -0.5)
            Wflow.run_event!(flows, event, sites, fill(1.25, length(initial_kh)))
            @test ssf.parameters.kh_profile.kh_0 == 1.25 .* initial_kh
            Wflow.run_event!(flows, event, sites)
            @test isequal(flows, expected)
            @test isequal(model.land.soil.variables.total_storage, storage)
            @test ssf.parameters.kh_profile.kh_0 == initial_kh
            Wflow.reset_event!(event)
            @test model.clock.time == initial
        finally
            Wflow.close_files(model)
        end
    end
end
