# Run with julia --project=Wflow -t1 Wflow/benchmark/canopy_snow.jl [days]
using Wflow
using Test
using Logging: NullLogger, with_logger

function check_replay(days)
    mktempdir() do dir
        config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
        config.dir_output = dir
        config.model.soil_analytical_drainage__flag = true
        cache = nothing
        reference = []
        for mode in (:reference, :record, :replay, :changed)
            model = Wflow.Model(config)
            try
                if mode == :record
                    cache = Wflow.CanopySnowCache(model)
                elseif mode == :changed
                    model.land.snow.variables.snow_storage[1] += 0.01
                    @test_throws ArgumentError Wflow.run_timestep!(
                        model; update_func = cache, write_model_output = false,
                    )
                    break
                end
                update_func = mode == :reference ? Wflow.update_model! : cache
                seconds = 0.0
                for step in 1:days
                    elapsed = @elapsed Wflow.run_timestep!(
                        model; update_func, write_model_output = false,
                    )
                    step > 1 && (seconds += elapsed)
                    fields = (
                        Wflow.canopy_snow_outputs(model.land)...,
                        model.routing.river_flow.variables.q,
                        model.land.soil.variables.total_storage,
                    )
                    if mode == :reference
                        push!(reference, map(copy, fields))
                    else
                        @test isequal(fields, reference[step])
                        @test length(cache.steps) == (mode == :record ? step : days)
                    end
                end
                println("mode=$mode days_after_warmup=$(days - 1) seconds=$seconds")
            finally
                Wflow.close_files(model)
            end
        end
        println("cache_bytes=", Base.summarysize(cache))
    end
end

with_logger(NullLogger()) do
    check_replay(parse(Int, get(ARGS, 1, "3")))
end
