# Run with -t1,2 to keep routing serial within each independent event.
using Wflow
using Dates: DateTime
using Statistics: median
import SHA

function window_model(dir, first_day)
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
        for _ in 1:(first_day - 1)
            Wflow.run_timestep!(model; write_model_output = false)
        end
        return Wflow.SbmEvent(model, 18; reuse_canopy = true)
    catch
        Wflow.close_files(model)
        rethrow()
    end
end

function benchmark_replay(events, multiplier, repetitions)
    model = first(events).model
    path = Wflow.input_path(model.config, "staticmaps-moselle.nc")
    site = Wflow.NCDataset(path) do ds
        gauges = Wflow.read_standardized(ds, "wflow_gauges_grdc", (x = :, y = :, time = 1))
        only(findall(isequal(9116084), gauges[model.domain.river.network.indices]))
    end
    sites = [site]
    expected = [Wflow.run_event!(zeros(18, 1), event, sites, multiplier) for event in events]
    @assert all(values -> all(isfinite, values), expected)
    outputs = similar.(expected)
    states = [[copy(target) for (target, _) in event.arrays] for event in events]
    # Keep fingerprints outside the timer for comparisons across revisions.
    digest = SHA.SHA2_256_CTX()
    for values in expected
        SHA.update!(digest, reinterpret(UInt8, vec(values)))
    end
    for arrays in states, values in arrays
        SHA.update!(digest, reinterpret(UInt8, vec(values)))
    end
    println("discharge_and_state_sha256=", bytes2hex(SHA.digest!(digest)))
    Wflow.run_events!(outputs, events, sites, multiplier)
    @assert isequal(outputs, expected)
    for (event, reference) in zip(events, states)
        @assert all(isequal(target, saved) for ((target, _), saved) in zip(event.arrays, reference))
    end
    samples = zeros(repetitions, 2)
    println("rep,parallel,seconds")
    for rep in 1:repetitions
        for parallel in (isodd(rep) ? (false, true) : (true, false))
            GC.gc()
            elapsed = @elapsed Wflow.run_events!(outputs, events, sites, multiplier; parallel)
            @assert isequal(outputs, expected)
            samples[rep, 1 + parallel] = elapsed
            println(join((rep, parallel, elapsed), ','))
            flush(stdout)
        end
    end
    println("serial_s=", median(samples[:, 1]), " parallel_s=", median(samples[:, 2]))
end

if abspath(PROGRAM_FILE) == @__FILE__
    @assert Threads.nthreads() == 1 && Threads.nthreads(:interactive) >= 2
    mktempdir() do dir
        events = Wflow.SbmEvent[]
        try
            for day in (34, 55, 146)
                push!(events, window_model(joinpath(dir, string(day)), day))
            end
            multiplier = isempty(ARGS) ? ones(first(events).model.land.soil.n) :
                parse.(Float64, readlines(only(ARGS)))
            benchmark_replay(events, multiplier, 5)
        finally
            for event in events
                Wflow.close_files(event.model)
            end
        end
    end
end
