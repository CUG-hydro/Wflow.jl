# Run with the native libraries described in README.md, Julia -t1.
using Wflow
using Dates: DateTime, Day, Hour
using Logging: with_logger, NullLogger

function year_case(policy, steps, output)
    mktempdir() do dir
        start = time_ns()
        config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
        config.dir_output = dir
        config.model.kinematic_wave__halley_flag = true
        config.model.soil_analytical_drainage__flag = true
        config.model.kinematic_wave__adaptive_time_step_flag = policy != :fixed
        config.model.land_kinematic_wave__time_step = 7200.0
        config.model.river_kinematic_wave__time_step = 3600.0
        config.model.subsurface_kinematic_wave__time_step = 86400.0
        hourly = policy == :hourly
        if hourly
            # Timestamp smoke test only. Uniformly distribute one daily total
            # over 24 steps, with constant temperature and no claim of hourly skill.
            config.time.starttime = DateTime(2000, 1, 2)
            config.time.timestepsecs = 3600.0
            for key in Wflow.mover_params
                entry = config.input.forcing[key]
                config.input.forcing[key] = Wflow.InputEntry(;
                    netcdf_variable_name = Wflow.variable_name(entry), scale = [1 / 24],
                )
            end
        end
        interval = hourly ? Hour(1) : Day(1)
        config.time.endtime = config.time.starttime + steps * interval
        model = Wflow.Model(config)
        initialized = time_ns()
        Wflow.run!(model)
        finished = time_ns()
        land = model.routing.overland_flow.timestepping
        river = model.routing.river_flow.timestepping
        @assert land.adaptive == river.adaptive == (policy != :fixed)
        @assert !isnothing(land.wave_batch)
        @assert Wflow.try_vector_drainage!(deepcopy(model.land.soil), model.clock.dt)
        if policy == :fixed
            @assert !isempty(land.wave_batch.history) && !isempty(river.wave_batch.history)
        end
        path = joinpath(dir, "output_moselle.csv")
        rows = readlines(path)
        @assert length(rows) == steps + 1
        columns = findall(name -> startswith(name, "Q_"), split(first(rows), ','))
        @assert length(columns) == 96
        for i in 1:steps
            values = split(rows[i + 1], ',')
            @assert DateTime(values[1]) == config.time.starttime + i * interval
            @assert all(j -> isfinite(parse(Float64, values[j])), columns)
        end
        if !isempty(output)
            cp(path, joinpath(output, "$policy.csv"))
        end
        println(join((policy, steps, (initialized - start) / 1e9,
            (finished - initialized) / 1e9, (finished - start) / 1e9,
            sum(filesize, readdir(dir; join = true))), ','))
        flush(stdout)
    end
end

function year_benchmark(output)
    @assert Threads.nthreads() == 1
    mkpath(output)
    println("policy,steps,init_s,run_s,total_s,output_bytes")
    with_logger(NullLogger()) do
        for policy in (:fixed, :adaptive)
            year_case(policy, 2, "")
        end
        for policy in (:fixed, :adaptive)
            GC.gc()
            year_case(policy, 366, output)
        end
        year_case(:hourly, 24, output)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    year_benchmark(only(ARGS))
end
