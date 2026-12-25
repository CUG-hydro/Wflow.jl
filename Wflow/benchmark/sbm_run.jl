# Time fresh, complete simulations after a one-step warm-up.
using Dates: Day
using Logging: NullLogger, with_logger
using SHA: sha256
using Wflow

function simulate(mode, warmup, save_csv = nothing, snapshot_dir = nothing)
    return mktempdir() do dir
        start = time_ns()
        config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
        config.dir_output = dir
        routing = get(ENV, "WFLOW_BENCH_ROUTING", "adaptive")
        @assert routing in ("fixed", "adaptive")
        if routing == "fixed"
            config.model.kinematic_wave__adaptive_time_step_flag = false
            config.model.land_kinematic_wave__time_step = 7200.0
            config.model.river_kinematic_wave__time_step = 3600.0
        end
        if mode != "default"
            config.model.soil_analytical_drainage__flag = true
        end
        if mode in ("halley", "batch", "v9")
            config.model.kinematic_wave__halley_flag = true
        end
        if warmup
            config.time.endtime = config.time.starttime + Day(1)
        end
        model = Wflow.Model(config)
        initialized = time_ns()
        Wflow.run!(model)
        finished = time_ns()
        if !isnothing(snapshot_dir)
            cp(dir, snapshot_dir)
        end
        if mode in ("batch", "v9")
            flow = model.routing.overland_flow
            @assert !isnothing(flow.timestepping.wave_batch) "Wave library unavailable"
            @assert !any(>(0.0), flow.parameters.max_depression_depth)
            river = model.routing.river_flow
            if routing == "fixed"
                @assert !isempty(flow.timestepping.wave_batch.history) "Rebuild wave_batch.c"
                plan = river.timestepping.wave_batch
                @assert !isnothing(plan) && !isempty(plan.history) "River fusion not exercised"
            end
        end
        if mode in ("drain", "v9")
            # Probe on a copy outside the timed region. An unavailable library
            # must not be reported as a successful SIMD benchmark.
            @assert Wflow.try_vector_drainage!(deepcopy(model.land.soil), model.clock.dt)
        end
        output = joinpath(dir, "output_moselle.csv")
        if !isnothing(save_csv)
            cp(output, save_csv)
        end
        days = countlines(output) - 1
        @assert days == (warmup ? 1 : 31)
        return (
            days,
            (initialized - start) / 1.0e9,
            (finished - initialized) / 1.0e9,
            (finished - start) / 1.0e9,
            bytes2hex(open(sha256, output)),
        )
    end
end

function run_benchmark(args)
    mode = get(args, 1, "default")
    repeats = parse(Int, get(args, 2, "3"))
    save_csv = get(args, 3, nothing)
    @assert mode in ("default", "analytical", "halley", "batch", "drain", "v9")
    @assert repeats >= 1
    @assert Threads.nthreads() == 1
    println(stderr, "Julia $VERSION CPU=$(Sys.CPU_NAME) Wflow=$(pathof(Wflow))")
    wave = mode in ("batch", "v9") ? ENV["WFLOW_WAVE_LIB"] : nothing
    drain = mode in ("drain", "v9") ? ENV["WFLOW_DRAINAGE_LIB"] : nothing
    withenv("WFLOW_WAVE_LIB" => wave, "WFLOW_DRAINAGE_LIB" => drain) do
        with_logger(NullLogger()) do
            simulate(mode, true)
            println("mode,rep,days,init_s,run_s,total_s,csv_sha256")
            for rep in 1:repeats
                result = simulate(mode, false, rep == repeats ? save_csv : nothing)
                println(join((mode, rep, result...), ','))
                flush(stdout)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_benchmark(ARGS)
end
