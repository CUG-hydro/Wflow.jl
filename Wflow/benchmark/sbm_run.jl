# Time fresh, complete simulations after a one-step warm-up.
using Dates: Day
using Logging: NullLogger, with_logger
using SHA: sha256
using Wflow

function simulate(mode, warmup)
    return mktempdir() do dir
        start = time_ns()
        config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
        config.dir_output = dir
        if mode == "analytical"
            config.model.soil_analytical_drainage__flag = true
        end
        if warmup
            config.time.endtime = config.time.starttime + Day(1)
        end
        model = Wflow.Model(config)
        initialized = time_ns()
        Wflow.run!(model)
        finished = time_ns()
        output = joinpath(dir, "output_moselle.csv")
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
    @assert mode in ("default", "analytical") && repeats >= 1
    @assert Threads.nthreads() == 1
    println(stderr, "Julia $VERSION CPU=$(Sys.CPU_NAME) Wflow=$(pathof(Wflow))")
    with_logger(NullLogger()) do
        simulate(mode, true)
        println("mode,rep,days,init_s,run_s,total_s,csv_sha256")
        for rep in 1:repeats
            println(join((mode, rep, simulate(mode, false)...), ','))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_benchmark(ARGS)
end
