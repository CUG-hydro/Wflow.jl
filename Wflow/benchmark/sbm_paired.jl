include("sbm_run.jl")

function paired_runs(dir, repeats)
    @assert Threads.nthreads() == 1 && repeats > 0
    mkpath(dir)
    libraries = (ENV["WFLOW_WAVE_LIB"], ENV["WFLOW_DRAINAGE_LIB"])
    println(stderr, "Julia $VERSION CPU=$(Sys.CPU_NAME) Wflow=$(pathof(Wflow))")
    println("routing,mode,rep,days,init_s,run_s,total_s,csv_sha256")
    with_logger(NullLogger()) do
        for policy in ("fixed", "adaptive")
            modes = ("analytical", "v9")
            for rep in 0:repeats, mode in (isodd(rep) ? reverse(modes) : modes)
                wave, drain = mode == "v9" ? libraries : (nothing, nothing)
                withenv(
                    "WFLOW_BENCH_ROUTING" => policy,
                    "WFLOW_WAVE_LIB" => wave,
                    "WFLOW_DRAINAGE_LIB" => drain,
                ) do
                    if iszero(rep)
                        simulate(mode, true)
                        simulate(mode, false, joinpath(dir, "$policy-$mode.csv"))
                    else
                        result = simulate(mode, false)
                        println(join((policy, mode, rep, result...), ','))
                        flush(stdout)
                    end
                end
            end
        end
    end
end

paired_runs(ARGS[1], parse(Int, get(ARGS, 2, "3")))
