# Use the same script with both checkouts, changing --project and WFLOW_WAVE_LIB.
include("sbm_run.jl")

function snapshot(dir, repeats)
    @assert Threads.nthreads() == 1 && repeats > 0
    @assert !ispath(dir) "Choose a new directory for the output snapshot"
    println(stderr, "Julia $VERSION CPU=$(Sys.CPU_NAME) Wflow=$(pathof(Wflow))")
    withenv("WFLOW_BENCH_ROUTING" => "fixed") do
        with_logger(NullLogger()) do
            simulate("v9", true)
            simulate("v9", false, nothing, dir)
            println("rep,days,init_s,run_s,total_s,csv_sha256,allocated_bytes")
            for rep in 1:repeats
                GC.gc()
                result = @timed simulate("v9", false)
                println(join((rep, result.value..., result.bytes), ','))
                flush(stdout)
            end
        end
    end
end

snapshot(ARGS[1], parse(Int, get(ARGS, 2, "4")))
