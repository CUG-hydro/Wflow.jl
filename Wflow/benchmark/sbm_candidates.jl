# Time repeated full-domain evaluations, without a training framework or optimizer.
include("sbm_stages.jl")

function candidates(steps, count, reuse_canopy)
    mktempdir() do dir
        init = @elapsed model = moselle(dir)
        try
            prepare = @elapsed event = Wflow.SbmEvent(model, steps; reuse_canopy)
            sites = collect(eachindex(model.routing.river_flow.variables.q_average))
            flows = zeros(steps, length(sites))
            pattern = collect(range(-0.3, 0.3; length = model.land.soil.n))
            multipliers = ones(length(pattern))
            first_pass = @elapsed Wflow.run_event!(flows, event, sites, multipliers)
            expected = copy(flows)
            GC.gc()
            elapsed = @elapsed for i in 1:count
                amplitude = i / count
                @. multipliers = 1.0 + amplitude * pattern
                Wflow.run_event!(flows, event, sites, multipliers)
                @assert all(isfinite, flows)
            end
            @assert flows != expected
            Wflow.run_event!(flows, event, sites)
            @assert isequal(flows, expected)
            println("steps=$steps candidates=$count canopy=$reuse_canopy")
            println("init_s=$init prepare_s=$prepare first_s=$first_pass")
            println("total_s=$elapsed mean_s=$(elapsed / count)")
            flush(stdout)
        finally
            Wflow.close_files(model)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    with_logger(NullLogger()) do
        steps = parse(Int, get(ARGS, 1, "10"))
        count = parse(Int, get(ARGS, 2, "100"))
        reuse = parse(Bool, get(ARGS, 3, "true"))
        candidates(steps, 1, reuse)
        candidates(steps, count, reuse)
    end
end
