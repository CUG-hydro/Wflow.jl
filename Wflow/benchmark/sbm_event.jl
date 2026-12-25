# End-to-end serial candidates with the same inputs, initial state and outputs.
include("sbm_stages.jl")
using Statistics: median

function reference_event!(flows, dir, multiplier, spinup)
    model = moselle(dir)
    try
        for _ in 1:spinup
            Wflow.run_timestep!(model; write_model_output = false)
        end
        ssf = model.routing.subsurface_flow
        ssf.parameters.horizontal_to_vertical_hydraulic_conductivity_ratio .*= multiplier
        ssf.parameters.kh_profile.kh_0 .*= multiplier
        ssf.variables.q_max .*= multiplier
        for step in axes(flows, 1)
            Wflow.run_timestep!(model; write_model_output = false)
            flows[step, :] .= model.routing.river_flow.variables.q_average
        end
        return (
            copy(model.land.soil.variables.total_storage),
            copy(model.routing.river_flow.boundary_conditions.reservoir.variables.storage),
        )
    finally
        Wflow.close_files(model)
    end
end

function event_benchmark(steps, spinup, reuse_canopy)
    mktempdir() do dir
        model = moselle(dir)
        try
            for _ in 1:spinup
                Wflow.run_timestep!(model; write_model_output = false)
            end
            sites = collect(eachindex(model.routing.river_flow.variables.q_average))
            flows = zeros(steps, length(sites))
            expected = similar(flows)
            a = ones(model.land.soil.n)
            b = collect(range(0.7, 1.3; length = length(a)))
            ordinary = joinpath(dir, "ordinary")
            reference_event!(expected, ordinary, a, spinup)
            event = Wflow.SbmEvent(model, steps; reuse_canopy)
            Wflow.run_event!(flows, event, sites, a)
            @assert isequal(flows, expected)
            Wflow.reset_event!(event)
            setup = @elapsed event = Wflow.SbmEvent(model, steps; reuse_canopy)
            first_pass = @elapsed Wflow.run_event!(flows, event, sites, a)
            println("steps=$steps spinup=$spinup sites=$(length(sites)) canopy=$reuse_canopy")
            println("prepare_s=$setup first_pass_s=$first_pass")
            baseline, replay = Float64[], Float64[]
            for (i, multiplier) in enumerate((a, b, a, b))
                GC.gc()
                if isodd(i)
                    base = @timed reference_event!(expected, ordinary, multiplier, spinup)
                    result = @timed Wflow.run_event!(flows, event, sites, multiplier)
                else
                    result = @timed Wflow.run_event!(flows, event, sites, multiplier)
                    base = @timed reference_event!(expected, ordinary, multiplier, spinup)
                end
                @assert isequal(flows, expected)
                @assert isequal(model.land.soil.variables.total_storage, base.value[1])
                reservoir = model.routing.river_flow.boundary_conditions.reservoir
                @assert isequal(reservoir.variables.storage, base.value[2])
                push!(baseline, base.time)
                push!(replay, result.time)
                println("rep=$i fresh_s=$(base.time) replay_s=$(result.time) allocated=$(result.bytes)")
                flush(stdout)
            end
            println("medians $(median(baseline)) $(median(replay)) ratio=$(median(baseline)/median(replay))")
        finally
            Wflow.close_files(model)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    with_logger(NullLogger()) do
        event_benchmark(
            parse(Int, get(ARGS, 1, "10")), parse(Int, get(ARGS, 2, "0")),
            parse(Bool, get(ARGS, 3, "false")),
        )
    end
end
