# Single-thread replay with and without upstream selection.
include("sbm_parallel.jl")

function run_gauges!(outputs, gauges, multiplier)
    for (flows, gauge) in zip(outputs, gauges)
        Wflow.run_gauge_event!(flows, gauge, multiplier)
    end
    return outputs
end

function check_gauge_state(full, gauge)
    model = full.model
    part = gauge.event.model
    cells = gauge.land_indices
    nodes = model.domain.river.network.reverse_indices[part.domain.river.network.indices]
    for (whole, reduced, indices) in (
            (model.land.soil.variables, part.land.soil.variables, cells),
            (model.routing.overland_flow.variables, part.routing.overland_flow.variables, cells),
            (model.routing.subsurface_flow.variables, part.routing.subsurface_flow.variables, cells),
            (model.routing.river_flow.variables, part.routing.river_flow.variables, nodes),
        )
        for field in fieldnames(typeof(whole))
            values = getfield(whole, field)
            values isa Vector || continue
            @assert isequal(values[indices], getfield(reduced, field)) field
        end
    end
    reservoir = model.routing.river_flow.boundary_conditions.reservoir
    if !isnothing(reservoir)
        other = part.routing.river_flow.boundary_conditions.reservoir
        @assert isequal(reservoir.variables.storage, other.variables.storage)
    end
end

function gauge_sweep(events, gauges, sites, multiplier, count)
    outputs = [zeros(length(e.inputs), length(sites)) for e in events]
    expected = similar.(outputs)
    candidate = similar(multiplier)
    function sweep!(n)
        for i in 1:n
            amplitude = 0.8 + 0.4 * i / n
            @. candidate = amplitude * multiplier
            run_gauges!(outputs, gauges, candidate)
            @assert all(values -> all(isfinite, values), outputs)
        end
    end
    sweep!(1)
    GC.gc()
    result = @timed sweep!(count)
    Wflow.run_events!(expected, events, sites, candidate; parallel = false)
    @assert isequal(expected, outputs)
    foreach(check_gauge_state, events, gauges)
    println("candidates=", count, ",total_s=", result.time,
        ",seconds_per_map=", result.time / count, ",jit_s=", result.compile_time)
end

function gauge_benchmark(events, multiplier, nreps = 6; candidates = 0)
    @assert Threads.nthreads() == 1 && Threads.nthreads(:interactive) == 0
    model = first(events).model
    path = Wflow.input_path(model.config, "staticmaps-moselle.nc")
    sites = Wflow.NCDataset(path) do ds
        ids = Wflow.read_standardized(ds, "wflow_gauges_grdc", (x = :, y = :, time = 1))
        [only(findall(isequal(9116084), ids[model.domain.river.network.indices]))]
    end
    reference = [zeros(length(e.inputs), length(sites)) for e in events]
    output = similar.(reference)
    # Report preparation separately. Run a second projection after warming
    # the constructor, using the same primed full-grid canopy snapshots.
    Wflow.run_events!(reference, events, sites, multiplier; parallel = false)
    prepare() = [Wflow.prepare_gauge_event!(e, sites) for e in events]
    prepare()
    GC.gc()
    setup = @timed prepare()
    gauges = setup.value
    reduced = first(gauges).event.model
    println("gauge_preparation_s=", setup.time, ",jit_s=", setup.compile_time)
    println("land=", reduced.land.soil.n, "/", model.land.soil.n,
        ",river=", length(reduced.domain.river.network.order), "/", length(model.domain.river.network.order))
    for candidate in (0.85, 1.2, 2.3 ./ (1.0 .+ multiplier), multiplier)
        Wflow.run_events!(reference, events, sites, candidate; parallel = false)
        run_gauges!(output, gauges, candidate)
        @assert all(values -> all(isfinite, values), output)
        @assert isequal(reference, output)
        foreach(check_gauge_state, events, gauges)
    end
    digest = SHA.SHA2_256_CTX()
    for values in reference
        SHA.update!(digest, reinterpret(UInt8, vec(values)))
    end
    for event in events, (target, _) in event.arrays
        SHA.update!(digest, reinterpret(UInt8, vec(target)))
    end
    println("discharge_and_state_sha256=", bytes2hex(SHA.digest!(digest)))
    println("rep,mode,seconds,jit_s")
    samples = zeros(nreps, 2)
    for rep in 1:nreps
        for compact in (isodd(rep) ? (true, false) : (false, true))
            GC.gc()
            if compact
                result = @timed run_gauges!(output, gauges, multiplier)
            else
                result = @timed Wflow.run_events!(output, events, sites, multiplier; parallel = false)
            end
            @assert isequal(reference, output)
            samples[rep, 1 + compact] = result.time
            println(join((rep, compact ? "gauge" : "full", result.time, result.compile_time), ','))
            flush(stdout)
        end
    end
    println("median_full_s=", median(samples[:, 1]), ",median_gauge_s=", median(samples[:, 2]))
    candidates > 0 && gauge_sweep(events, gauges, sites, multiplier, candidates)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    mktempdir() do dir
        events = Wflow.SbmEvent[]
        try
            for day in (34, 55, 146)
                push!(events, window_model(joinpath(dir, string(day)), day))
            end
            multiplier = isempty(ARGS) ? ones(first(events).model.land.soil.n) :
                parse.(Float64, readlines(first(ARGS)))
            candidates = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 0
            gauge_benchmark(events, multiplier; candidates)
        finally
            foreach(event -> Wflow.close_files(event.model), events)
        end
    end
end
