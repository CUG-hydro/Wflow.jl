# Use the same private instrumentation as the land benchmark. Collect the
# gather, native solver and scatter times once per batch, never per cell.
function measure_routing(events, site, multiplier, reference)
    for event in events
        timing = event.model.routing.overland_flow.timestepping
        @assert !timing.adaptive && !isnothing(timing.wave_batch) "Requires native fixed-step waves"
    end
    chain = timed_source("routing/surface/wave_batch.jl", "batch_overland_chain!", [
        (0, "            count = min("),
        (1, "            fallback = ccall("),
        (2, "            for lane in 1:count\n                v = order[rows"),
        (3, "        end\n    end\n    return nothing"),
    ])
    slope = timed_source("routing/surface/surface_kinwave.jl", "update_overland_flow_model!", [])
    slope = replace(slope, "return batch_overland_chain!(" => "return timed_batch_overland_chain!(bench_ns,")
    file = "routing/subsurface/lateral_subsurface_flow.jl"
    sweep = timed_source(file, "kinwave_subsurface_update!", [
        (0, "    ns = length(order_of_subdomains)"),
        (4, "    # These diagnostics"),
        (5, "    return nothing"),
    ])
    ssf = timed_source(file, "update_subsurface_flow_model!", [])
    ssf = replace(ssf, "        kinwave_subsurface_update!(" => "        timed_kinwave_subsurface_update!(bench_ns,")
    event_ssf = timed_source(file, "update_event_subsurface!", [
        (0, "    @inbounds for j in eachindex(order, rows)"),
        (4, "    return nothing"),
    ])
    event_ssf = replace(event_ssf, "return update_subsurface_flow_model!(" =>
        "return timed_update_subsurface_flow_model!(bench_ns,")
    Base.include_string(Wflow, join((chain, slope, sweep, ssf, event_ssf), "\n"))
    return Base.invokelatest(report_routing, events, site, multiplier, reference)
end

function report_routing(events, site, multiplier, reference)
    counts = zeros(UInt64, 5)
    slope = (args...) -> Wflow.timed_update_overland_flow_model!(counts, args...)
    ssf = (args...) -> Wflow.timed_update_event_subsurface!(counts, args...)
    run() = measure_events(
        events, site, multiplier, reference, Wflow.update_land_hydrology_model!, ssf, slope,
    )
    run()
    @assert counts[2] > 0 "No native wave chain calls recorded"
    println("rep,gather,native,scatter,slope_other,ssf_sweep,ssf_diagnostics,ssf_other,total_s")
    for rep in 1:5
        fill!(counts, 0)
        GC.gc()
        times = run()
        gather, native, scatter, sweep, diagnostics = counts .* 1.0e-9
        slope_other = times[6] - gather - native - scatter
        ssf_other = times[4] - sweep - diagnostics
        println(join((rep, gather, native, scatter, slope_other, sweep, diagnostics, ssf_other, sum(times)), ','))
    end
end
