# WFLOW_LAND_TIMINGS=1 julia -t1 --project=Wflow Wflow/benchmark/sbm_event_stages.jl
# Instrument private copies only. Fail on changed boundaries instead of reporting
# misleading labels. Per-tile timer overhead is included in the land total.
function timed_source(file, name, boundaries)
    source = read(joinpath(dirname(pathof(Wflow)), file), String)
    signature = "function $name("
    start = first(findfirst(signature, source))
    stop = last(findnext("\nend", source, start))
    body = replace(source[start:stop], signature => "function timed_$name(bench_ns,")
    for (index, marker) in boundaries
        @assert length(findall(marker, body)) == 1 marker
        timer = index == 0 ? "" : "bench_ns[$index] += time_ns() - tick\n"
        body = replace(body, marker => timer * "tick = time_ns()\n" * marker)
    end
    return body
end

# Fused replay steps report their own elapsed time. Individual process
# counters cover only the full diagnostic steps and fallback paths.
function instrument_land()
    soil = timed_source("soil/soil.jl", "update_soil_water_flow!", [
        (0, "    update_diagnostic_vars!("),
        (4, "    soil_temperature!("),
        (5, "    if config.model.soil_analytical_drainage__flag"),
        (6, "    if !diagnostics && !config.model.water_mass_balance__flag"),
        (13, "        return nothing"),
        (0, "        cells = first_cell"),
        (7, "        transpiration!("),
        (8, "        actual_infiltration!("),
        (9, "        capillary_flux!("),
        (10, "        leakage!("),
        (11, "        for i in cells\n            v.recharge"),
    ])
    land = timed_source("sbm.jl", "update_land_hydrology_model!", [
        (0, "    if cache isa EventCanopyCache"),
        (1, "    if !diagnostics && cache isa EventCanopyCache"),
        (12, "        update_soil_water_flow!("),
        (2, "    soil_fraction!("),
        (3, "    update_soil_water_flow!(\n        soil,"),
    ])
    land = replace(land, "update_soil_water_flow!(" => "timed_update_soil_water_flow!(bench_ns,")
    Base.include_string(Wflow, soil * "\n" * land)
    return Wflow.timed_update_land_hydrology_model!
end

function measure_land(events, site, multiplier, reference)
    step = instrument_land()
    return Base.invokelatest(report_land, step, events, site, multiplier, reference)
end

function report_land(step, events, site, multiplier, reference)
    ns = zeros(UInt64, 13)
    land_step = (args...) -> step(ns, args...)
    measure_events(events, site, multiplier, reference, land_step)
    println("rep,canopy_snow,open_water,soil_bc,diagnostics,infiltration,drainage,soil_evap,transpiration,actual_infiltration_storage,capillary,leakage,event_surface,event_soil_columns,other,land_s")
    for rep in 1:5
        fill!(ns, 0)
        GC.gc()
        times = measure_events(events, site, multiplier, reference, land_step)
        seconds = ns .* 1.0e-9
        println(join((rep, seconds..., times[3] - sum(seconds), times[3]), ','))
    end
end
