# Run from the repository root. See README.md for baseline comparisons.
using Wflow
using Statistics: median
using SHA: sha256

function fingerprint(soil)
    io = IOBuffer()
    for name in fieldnames(typeof(soil.variables))
        values = getfield(soil.variables, name)
        if values isa Vector
            write(io, reinterpret(UInt8, values))
        end
    end
    return bytes2hex(sha256(take!(io)))
end

# Reset outside the timer. The last evaluation supplies the next stage's input.
function measure!(run!, step, label, state, repetitions)
    times = Float64[]
    allocations = Int[]
    result = nothing
    for rep in 0:repetitions
        result = deepcopy(state)
        sample = @timed run!(result)
        if rep > 0
            push!(times, sample.time * 1000)
            push!(allocations, sample.bytes)
        end
    end
    println(join((step, label, median(times), minimum(times), median(allocations)), ','))
    return result
end

function profile_soil!(soil, land, config, dt, reps, step)
    (; snow, runoff, demand, atmospheric_forcing) = land
    full = measure!(step, "soil", soil, reps) do s
        Wflow.update_soil_water_flow!(
            s, atmospheric_forcing, (; snow, runoff, demand), config, dt,
        )
    end
    # Replay the same trajectory up to the input of each individual kernel.
    s = measure!(Wflow.update_diagnostic_vars!, step, "diagnostics", soil, reps)
    Wflow.soil_temperature!(s, snow, atmospheric_forcing.temperature)
    Wflow.infiltration_reduction_factor!(
        s;
        modelsnow = config.model.snow__flag,
        soil_infiltration_reduction = config.model.soil_infiltration_reduction__flag,
    )
    Wflow.infiltration!(s, dt)
    solver = config.model.soil_analytical_drainage__flag ?
        Wflow.analytical_layer_flow : Wflow.unsatzone_flow_layer
    s = measure!(step, "drainage", s, reps) do x
        Wflow.unsaturated_zone_flow!(x, dt, solver)
    end
    Wflow.soil_evaporation!(s, dt)
    s = measure!(x -> Wflow.transpiration!(x, dt), step, "transpiration", s, reps)
    Wflow.actual_infiltration!(s, dt)
    Wflow.unsaturated_store_depth!(s)
    v = s.variables
    @. v.unsaturated_store_capacity =
        s.parameters.soil_water_capacity - v.saturated_water_depth - v.unsaturated_store_depth
    s = measure!(x -> Wflow.capillary_flux!(x, dt), step, "capillary", s, reps)
    for field in (:unsaturated_layer_depth, :actual_capillary_flux, :transpiration, :transfer)
        @assert isequal(getfield(s.variables, field), getfield(full.variables, field)) field
    end
    return nothing
end

function profile_land!(model, reps, step)
    (; land, routing, domain, config, clock) = model
    @assert !Wflow.do_water_demand(config)
    @assert !config.model.land_surface_water_reinfiltration__flag
    println(stderr, "date=$(clock.time) dt=$(clock.dt) cells=$(land.soil.n)")
    updated = measure!(step, "land", land, reps) do state
        Wflow.update_land_hydrology_model!(state, routing, domain, config, clock.dt)
    end
    println(stderr, "step=$step soil_sha256=", fingerprint(updated.soil))
    println(stderr, "positive_transpiration=", count(>(0.0), updated.soil.variables.transpiration))
    # Use the new boundary conditions and soil fraction, but pre-step soil state.
    seed = Wflow.SbmSoilModel(;
        n = land.soil.n,
        parameters = updated.soil.parameters,
        variables = land.soil.variables,
        boundary_conditions = updated.soil.boundary_conditions,
    )
    profile_soil!(seed, updated, config, clock.dt, reps, step)
    return nothing
end

function main(args)
    steps = parse.(Int, split(get(args, 1, "2,5,7,8"), ','))
    reps = parse(Int, get(args, 2, "11"))
    mode = get(args, 3, "analytical")
    @assert minimum(steps) >= 1 && reps >= 1 && mode in ("analytical", "explicit")
    @assert Threads.nthreads() == 1
    println(stderr, "Julia $VERSION CPU=$(Sys.CPU_NAME) Wflow=$(pathof(Wflow)) $mode reps=$reps")
    config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
    config.model.soil_analytical_drainage__flag = mode == "analytical"
    config.dir_output = mktempdir()
    model = Wflow.Model(config)
    try
        println("step,stage,median_ms,min_ms,median_bytes")
        for step in 1:maximum(steps)
            # Observe the step after loading forcing. Advance the real model only once.
            function update!(current)
                if step in steps
                    profile_land!(current, reps, step)
                end
                return Wflow.update_model!(current)
            end
            Wflow.run_timestep!(model; update_func = update!, write_model_output = false)
        end
    finally
        Wflow.close_files(model)
    end
end

main(ARGS)
