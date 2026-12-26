# Run with the native libraries described in README.md, Julia -t1.
using Wflow
using Dates: Day
using Logging: with_logger, NullLogger

function io_model(dir, mode, days)
    config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
    config.dir_output = dir
    config.model.kinematic_wave__halley_flag = true
    config.model.soil_analytical_drainage__flag = true
    config.model.kinematic_wave__adaptive_time_step_flag = false
    config.model.land_kinematic_wave__time_step = 7200.0
    config.model.river_kinematic_wave__time_step = 3600.0
    config.model.subsurface_kinematic_wave__time_step = 86400.0
    config.model.cold_start__flag = false
    config.time.endtime = config.time.starttime + Day(days)
    if mode == :compressed
        config.output.netcdf_grid.compressionlevel = 1
    elseif mode == :csv_state
        config.output = Wflow.OutputSection(; csv = config.output.csv)
    elseif mode == :memory
        config.output = Wflow.OutputSection()
        config.state.path_output = nothing
    else
        @assert mode == :full
    end
    model = Wflow.Model(config)
    Wflow.load_fixed_forcing!(model)
    return model
end

# Keep the same discharge trace for validation in every output mode.
function io_steps!(model, flows)
    (; writer, mass_balance) = model
    input = compute = csv = grid = scalar = 0.0
    q = model.routing.river_flow.variables.q_average
    for step in axes(flows, 2)
        input += @elapsed begin
            Wflow.advance!(model.clock)
            Wflow.load_dynamic_input!(model)
        end
        compute += @elapsed begin
            Wflow.storage_prev!(model, mass_balance)
            Wflow.update_model!(model)
            Wflow.compute_mass_balance!(model, mass_balance)
            copyto!(view(flows, :, step), q)
        end
        csv += @elapsed Wflow.write_csv_row(model, writer.csv_writer)
        grid += @elapsed Wflow.write_netcdf_timestep(model, writer.grid_writer)
        scalar += @elapsed Wflow.write_netcdf_timestep(model, writer.scalar_writer)
    end
    state = @elapsed Wflow.write_netcdf_timestep(model, writer.endstate_writer)
    return (; input, compute, csv, grid, scalar, state)
end

function io_case(dir, mode, days)
    start = time_ns()
    setup = @elapsed model = io_model(dir, mode, days)
    trace = Matrix{Float64}(undef, length(model.routing.river_flow.variables.q_average), days)
    local measured, finish
    try
        measured = @timed io_steps!(model, trace)
    finally
        finish = @elapsed Wflow.close_files(model; delete_output = false)
    end
    total = (time_ns() - start) / 1e9
    bytes = sum(filesize, readdir(dir; join = true); init = 0)
    @assert all(isfinite, trace)
    println(join((mode, days, setup, measured.value..., finish, total, bytes, measured.bytes), ','))
    flush(stdout)
    return trace
end

# Replay also reuses canopy and snow and omits intermediate diagnostics.
# Report these timings separately so that they do not inflate the I/O speedup.
function io_replay(dir, reference, repetitions)
    reaches, days = size(reference)
    setup = @elapsed model = io_model(dir, :memory, days)
    try
        path = Wflow.input_path(model.config, "staticmaps-moselle.nc")
        station = Wflow.NCDataset(path) do ds
            ids = Wflow.read_standardized(ds, "wflow_gauges_grdc", (x = :, y = :, time = 1))
            only(findall(isequal(9116084), ids[model.domain.river.network.indices]))
        end
        flows = Matrix{Float64}(undef, days, reaches)
        single = Matrix{Float64}(undef, days, 1)
        preload = @elapsed event = Wflow.SbmEvent(model, days; reuse_canopy = true)
        prime = @elapsed Wflow.run_event!(flows, event, 1:reaches)
        @assert isequal(flows, transpose(reference))
        project = @elapsed gauge = Wflow.prepare_gauge_event!(event, [station])
        println("replay_setup,days,init_s,preload_s,first_full_s,projection_s,inputs_bytes,canopy_bytes")
        println(join((:replay_setup, days, setup, preload, prime, project,
            Base.summarysize(event.inputs), Base.summarysize(event.cache)), ','))
        println("mode,days,seconds")
        for rep in 1:repetitions
            GC.gc()
            elapsed = @elapsed Wflow.run_event!(flows, event, 1:reaches)
            @assert isequal(flows, transpose(reference))
            println(join((:full_replay, days, elapsed), ','))
            GC.gc()
            elapsed = @elapsed Wflow.run_gauge_event!(single, gauge)
            @assert isequal(vec(single), reference[station, :])
            println(join((:gauge_replay, days, elapsed), ','))
            flush(stdout)
        end
    finally
        Wflow.close_files(model; delete_output = false)
    end
end

# Isolate loading and decoding. Rewind the clock to exercise the same dates.
function io_read_inputs!(model, days)
    Wflow.reset_clock!(model.clock, model.config)
    for _ in 1:days
        Wflow.advance!(model.clock)
        Wflow.load_dynamic_input!(model)
    end
    return nothing
end

function io_input_benchmark(parent, days, repetitions)
    mktempdir(parent) do dir
        model = io_model(dir, :memory, days)
        try
            io_read_inputs!(model, 2)
            println("mode,days,seconds,allocated_bytes")
            for _ in 1:repetitions
                GC.gc()
                trial = @timed io_read_inputs!(model, days)
                println(join((:input_only, days, trial.time, trial.bytes), ','))
            end
        finally
            Wflow.close_files(model; delete_output = false)
        end
    end
end

function io_benchmark(parent, days, repetitions; replay = true, compression = false)
    @assert Threads.nthreads() == 1 && Threads.nthreads(:interactive) == 0
    @assert days > 0 && repetitions > 0
    mkpath(parent)
    modes = compression ? (:full, :compressed, :csv_state, :memory) : (:full, :csv_state, :memory)
    with_logger(NullLogger()) do
        println("mode,days,setup_s,input_s,compute_s,csv_s,grid_s,scalar_s,state_s,close_s,total_s,output_bytes,step_alloc_bytes")
        # Use the requested filesystem for every run, including warm-up.
        for mode in modes
            trial = mktempdir(dir -> io_case(dir, mode, 2), parent)
            if mode == :memory && replay
                mktempdir(dir -> io_replay(dir, trial, 1), parent)
            end
        end
        reference = nothing
        for rep in 1:repetitions
            for mode in (isodd(rep) ? modes : reverse(modes))
                GC.gc()
                trace = mktempdir(dir -> io_case(dir, mode, days), parent)
                if isnothing(reference)
                    reference = trace
                else
                    @assert isequal(reference, trace)
                end
            end
        end
        if replay
            GC.gc()
            mktempdir(dir -> io_replay(dir, reference, repetitions), parent)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    io_benchmark(
        abspath(get(ARGS, 1, ".")), parse(Int, get(ARGS, 2, "182")),
        parse(Int, get(ARGS, 3, "3"));
        replay = parse(Bool, get(ARGS, 4, "true")),
        compression = parse(Bool, get(ARGS, 5, "false")),
    )
end
