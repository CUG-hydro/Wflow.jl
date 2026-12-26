# Compare daily state fingerprints before and after routing changes.
using Wflow
using SHA: sha256
using Logging: with_logger, NullLogger

function routing_digest(variables)
    buffer = IOBuffer()
    for field in fieldnames(typeof(variables))
        values = getfield(variables, field)
        if values isa Vector && isbitstype(eltype(values))
            write(buffer, reinterpret(UInt8, values))
        end
    end
    return bytes2hex(sha256(take!(buffer)))
end

function check_routing(io, mode)
    @assert mode in ("default", "analytical")
    @assert Threads.nthreads() == 1
    mktempdir() do dir
        config = Wflow.Config(joinpath(@__DIR__, "..", "test", "sbm_config.toml"))
        config.dir_output = dir
        if mode == "analytical"
            config.model.soil_analytical_drainage__flag = true
        end
        model = Wflow.Model(config)
        try
            for (name, domain) in pairs((; land = model.domain.land, river = model.domain.river))
                rows = domain.network.upstream_nodes
                println(stderr, name, " upstream_bytes=", Base.summarysize(rows))
            end
            (; overland_flow, river_flow, subsurface_flow) = model.routing
            reservoir = river_flow.boundary_conditions.reservoir
            components = (overland_flow, river_flow, subsurface_flow, reservoir, model.land.soil)
            println(io, "day,overland,river,subsurface,reservoir,soil")
            for day in 1:31
                Wflow.run_timestep!(model; write_model_output = false)
                hashes = map(component -> routing_digest(component.variables), components)
                println(io, join((day, hashes...), ','))
            end
        finally
            Wflow.close_files(model)
        end
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    with_logger(NullLogger()) do
        check_routing(stdout, get(ARGS, 1, "analytical"))
    end
end
