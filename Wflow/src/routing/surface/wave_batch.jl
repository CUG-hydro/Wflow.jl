# Group independent cells within a single substep. The next substep still uses
# the completed discharge field to determine the adaptive timestep.
function wave_batches(network::NetworkLand)
    (; order, upstream_nodes) = network
    levels = zeros(Int, length(order))
    groups = Vector{Int}[]
    for (row, node) in enumerate(order)
        level = 1
        for source in upstream_nodes[row]
            levels[source] > 0 || error("Expected topologically ordered flow network")
            level = max(level, levels[source] + 1)
        end
        levels[node] = level
        if level > length(groups)
            push!(groups, Int[])
        end
        push!(groups[level], row)
    end
    return groups
end

function wave_batch_plan(network)
    path = get(ENV, "WFLOW_WAVE_LIB", "")
    isempty(path) && return nothing
    isabspath(path) || error("WFLOW_WAVE_LIB must be an absolute path")
    supported = Libdl.dlopen(path) do handle
        ccall(Libdl.dlsym(handle, :wave_batch_supported), Cint, ()) != 0
    end
    supported || return nothing
    return WaveBatchPlan(path, wave_batches(network), Matrix{Float64}(undef, 32, 8))
end

function batch_overland_step!(model, domain, dt, plan::WaveBatchPlan, kernel::Ptr{Cvoid})
    (; q, h, qin, qlat, storage, q_cumulative, qin_cumulative, to_river_cumulative) =
        model.variables
    (; flow_length, surface_flow_width, flow_fraction_to_river) = domain.parameters
    (; order, upstream_nodes) = domain.network
    (; alpha) = model.parameters
    data = plan.data
    for rows in plan.groups
        for start in 1:32:length(rows)
            count = min(32, length(rows) - start + 1)
            for lane in 1:count
                row = rows[start + lane - 1]
                v = order[row]
                continuing, diverted =
                    split_upstream_flow(q, flow_fraction_to_river, upstream_nodes[row])
                to_river_cumulative[v] += diverted * dt
                qin[v] = surface_flow_width[v] > 0.0 ? continuing : 0.0
                data[lane, 1] = qin[v]
                data[lane, 2] = q[v]
                data[lane, 3] = qlat[v]
                data[lane, 4] = alpha[v]
                data[lane, 5] = flow_length[v]
                data[lane, 6] = q[v] > 0.0 ? pow(q[v], 0.2) : 0.0
            end
            fallback = ccall(kernel, UInt32, (Ptr{Cdouble}, Cint, Cdouble), data, count, dt)
            for lane in 1:count
                v = order[rows[start + lane - 1]]
                discharge, area = if iszero(fallback & (UInt32(1) << (lane - 1)))
                    data[lane, 7], data[lane, 8]
                else
                    kinematic_wave_halley(qin[v], q[v], qlat[v], alpha[v], dt, flow_length[v])
                end
                q[v] = discharge
                width = surface_flow_width[v]
                if width > 0.0
                    h[v] = area / width
                end
                storage[v] = flow_length[v] * width * h[v]
                q_cumulative[v] += discharge * dt
                qin_cumulative[v] += qin[v] * dt
            end
        end
    end
    return nothing
end
