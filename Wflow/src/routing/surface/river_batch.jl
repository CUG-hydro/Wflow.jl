# Reservoir outflows are written directly to the downstream qin. Their edges
# are absent from upstream_nodes, so build levels from the full river graph.
function wave_batches(network::NetworkRiver)
    (; order, graph) = network
    levels = zeros(Int, length(order))
    groups = Vector{Int}[]
    for (row, v) in enumerate(order)
        level = 1
        for source in inneighbors(graph, v)
            levels[source] > 0 || error("Expected topologically ordered river network")
            level = max(level, levels[source] + 1)
        end
        levels[v] = level
        if level > length(groups)
            push!(groups, Int[])
        end
        push!(groups[level], row)
    end
    return groups
end

function river_batch_plan(network, reservoir)
    isempty(get(ENV, "WFLOW_WAVE_LIB", "")) && return nothing
    if !isnothing(reservoir)
        # Linked reservoirs can modify a second reservoir in place. Multiple
        # outlets writing the same qin are also sensitive to execution order.
        any(!iszero, reservoir.parameters.lower_reservoir_ind) && return nothing
        (; graph, order, reservoir_indices) = network
        for v in order
            count(u -> !iszero(reservoir_indices[u]), inneighbors(graph, v)) > 1 &&
                return nothing
        end
    end
    return wave_batch_plan(network)
end

function batch_river_step!(model, domain, dt, plan::WaveBatchPlan, kernel::Ptr{Cvoid})
    (; q, h, qin, qlat, storage, q_cumulative, qin_cumulative) = model.variables
    (; flow_length, flow_width) = domain.parameters
    (; order, upstream_nodes) = domain.network
    (; reservoir, external_inflow, abstraction) = model.boundary_conditions
    (; alpha) = model.parameters
    data = plan.data
    fill!(qin, 0.0)
    for rows in plan.groups
        for start in 1:32:length(rows)
            count = min(32, length(rows) - start + 1)
            for lane in 1:count
                row = rows[start + lane - 1]
                v = order[row]
                qin[v] += sum_at(q, upstream_nodes[row])
                dx = flow_length[v]
                inflow = external_inflow[v] / dx - abstraction[v] / dx
                data[lane, 1] = qin[v]
                data[lane, 2] = q[v]
                data[lane, 3] = qlat[v] + inflow
                data[lane, 4] = alpha[v]
                data[lane, 5] = dx
                data[lane, 6] = q[v] > 0.0 ? pow(q[v], 0.2) : 0.0
            end
            fallback = ccall(kernel, UInt32, (Ptr{Cdouble}, Cint, Cdouble), data, count, dt)
            for lane in 1:count
                v = order[rows[start + lane - 1]]
                discharge, area = if iszero(fallback & (UInt32(1) << (lane - 1)))
                    data[lane, 7], data[lane, 8]
                else
                    kinematic_wave_halley(
                        qin[v], q[v], data[lane, 3], alpha[v], dt, flow_length[v],
                    )
                end
                q[v] = discharge
                if !isnothing(reservoir)
                    update_reservoir_model!(reservoir, model.variables, domain.network, v, dt)
                end
                h[v] = area / flow_width[v]
                storage[v] = flow_length[v] * area
                q_cumulative[v] += discharge * dt
                qin_cumulative[v] += qin[v] * dt
            end
        end
    end
    return nothing
end

# Keep channel discharge in q and store the downstream release in history.
# Linked reservoirs and shared outlets are excluded by river_batch_plan.
function batch_river_chain!(model, domain, dt, steps, plan::WaveBatchPlan, kernel::Ptr{Cvoid})
    (; q, h, qin, qlat, storage, q_cumulative, qin_cumulative) = model.variables
    (; flow_length, flow_width) = domain.parameters
    (; order, upstream_nodes, graph, reservoir_indices) = domain.network
    (; reservoir, external_inflow, abstraction) = model.boundary_conditions
    (; alpha) = model.parameters
    history = resize!(plan.history, steps * length(q))
    data = resize!(plan.chain, 32 * (8 + 2 * steps))
    output = 32 * (8 + steps)
    for rows in plan.groups
        for start in 1:32:length(rows)
            count = min(32, length(rows) - start + 1)
            for lane in 1:count
                row = rows[start + lane - 1]
                v = order[row]
                dx = flow_length[v]
                data[lane + 32] = q[v]
                data[lane + 64] = qlat[v] + (external_inflow[v] / dx - abstraction[v] / dx)
                data[lane + 96] = alpha[v]
                data[lane + 128] = dx
                data[lane + 160] = q[v] > 0.0 ? pow(q[v], 0.2) : 0.0
                parent = 0
                if !isnothing(reservoir)
                    for source in inneighbors(graph, v)
                        if !iszero(reservoir_indices[source])
                            parent = source
                        end
                    end
                end
                incoming = 0.0
                for k in 1:steps
                    flow = 0.0
                    for source in upstream_nodes[row]
                        flow += history[steps * (source - 1) + k]
                    end
                    if !iszero(parent)
                        flow += history[steps * (parent - 1) + k]
                    end
                    data[32 * (7 + k) + lane] = flow
                    incoming += flow * dt
                end
                qin[v] = data[output - 32 + lane]
                qin_cumulative[v] = incoming
            end
            fallback = ccall(
                kernel, UInt32, (Ptr{Cdouble}, Cint, Cdouble, Cint), data, count, dt, steps,
            )
            for lane in 1:count
                v = order[rows[start + lane - 1]]
                area = chain_area!(data, fallback, lane, steps, dt, q[v])
                id = isnothing(reservoir) ? 0 : reservoir_indices[v]
                total = 0.0
                for k in 1:steps
                    discharge = data[output + 32 * (k - 1) + lane]
                    total += discharge * dt
                    if !iszero(id)
                        q[v] = discharge
                        update_reservoir_model!(reservoir, model.variables, domain.network, v, dt)
                        discharge = reservoir.variables.outflow[id]
                    end
                    history[steps * (v - 1) + k] = discharge
                end
                q[v] = data[output + 32 * (steps - 1) + lane]
                q_cumulative[v] = total
                h[v] = area / flow_width[v]
                storage[v] = flow_length[v] * area
            end
        end
    end
    return nothing
end
