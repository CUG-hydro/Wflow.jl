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

# Only a narrow, reservoir-free tail benefits from diagonals. Elsewhere
# there are already enough independent reaches in a single level.
function river_front_start(groups, network, reservoir)
    first = length(groups) + 1
    for level in length(groups):-1:1
        rows = groups[level]
        length(rows) > 8 && break
        if !isnothing(reservoir)
            for row in rows
                v = network.order[row]
                iszero(network.reservoir_indices[v]) || return first
            end
        end
        first = level
    end
    return first
end

# Buffer the downstream segment separately. Until all steps have succeeded,
# only scratch history has been changed, so a retry can replay by level.
function river_front!(model, domain, dt, steps, plan, first, kernel)
    (; q, h, qin, qlat, storage, q_cumulative, qin_cumulative) = model.variables
    (; flow_length, flow_width) = domain.parameters
    (; order, upstream_nodes, graph, reservoir_indices) = domain.network
    (; reservoir, external_inflow, abstraction) = model.boundary_conditions
    (; alpha) = model.parameters
    (; groups, history) = plan
    levels = length(groups) - first + 1
    levels < steps && return false
    n = sources = 0
    for level in first:length(groups), row in groups[level]
        n += 1
        sources = max(sources, length(upstream_nodes[row]))
    end
    n == 0 && return false
    # A reservoir feeding this segment contributes one final source.
    sources += !isnothing(reservoir)
    sources > 8 && return false
    # River plans have no overland history slots. Reuse that scratch space
    # for zero-based level offsets, level, destination and source columns.
    base = levels + 1
    topo = resize!(plan.slots, base + n * (2 + sources))
    data = resize!(plan.chain, max(length(plan.chain), 9 * n))
    i = 0
    @inbounds for level in first:length(groups)
        topo[level - first + 1] = i
        for row in groups[level]
            i += 1
            v = order[row]
            topo[base + i] = level - first
            topo[base + n + i] = v - 1
            column = 2
            for source in upstream_nodes[row]
                topo[base + column * n + i] = source - 1
                column += 1
            end
            if !isnothing(reservoir)
                for source in inneighbors(graph, v)
                    if !iszero(reservoir_indices[source])
                        topo[base + column * n + i] = source - 1
                        column += 1
                        break
                    end
                end
            end
            for pad in column:(1 + sources)
                topo[base + pad * n + i] = -1
            end
            dx = flow_length[v]
            data[i] = q[v]
            data[n + i] = qlat[v] + (external_inflow[v] / dx - abstraction[v] / dx)
            data[2n + i] = alpha[v]
            data[3n + i] = dx > 0.0 ? dt / dx : 0.0
            data[4n + i] = q[v] > 0.0 ? pow(q[v], 0.2) : 0.0
            data[6n + i] = data[8n + i] = 0.0
        end
    end
    topo[base] = n
    failed = ccall(
        kernel, Cint,
        (Ptr{Cdouble}, Ptr{Int64}, Ptr{Int64}, Ptr{Cdouble}, Cint, Cint, Cint, Cdouble),
        data, topo, pointer(topo, base + 1), history, levels, sources, steps, dt,
    )
    !iszero(failed) && return false
    @inbounds for row in 1:n
        v = topo[base + n + row] + 1
        area = data[5n + row]
        q[v] = data[row]
        qin[v] = data[7n + row]
        qin_cumulative[v] = data[6n + row]
        q_cumulative[v] = data[8n + row]
        h[v] = area / flow_width[v]
        storage[v] = flow_length[v] * area
    end
    return true
end

# Keep channel discharge in q and store the downstream release in history.
# Linked reservoirs and shared outlets are excluded by river_batch_plan.
function batch_river_chain!(
        model, domain, dt, steps, plan::WaveBatchPlan, kernel::Ptr{Cvoid},
        front::Ptr{Cvoid} = C_NULL,
    )
    (; q, h, qin, qlat, storage, q_cumulative, qin_cumulative) = model.variables
    (; flow_length, flow_width) = domain.parameters
    (; order, upstream_nodes, graph, reservoir_indices) = domain.network
    (; reservoir, external_inflow, abstraction) = model.boundary_conditions
    (; alpha) = model.parameters
    history = resize!(plan.history, steps * length(q))
    data = resize!(plan.chain, 32 * (8 + 2 * steps))
    output = 32 * (8 + steps)
    first = front == C_NULL || sizeof(Int) != 8 ? 0 :
        river_front_start(plan.groups, domain.network, reservoir)
    @inbounds for (level, rows) in pairs(plan.groups)
        if level == first && river_front!(model, domain, dt, steps, plan, first, front)
            return nothing
        end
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
