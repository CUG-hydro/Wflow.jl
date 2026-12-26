# Fill nearby cells into batches. Admit a row only after the last batch
# containing an upstream dependency. Independent rows can fill earlier gaps.
function wave_batches(network::NetworkLand)
    rows = land_routing_rows(network)
    (; order, upstream_nodes) = network
    levels = zeros(Int, length(order))
    groups = Vector{Int}[]
    first_open = 1
    for row in rows
        batch = first_open
        for source in upstream_nodes[row]
            batch = max(batch, levels[source] + 1)
        end
        while batch <= length(groups) && length(groups[batch]) == 32
            batch += 1
        end
        batch > length(groups) && push!(groups, Int[])
        push!(groups[batch], row)
        levels[order[row]] = batch
        while first_open <= length(groups) && length(groups[first_open]) == 32
            first_open += 1
        end
    end
    return groups
end

# A batch gathers every upstream value before writing any outputs. Recycle
# slots at that boundary, keeping only flows with outstanding downstream uses.
function chain_slots(network::NetworkLand, groups)
    (; order, upstream_nodes) = network
    remaining = zeros(Int, length(order))
    for sources in upstream_nodes, source in sources
        remaining[source] += 1
    end
    slots = zeros(Int, length(order))
    free = Int[]
    capacity = 0
    for rows in groups, start in 1:32:length(rows)
        batch = @view rows[start:min(start + 31, end)]
        for row in batch, source in upstream_nodes[row]
            remaining[source] -= 1
            iszero(remaining[source]) && push!(free, slots[source])
        end
        for row in batch
            node = order[row]
            iszero(remaining[node]) && continue
            if isempty(free)
                capacity += 1
                slots[node] = capacity
            else
                slots[node] = pop!(free)
            end
        end
    end
    return slots, capacity
end

function wave_batch_plan(network)
    path = get(ENV, "WFLOW_WAVE_LIB", "")
    isempty(path) && return nothing
    isabspath(path) || error("WFLOW_WAVE_LIB must be an absolute path")
    supported = Libdl.dlopen(path) do handle
        ccall(Libdl.dlsym(handle, :wave_batch_supported), Cint, ()) != 0
    end
    supported || return nothing
    groups = wave_batches(network)
    slots, capacity = network isa NetworkLand ? chain_slots(network, groups) : (Int[], 0)
    return WaveBatchPlan(
        path, groups, Matrix{Float64}(undef, 32, 8), Float64[], Float64[], slots, capacity,
    )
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

# Finish all fixed substeps for a batch before visiting downstream cells.
# Each source's history is contiguous. No dependence on other cells in the
# same group, and no global timestep selection between these solves.
function batch_overland_chain!(model, domain, dt, steps, plan::WaveBatchPlan, kernel::Ptr{Cvoid})
    (; q, h, qin, qlat, storage, q_cumulative, qin_cumulative, to_river_cumulative) =
        model.variables
    (; flow_length, surface_flow_width, flow_fraction_to_river) = domain.parameters
    (; order, upstream_nodes) = domain.network
    (; alpha) = model.parameters
    slots = plan.slots
    history = resize!(plan.history, steps * plan.capacity)
    data = resize!(plan.chain, 32 * (8 + 2 * steps))
    # The first eight columns have the same layout as wave_batch. Then each
    # substep has one inflow column and one output column, with 32 lanes each.
    output = 32 * (8 + steps)
    @inbounds for rows in plan.groups
        for start in 1:32:length(rows)
            count = min(32, length(rows) - start + 1)
            for lane in 1:count
                row = rows[start + lane - 1]
                v = order[row]
                width = surface_flow_width[v]
                data[lane + 32] = q[v]
                data[lane + 64] = qlat[v]
                data[lane + 96] = alpha[v]
                data[lane + 128] = flow_length[v]
                data[lane + 160] = q[v] > 0.0 ? pow(q[v], 0.2) : 0.0
                incoming, transferred = chain_inflow!(
                    data, lane, history, slots, upstream_nodes[row], flow_fraction_to_river, width,
                    dt, steps == 12 ? Val(12) : steps,
                )
                qin[v] = data[output - 32 + lane]
                qin_cumulative[v] = incoming
                to_river_cumulative[v] = transferred
            end
            fallback = ccall(
                kernel, UInt32, (Ptr{Cdouble}, Cint, Cdouble, Cint), data, count, dt, steps,
            )
            for lane in 1:count
                v = order[rows[start + lane - 1]]
                width = surface_flow_width[v]
                area = chain_area!(data, fallback, lane, steps, dt, q[v])
                slot = slots[v]
                total = 0.0
                for k in 0:(steps - 1)
                    discharge = data[output + 32 * k + lane]
                    if slot != 0
                        history[steps * (slot - 1) + k + 1] = discharge
                    end
                    total += discharge * dt
                end
                q[v] = data[output + 32 * (steps - 1) + lane]
                q_cumulative[v] = total
                if width > 0.0
                    h[v] = area / width
                end
                storage[v] = flow_length[v] * width * h[v]
            end
        end
    end
    return nothing
end

# A failed lane must restart from the original discharge for the entire chain.
@inline function chain_area!(data, fallback, lane, steps, dt, previous)
    iszero(fallback & (UInt32(1) << (lane - 1))) && return data[lane + 224]
    area = 0.0
    for k in 0:(steps - 1)
        index = 32 * (8 + k) + lane
        previous, area = kinematic_wave_halley(
            data[index], previous, data[lane + 64], data[lane + 96], dt, data[lane + 128],
        )
        data[index + 32 * steps] = previous
    end
    return area
end

function fixed_chain(handle, timestepping, dt)
    (; adaptive, dt_fixed) = timestepping
    if !adaptive && isinteger(dt_fixed) && dt_fixed > 0 && 2 <= dt / dt_fixed <= 64 &&
            iszero(rem(dt, dt_fixed))
        return Libdl.dlsym(handle, :wave_chain; throw_error = false)
    end
    return nothing
end

# A fixed-length vector keeps all substeps of a tributary contiguous. Each
# component is still accumulated in upstream order. Limit specialization
# to the common 12-step slope schedule to bound compilation cost.
@inline function chain_inflow!(data, lane, history, slots, sources, fraction, width, dt, ::Val{N}) where {N}
    continuing = diverted = zero(SVector{N, Float64})
    for source in sources
        share = fraction[source]
        offset = N * (slots[source] - 1)
        flow = SVector{N, Float64}(ntuple(k -> history[offset + k], Val(N)))
        continuing += flow * (1.0 - share)
        diverted += flow * share
    end
    incoming = transferred = 0.0
    for k in 1:N
        value = width > 0.0 ? continuing[k] : 0.0
        data[32 * (7 + k) + lane] = value
        incoming += value * dt
        transferred += diverted[k] * dt
    end
    return incoming, transferred
end

function chain_inflow!(data, lane, history, slots, sources, fraction, width, dt, steps::Int)
    incoming = transferred = 0.0
    for k in 0:(steps - 1)
        continuing = diverted = 0.0
        for source in sources
            flow = history[steps * (slots[source] - 1) + k + 1]
            share = fraction[source]
            continuing += flow * (1.0 - share)
            diverted += flow * share
        end
        value = width > 0.0 ? continuing : 0.0
        data[32 * (8 + k) + lane] = value
        incoming += value * dt
        transferred += diverted * dt
    end
    return incoming, transferred
end
