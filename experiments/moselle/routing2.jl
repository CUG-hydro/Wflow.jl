# Adapted from Wflow 1.0.4 surface_kinwave.jl, see Wflow-LICENSE.txt
function slope2!(model,domain,dt,hist)
    (;order_of_subdomains,order_subdomain,subdomain_indices,upstream_nodes)=domain.network
    (;alpha_term,mannings_n,beta,alpha_pow,alpha)=model.parameters
    (;h,q,q_av,storage,qin,qin_av,qlat,to_river)=model.variables
    (;surface_flow_width,flow_length,slope,flow_fraction_to_river)=domain.parameters
    ds=model.timestepping.dt_fixed
    @assert !model.timestepping.adaptive && ds>0 && dt==ds*size(hist,1) && size(hist,2)==length(q)
    @. alpha_term=W.pow(mannings_n/sqrt(slope),beta)
    @. alpha=alpha_term*W.pow(surface_flow_width,alpha_pow)
    qlat .= model.boundary_conditions.inwater ./ flow_length
    for group in order_of_subdomains, j in eachindex(group)
        m=group[j]
        for (n,v) in zip(subdomain_indices[m],order_subdomain[m])
            w=surface_flow_width[v]; dx=flow_length[v]; a=alpha[v]; lat=qlat[v]
            x=q[v]; xp=W.pow(x,beta)
            outsum=insum=divsum=0.0
            incoming=0.0
            up=upstream_nodes[n]
            for s=1:size(hist,1)
                incoming=diverted=0.0
                for u in up
                    f=flow_fraction_to_river[u]
                    z=hist[s,u]
                    diverted+=z*f
                    if w>0.0
                        incoming+=z*(1.0-f)
                    end
                end
                x,xp=wave2(incoming,x,lat,a,beta,ds,dx,xp)
                hist[s,v]=x
                divsum+=diverted*ds
                outsum+=x*ds
                insum+=incoming*ds
            end
            q[v]=x; qin[v]=incoming
            q_av[v]=outsum/dt; qin_av[v]=insum/dt; to_river[v]=divsum/dt
            if w>0.0
                h[v]=a*xp/w
            end
            storage[v]=dx*w*h[v]
        end
    end
    nothing
end
function riverstep2!(cache,
    model,
    domain,
    dt,
    dt_forcing,
)
    (;
        graph,
        order_of_subdomains,
        order_subdomain,
        subdomain_indices,
        upstream_nodes,
        reservoir_indices,
    ) = domain.network

    (; reservoir, external_inflow, actual_external_abstraction_av, abstraction) =
        model.boundary_conditions

    (; beta, alpha) = model.parameters
    (; flow_width, flow_length) = domain.parameters
    (; h, q, q_av, storage, qin, qin_av, qlat) = model.variables

    if !isnothing(reservoir)
        res_bc = reservoir.boundary_conditions
    end

    ns = length(order_of_subdomains)
    qin .= 0.0
    for k in 1:ns
        W.threaded_foreach(eachindex(order_of_subdomains[k]); basesize = 1) do i
            m = order_of_subdomains[k][i]
            for (n, v) in zip(subdomain_indices[m], order_subdomain[m])
                # qin by outflow from upstream reservoir location is added
                qin[v] += W.sum_at(q, upstream_nodes[n])
                # Inflow supply/abstraction is added to qlat (divide by flow length)
                # If external_inflow < 0, abstraction is limited
                if external_inflow[v] < 0.0
                    _abstraction = min(-external_inflow[v], (storage[v] / dt) * 0.80)
                    actual_external_abstraction_av[v] += _abstraction * dt
                    _inflow = -_abstraction / flow_length[v]
                else
                    _inflow = external_inflow[v] / flow_length[v]
                end
                # internal abstraction (water demand) is limited by river storage and
                # negative external inflow as part of water allocation computations.
                _inflow -= abstraction[v] / flow_length[v]

                q[v],cache[v] = wave2(
                    qin[v],
                    q[v],
                    qlat[v] + _inflow,
                    alpha[v],
                    beta,
                    dt,
                    flow_length[v],cache[v],
                )

                if !isnothing(reservoir) && reservoir_indices[v] != 0
                    # run reservoir model and copy reservoir outflow to inflow (qin) of
                    # downstream river cell
                    i = reservoir_indices[v]
                    # If external_inflow < 0, abstraction is limited
                    if res_bc.external_inflow[i] < 0.0
                        _abstraction = min(
                            -res_bc.external_inflow[i],
                            (reservoir.variables.storage[i] / dt) * 0.98,
                        )
                        res_bc.actual_external_abstraction_av[i] += _abstraction * dt
                        _inflow = -_abstraction
                    else
                        _inflow = res_bc.external_inflow[i]
                    end
                    net_inflow =
                        q[v] +
                        res_bc.inflow_overland[i] +
                        res_bc.inflow_subsurface[i] +
                        _inflow
                    W.update!(reservoir, i, net_inflow, dt, dt_forcing)

                    downstream_nodes = W.outneighbors(graph, v)
                    n_downstream = length(downstream_nodes)
                    if n_downstream == 1
                        j = only(downstream_nodes)
                        qin[j] = reservoir.variables.outflow[i]
                    elseif n_downstream == 0
                        error(
                            """A reservoir without a downstream river node is not supported.
                            Add a downstream river node or move the reservoir to an upstream node (model schematization).
                            """,
                        )
                    else
                        error("bifurcations not supported")
                    end
                end
                # update h and storage
                crossarea = alpha[v] * cache[v]
                h[v] = crossarea / flow_width[v]
                storage[v] = flow_length[v] * flow_width[v] * h[v]

                # average variables (here accumulated for model timestep Δt)
                q_av[v] += q[v] * dt
                qin_av[v] += qin[v] * dt
            end
        end
    end
end

"""
Update river flow model `KinWaveRiverFlow` for a single timestep `dt`. Timestepping within
`dt` is either with a fixed timestep `dt_fixed` or adaptive.
"""
function river2!(model, domain, clock,cache)
    (; reservoir, inwater) = model.boundary_conditions
    (; alpha_term, mannings_n, beta, alpha_pow, alpha, bankfull_depth) = model.parameters
    (; slope, flow_width, flow_length) = domain.river.parameters
    (; qlat, qin_av) = model.variables
    (; adaptive) = model.timestepping

    @. alpha_term = W.pow(mannings_n / sqrt(slope), beta)
    # use fixed alpha value based on 0.5 * bankfull_depth
    @. alpha = alpha_term * W.pow(flow_width + bankfull_depth, alpha_pow)
    @. qlat = inwater / flow_length

    @. cache = W.pow(model.variables.q,beta)
    W.set_flow_vars!(model)
    qin_av .= 0.0
    W.set_reservoir_vars!(reservoir)
    W.update_index_hq!(reservoir, clock)

    dt = W.tosecond(clock.dt)
    t = 0.0
    while t < dt
        dt_s =
            adaptive ? W.stable_timestep(model, flow_length, 0.05) :
            model.timestepping.dt_fixed
        dt_s = W.check_timestepsize(dt_s, t, dt)
        riverstep2!(cache,model, domain.river, dt_s, dt)
        t += dt_s
    end

    W.average_reservoir_vars!(reservoir, dt)
    W.average_flow_vars!(model, dt)
    qin_av ./= dt
    return nothing
end
