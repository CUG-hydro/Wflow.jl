# Adapted from Wflow.jl v1.0.4, routing_process.jl and surface_kinwave.jl.
# Single-threaded fixed-step overland routing on a topologically ordered network.
function wave_cached(qin,old,lat,a,b,dt,dx,oldpow)
    qin+old+lat ≈ 0.0 && return 0.0
    d=dt/dx
    ab=a*b
    h=ab*W.pow((old+qin)/2.0,b-1.0)
    q=(d*qin+old*h+dt*lat)/(d+h)
    q=isnan(q) ? 1.e-30 : max(q,1.e-30)
    c=d*qin+a*oldpow+dt*lat
    for it=0:3000
        l=log(q)
        f=d*q+a*exp(b*l)-c
        df=d+ab*exp((b-1.0)*l)
        y=q-f/df
        y=isnan(y) ? 1.e-30 : max(y,1.e-30)
        # An identical next iterate stays fixed through the original iteration cap.
        (abs(f)<=1.e-12 || y===q) && return y
        q=y
    end
    q
end
function land_sweep!(model,domain,dt,hist)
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
                x=wave_cached(incoming,x,lat,a,beta,ds,dx,xp)
                xp=W.pow(x,beta)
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
function scratch_land(v)
    l=v.routing.overland_flow
    seen=falses(length(l.variables.q))
    net=v.domain.land.network
    for group in net.order_of_subdomains, m in group
        for (n,x) in zip(net.subdomain_indices[m],net.order_subdomain[m])
            @assert !seen[x] && all(u->seen[u],net.upstream_nodes[n])
            seen[x]=true
        end
    end
    @assert all(seen) && !l.timestepping.adaptive
    zeros(Int(W.tosecond(v.clock.dt)/l.timestepping.dt_fixed),length(seen))
end
