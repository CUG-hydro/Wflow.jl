const slib=joinpath(@__DIR__,"slope.so")
struct Plan3
    groups::Vector{Vector{Int}}
    src::Vector{Vector{Int}}
    z::Matrix{Float64}
    out::Matrix{Float64}
end
function Plan3(m)
    net=m.domain.land.network
    n=length(net.indices)
    level=zeros(Int,n)
    src=Vector{Vector{Int}}(undef,n)
    for g in net.order_of_subdomains,j in g
        for (u,v) in zip(net.subdomain_indices[j],net.order_subdomain[j])
            src[v]=net.upstream_nodes[u]
            @assert all(i->level[i]>0,src[v])
            level[v]=1+maximum((level[i] for i in src[v]);init=0)
        end
    end
    @assert minimum(level)==1
    groups=[Int[] for _ in 1:maximum(level)]
    for v in eachindex(level)
        push!(groups[level[v]],v)
    end
    ns=Int(W.tosecond(m.clock.dt)/m.routing.overland_flow.timestepping.dt_fixed)
    Plan3(groups,src,zeros(8,6+ns),zeros(8,ns+1))
end
function slope3!(model,domain,dt,hist,plan)
    (;alpha_term,mannings_n,beta,alpha_pow,alpha)=model.parameters
    (;h,q,q_av,storage,qin,qin_av,qlat,to_river)=model.variables
    (;surface_flow_width,flow_length,slope,flow_fraction_to_river)=domain.parameters
    ds=model.timestepping.dt_fixed
    ns=size(hist,1)
    @assert beta==0.6 && !model.timestepping.adaptive && dt==ds*ns && size(plan.z)==(8,ns+6)
    @. alpha_term=W.pow(mannings_n/sqrt(slope),beta)
    @. alpha=alpha_term*W.pow(surface_flow_width,alpha_pow)
    qlat .= model.boundary_conditions.inwater ./ flow_length
    z=plan.z;out=plan.out
    for group in plan.groups, j=1:8:length(group)
        n=min(8,length(group)+1-j)
        for l=1:n
            v=group[j+l-1]
            w=surface_flow_width[v]
            z[l,1]=q[v];z[l,2]=W.pow(q[v],beta)
            z[l,3]=ds/flow_length[v];z[l,4]=alpha[v]
            z[l,5]=qlat[v];z[l,6]=ds*qlat[v]
            insum=divsum=0.
            up=plan.src[v]
            for s=1:ns
                incoming=diverted=0.
                for u in up
                    f=flow_fraction_to_river[u]
                    y=hist[s,u]
                    diverted+=y*f
                    if w>0.
                        incoming+=y*(1.0-f)
                    end
                end
                z[l,6+s]=incoming
                insum+=incoming*ds
                divsum+=diverted*ds
            end
            qin[v]=z[l,6+ns];qin_av[v]=insum/dt;to_river[v]=divsum/dt
        end
        flags=ccall((:chain,slib),Cint,(Ptr{Float64},Cint,Ptr{Float64}),z,ns,out)
        for l=1:n
            v=group[j+l-1];w=surface_flow_width[v];dx=flow_length[v]
            if !iszero(flags & (1<<(l-1)))
                x=z[l,1];xp=z[l,2]
                for s=1:ns
                    x,xp=wave2(z[l,6+s],x,z[l,5],alpha[v],beta,ds,dx,xp)
                    out[l,s]=x
                end
                out[l,ns+1]=xp
            end
            total=0.
            for s=1:ns
                hist[s,v]=out[l,s]
                total+=out[l,s]*ds
            end
            q[v]=out[l,ns];q_av[v]=total/dt
            if w>0.
                h[v]=alpha[v]*out[l,ns+1]/w
            end
            storage[v]=dx*w*h[v]
        end
    end
end
struct Fast3;plan::Plan3;cache::Vector{Float64};hist::Matrix{Float64};buf::Buckets;end
Base.show(io::IO,::Fast3)=print(io,"Fast3")
function (opt::Fast3)(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    land_opt(opt.buf,land,routing,domain,config,dt)
    times[2]+=(time_ns()-t)*1e-9;t=time_ns()
    @assert !W.do_water_demand(config)
    recharge=subsurface_flow.boundary_conditions.recharge
    recharge .= soil.variables.recharge
    recharge .*= domain.land.parameters.flow_width * 0.001 * (W.tosecond(W.BASETIMESTEP)/dt)
    subsurface_flow.variables.zi .= soil.variables.zi ./ 1000.0
    W.kh_layered_profile!(soil,subsurface_flow,soil.parameters.kv_profile,dt)
    W.update!(subsurface_flow,domain.land,clock.dt/W.BASETIMESTEP)
    W.update!(soil,(;runoff,land.demand,subsurface_flow))
    times[3]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_lateral_inflow!(overland_flow,(;soil,allocation,subsurface_flow),domain.land.parameters.area,config,dt)
    slope3!(overland_flow,domain.land,dt,opt.hist,opt.plan)
    times[4]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_lateral_inflow!(river_flow,(;allocation=river_flow.allocation,runoff,overland_flow,subsurface_flow),domain,dt)
    W.update_inflow!(river_flow.boundary_conditions.reservoir,river_flow,(;overland_flow,subsurface_flow),domain.reservoir.network)
    river2!(river_flow,domain,clock,opt.cache)
    times[5]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_total_water_storage!(m)
    W.compute_mass_balance!(m,mass_balance)
    times[6]+=(time_ns()-t)*1e-9
    nothing
end
Fast3(m)=Fast3(Plan3(m),zeros(length(m.routing.river_flow.variables.q)),scratch_land(m),Buckets())
