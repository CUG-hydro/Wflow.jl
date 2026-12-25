# Fixed substeps, one-way routing. Keep the original order within each reach.
struct River32
    groups::Vector{Vector{Int}}
    src::Vector{Vector{Int}}
    parent::Vector{Int}
    hist::Matrix{Float64}
    z::Matrix{Float64}
    out::Matrix{Float64}
    cache::Vector{Float64}
end
function River32(m)
    net=m.domain.river.network
    n=length(net.indices)
    lev=zeros(Int,n);src=Vector{Vector{Int}}(undef,n)
    parent=zeros(Int,n)
    for v=1:n
        if net.reservoir_indices[v]!=0
            u=only(W.outneighbors(net.graph,v))
            @assert parent[u]==0
            parent[u]=v
        end
    end
    for g in net.order_of_subdomains,j in g
        for (u,v) in zip(net.subdomain_indices[j],net.order_subdomain[j])
            src[v]=net.upstream_nodes[u]
            @assert all(i->lev[i]>0,src[v]) && (parent[v]==0 || lev[parent[v]]>0)
            lev[v]=1+max(parent[v]==0 ? 0 : lev[parent[v]],maximum((lev[i] for i in src[v]);init=0))
        end
    end
    @assert minimum(lev)==1
    groups=[Int[] for _=1:maximum(lev)]
    for v=1:n
        push!(groups[lev[v]],v)
    end
    ns=Int(W.tosecond(m.clock.dt)/m.routing.river_flow.timestepping.dt_fixed)
    River32(groups,src,parent,zeros(ns,n),zeros(32,ns+6),zeros(32,ns+1),zeros(n))
end
function river32!(model,domain,clock,plan)
    (;reservoir,inwater,external_inflow,abstraction)=model.boundary_conditions
    (;alpha_term,mannings_n,beta,alpha_pow,alpha,bankfull_depth)=model.parameters
    (;slope,flow_width,flow_length)=domain.river.parameters
    (;qlat,q,h,storage,qin,qin_av,q_av)=model.variables
    dt=W.tosecond(clock.dt);ds=model.timestepping.dt_fixed
    z=plan.z;out=plan.out;hist=plan.hist;ns=size(hist,1)
    if any(<(0.),external_inflow) || any(<(0.),reservoir.boundary_conditions.external_inflow)
        return river2!(model,domain,clock,plan.cache)
    end
    @assert !model.timestepping.adaptive && dt==ns*ds && beta==0.6
    @. alpha_term=W.pow(mannings_n/sqrt(slope),beta)
    @. alpha=alpha_term*W.pow(flow_width+bankfull_depth,alpha_pow)
    @. qlat=inwater/flow_length
    W.set_flow_vars!(model)
    W.set_reservoir_vars!(reservoir)
    W.update_index_hq!(reservoir,clock)
    rb=reservoir.boundary_conditions
    ids=domain.river.network.reservoir_indices
    @inbounds for group in plan.groups,j=1:32:length(group)
        lanes=min(32,length(group)-j+1)
        for l=1:lanes
            v=group[j+l-1];dx=flow_length[v]
            lat=qlat[v]+(external_inflow[v]/dx-abstraction[v]/dx)
            z[l,1]=q[v];z[l,2]=W.pow(q[v],beta);z[l,3]=ds/dx
            z[l,4]=alpha[v];z[l,5]=lat;z[l,6]=ds*lat
            up=plan.src[v];p=plan.parent[v]
            for s=1:ns
                z[l,6+s]=0.
            end
            for u in up
                for s=1:ns
                    z[l,6+s]+=hist[s,u]
                end
            end
            total=0.
            for s=1:ns
                if p!=0
                    z[l,6+s]=hist[s,p]+z[l,6+s]
                end
                total+=z[l,6+s]*ds
            end
            qin_av[v]=total;qin[v]=z[l,ns+6]
        end
        mask=ccall((:chain32,lib32),Cuint,(Ptr{Float64},Cint,Ptr{Float64},Cint),z,ns,out,lanes)
        for l=1:lanes
            v=group[j+l-1];dx=flow_length[v]
            if !iszero(mask & (1<<(l-1)))
                x=z[l,1];xp=z[l,2]
                for s=1:ns
                    x,xp=wave2(z[l,s+6],x,z[l,5],alpha[v],beta,ds,dx,xp)
                    out[l,s]=x
                end
                out[l,ns+1]=xp
            end
            total=0.;id=ids[v]
            for s=1:ns
                x=out[l,s];total+=x*ds
                if id!=0
                    net=x+rb.inflow_overland[id]+rb.inflow_subsurface[id]+rb.external_inflow[id]
                    W.update!(reservoir,id,net,ds,dt)
                    hist[s,v]=reservoir.variables.outflow[id]
                else
                    hist[s,v]=x
                end
            end
            q[v]=out[l,ns];q_av[v]=total
            h[v]=alpha[v]*out[l,ns+1]/flow_width[v]
            storage[v]=dx*flow_width[v]*h[v]
        end
    end
    W.average_reservoir_vars!(reservoir,dt)
    W.average_flow_vars!(model,dt)
    qin_av ./= dt
    nothing
end
