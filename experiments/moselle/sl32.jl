const lib32=joinpath(@__DIR__,"chain5.so")
# Same eight-lane wave2 kernel. Use flattened edge arrays and release histories
# as soon as the last downstream group has read them.
struct Layout32
    nodes::Vector{Int32}
    bounds::Vector{Int32}
    ptr::Vector{Int32}
    slot::Vector{Int32}
    source::Vector{Int32}
    frac::Vector{Float64}
    history::Matrix{Float64}
    z::Matrix{Float64}
    out::Matrix{Float64}
    diverted::Vector{Float64}
    alphaterm::Vector{Float64}
    alpha::Vector{Float64}
end
function Layout32(m)
    plan=Plan3(m)
    nodes=Int32[]; bounds=Int32[1];ptr=Int32[1]
    ps=m.domain.land.parameters
    l=m.routing.overland_flow
    (;mannings_n,beta,alpha_pow)=l.parameters
    term=W.pow.(mannings_n./sqrt.(ps.slope),beta)
    alpha=term.*W.pow.(ps.surface_flow_width,alpha_pow)
    lastuse=zeros(Int,length(plan.src))
    for g in plan.groups, j=1:32:length(g)
        for v in @view g[j:min(j+31,end)]
            push!(nodes,v)
            for u in plan.src[v]
                lastuse[u]=length(bounds)
            end
        end
        push!(bounds,length(nodes)+1)
    end
    slot=zeros(Int32,length(nodes));free=Int32[]; assigned=zeros(Int32,length(nodes))
    src=Int32[];frac=Float64[]
    high=0
    for b=1:length(bounds)-1
        for j=bounds[b]:bounds[b+1]-1
            v=nodes[j]
            for u in plan.src[v]
                @assert assigned[u]>0
                push!(src,assigned[u]);push!(frac,ps.flow_fraction_to_river[u])
                if lastuse[u]==b
                    push!(free,assigned[u]);assigned[u]=0
                end
            end
            push!(ptr,length(src)+1)
        end
        for j=bounds[b]:bounds[b+1]-1
            v=nodes[j]
            if lastuse[v]>b
                if isempty(free)
                    high+=1
                    push!(free,high)
                end
                slot[j]=assigned[v]=pop!(free)
            end
        end
    end
    Layout32(nodes,bounds,ptr,slot,src,frac,zeros(size(plan.z,2)-6,high),zeros(32,size(plan.z,2)),zeros(32,size(plan.out,2)),zeros(size(plan.z,2)-6),term,alpha)
end
function slope32!(model,domain,dt,p)
    (;h,q,q_av,storage,qin,qin_av,qlat,to_river)=model.variables
    (;surface_flow_width,flow_length)=domain.parameters
    ds=model.timestepping.dt_fixed
    hist=p.history;ns=size(hist,1)
    beta=model.parameters.beta
    @assert beta==0.6 && !model.timestepping.adaptive && dt==ds*ns && length(q)==length(p.nodes)
    copyto!(model.parameters.alpha_term,p.alphaterm)
    alpha=copyto!(model.parameters.alpha,p.alpha)
    z=p.z;out=p.out;div=p.diverted
    @inbounds for b=1:length(p.bounds)-1
        offset=p.bounds[b]-1
        n=p.bounds[b+1]-1-offset
        for l=1:n
            j=offset+l;v=p.nodes[j]
            w=surface_flow_width[v]
            z[l,1]=q[v];z[l,2]=W.pow(q[v],beta)
            z[l,3]=ds/flow_length[v];z[l,4]=alpha[v]
            lat=model.boundary_conditions.inwater[v]/flow_length[v]
            qlat[v]=lat;z[l,5]=lat;z[l,6]=ds*lat
            for s=1:ns
                z[l,6+s]=0.;div[s]=0.
            end
            for e=p.ptr[j]:p.ptr[j+1]-1
                f=p.frac[e];u=p.source[e]
                for s=1:ns
                    y=hist[s,u]
                    div[s]+=y*f
                    if w>0.
                        z[l,6+s]+=y*(1.0-f)
                    end
                end
            end
            insum=divsum=0.
            for s=1:ns
                insum+=z[l,6+s]*ds
                divsum+=div[s]*ds
            end
            qin[v]=z[l,6+ns];qin_av[v]=insum/dt;to_river[v]=divsum/dt
        end
        flags=ccall((:chain32,lib32),Cuint,(Ptr{Float64},Cint,Ptr{Float64},Cint),z,ns,out,n)
        for l=1:n
            j=offset+l;v=p.nodes[j];w=surface_flow_width[v];dx=flow_length[v]
            if !iszero(flags & (1<<(l-1)))
                x=z[l,1];xp=z[l,2]
                for s=1:ns
                    x,xp=wave2(z[l,6+s],x,z[l,5],alpha[v],beta,ds,dx,xp)
                    out[l,s]=x
                end
                out[l,ns+1]=xp
            end
            total=0.;slot=p.slot[j]
            for s=1:ns
                if slot!=0
                    hist[s,slot]=out[l,s]
                end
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
