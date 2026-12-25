# Reusable geometry and compact snow transport, adapted from Wflow 1.0.4.
struct Memory4{B}
    buf::B
    downstream::Vector{Int32}
    snowptr::Vector{Int32}
    snowidx::Vector{Int32}
    snowcoef::Vector{Float64}
    deep::Vector{Float64}
end
function Memory4(m,b)
    net=m.domain.land.network
    down=zeros(Int32,length(net.order))
    ptr=Int32[1];idx=Int32[]
    for (i,v) in enumerate(net.order)
        out=W.outneighbors(net.graph,v)
        isempty(out) || (down[v]=only(out))
        append!(idx,net.upstream_nodes[i])
        push!(ptr,length(idx)+1)
    end
    p=m.land.soil.parameters
    deep=[W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,p.soilthickness[i],i,p.nlayers[i]) for i in eachindex(down)]
    Memory4(b,down,ptr,idx,min.(0.5,m.domain.land.parameters.slope./5.67),deep)
end
function snow4!(w,snow,domain)
    (;snow_storage,snow_water,snow_in,snow_out)=snow.variables
    # Both capacities are needed before any upstream additions. Reuse outputs.
    @inbounds for i in eachindex(snow_storage)
        f=w.snowcoef[i]*min(1.,snow_storage[i]/10000.)
        snow_out[i]=f*snow_storage[i]
        snow_in[i]=snow_water[i]*f
    end
    @inbounds for v in domain.network.order
        s=min(snow_storage[v],snow_out[v])
        a=min(snow_water[v],snow_in[v])
        snow_storage[v]-=s
        snow_water[v]-=a
        snow_out[v]=s+a
        d=w.downstream[v]
        if d!=0
            snow_storage[d]+=s
            snow_water[d]+=a
        end
    end
    @inbounds for (j,v) in enumerate(domain.network.order)
        z=0.
        for h=w.snowptr[j]:w.snowptr[j+1]-1
            z+=snow_out[w.snowidx[h]]
        end
        snow_in[v]=z
    end
end
function diag4!(model)
    v=model.variables;p=model.parameters
    @inbounds for i in eachindex(v.zi)
        u=sum(@view v.ustorelayerdepth[i][1:p.nlayers[i]])
        s=v.satwaterdepth[i]
        zi=max(0.,p.soilthickness[i]-s/(p.theta_s[i]-p.theta_r[i]))
        t=W.set_layerthickness(zi,p.sumlayers[i],p.act_thickl[i])
        v.zi[i]=zi;v.ustoredepth[i]=u
        v.ustorecapacity[i]=p.soilwatercapacity[i]-s-u
        v.ustorelayerthickness[i]=t
        v.n_unsatlayers[i]=W.number_of_active_layers(t)
        v.total_soilwater_storage[i]=s+u
    end
end
