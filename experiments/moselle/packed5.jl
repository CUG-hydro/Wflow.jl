@inline function flush5!(w,v,m,b,n)
    a=w.data
    good=GC.@preserve a ccall((:tile,tilelib),Cint,(Ptr{Float64},Ptr{Float64}),pointer(a,1+56*(b-1)),tables3)==0
    @inbounds for j=1:n
        i=reinterpret(Int,a[j,b])
        if good
            v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],a[j+16,b],m)
            v.transfer[i]=a[j+24,b]
        else
            finish_store!(v,Store(i,reinterpret(Int,a[8+j,b]),a[j+16,b],a[j+24,b],a[j+32,b],a[j+40,b],a[j+48,b]),m)
        end
    end
    w.counts[b]=0
end
function packed5!(model,w::Tiles,idx)
    p=model.parameters;v=model.variables
    a=w.data
    fill!(@view(v.transfer[idx]),0.)
    maxm=maximum(@view v.n_unsatlayers[idx])
    for m in 1:maxm
        @inbounds for i in idx
            v.n_unsatlayers[i]<m && continue
            thick=v.ustorelayerthickness[i]
            z=cumsum(thick)[m]
            cap=thick[m]*(p.theta_s[i]-p.theta_r[i])
            kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z,i,m)
            u=v.ustorelayerdepth[i][m]+(m==1 ? v.infiltsoilpath[i] : v.transfer[i])
            c=p.c[i][m]
            if u<=0.
                v.transfer[i]=0.
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],0.,m)
                continue
            end
            rel=min(W.pow(u/cap,c),1.)
            st=kv*rel
            f=min(st,max(0.,u-cap))
            u-=f
            n=Int(cld(min(st-f,u),0.2))
            if n>0 && f==0.0
                rate=kv/n
                t=min(rate*rel,u)
                f+=t
                u-=t
                n-=1
            else
                rate=n>0 ? kv/n : 0.
            end
            if n<3
                finish_store!(v,Store(i,n,u,f,rate,cap,c),m)
            else
                e=63-leading_zeros(n);b=n<8 ? n : min(128,4*e+(n>>(e-2)))
                j=(w.counts[b]+=1)
                a[j,b]=reinterpret(Float64,i);a[8+j,b]=reinterpret(Float64,n)
                a[16+j,b]=u;a[24+j,b]=f;a[32+j,b]=rate;a[40+j,b]=cap;a[48+j,b]=c
                j==8 && drain4!(w,v,m,b,8)
            end
        end
        for b in eachindex(w.counts)
            n=w.counts[b]
            n==0 && continue
            for j=n+1:8
                a[j+8,b]=0.
                a[j+16,b]=1.
                a[j+24,b]=0.
                a[j+32,b]=0.
                a[j+40,b]=1.
                a[j+48,b]=1.
            end
            flush5!(w,v,m,b,n)
        end
    end
    nothing
end

function packedland5!(block,buf,model,
    routing,
    domain,
    config,
    dt,
)
    (; parameters) = domain.land
    (; glacier, snow, interception, runoff, soil, demand, allocation, atmospheric_forcing) =
        model

    W.update!(interception, atmospheric_forcing)

    W.update_boundary_conditions!(snow, (; interception))
    W.update!(snow, atmospheric_forcing)
    if config.model.snow_gravitational_transport__flag
        snow4!(buf,snow, domain.land)
    end

    W.update!(glacier, atmospheric_forcing)

    W.update_boundary_conditions!(
        runoff,
        (; glacier, snow, interception),
        routing,
        domain.river.network,
    )
    W.update!(runoff, atmospheric_forcing, parameters)

    if W.do_water_demand(config)
        (; potential_transpiration) = soil.boundary_conditions
        (; h3_high, h3_low) = soil.parameters
        potential_transpiration .= W.get_potential_transpiration(interception)
        @. soil.variables.h3 = W.feddes_h3(h3_high, h3_low, potential_transpiration, dt)
    end
    W.update_water_demand!(demand, soil)
    W.update_water_allocation!(allocation, demand, routing, domain, dt)

    W.soil_fraction!(soil, glacier, parameters)
    boundary4!(
        soil,
        atmospheric_forcing,
        (; interception, runoff, demand, allocation),
    )

    n=length(soil.variables.zi)
    for start=1:block:n
        idx=start:min(n,start+block-1)
        before5!(soil,atmospheric_forcing.temperature,config,idx)
        packed5!(soil,buf.buf,idx)
        after5!(buf,soil,dt,idx)
    end
    v=soil.variables
    v.actevap .= v.soilevap .+ v.transpiration .+ runoff.variables.ae_openw_r .+ runoff.variables.ae_openw_l .+ W.get_evaporation(demand.paddy)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
