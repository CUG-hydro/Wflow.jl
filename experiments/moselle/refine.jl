function refine!(model,w::Tiles,idx,opt)
    G=4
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
            if opt.capture
                observe_layer!(opt,i,m,u,kv,cap,c)
            end
            if u<=0.
                v.transfer[i]=0.
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],0.,m)
                continue
            end
            rel=u>=cap ? 1.0 : min(W.pow(u/cap,c),1.)
            st=kv*rel
            f=min(st,max(0.,u-cap))
            u-=f
            n=Int(cld(min(st-f,u),opt.delta))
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
                b=G*(b-1)+1
                count=(w.counts[b]+=1)
                h=b+((count-1)>>3)
                j=1+((count-1)&7)
                a[j,h]=reinterpret(Float64,i);a[8+j,h]=reinterpret(Float64,n)
                a[16+j,h]=u;a[24+j,h]=f;a[32+j,h]=rate;a[40+j,h]=cap;a[48+j,h]=c
                count==8*G && finishsplit!(w,v,m,b,Val(G))
            end
        end
        for h in 1:G:length(w.counts)
            n=w.counts[h]
            n==0 && continue
            b=h
            while n>=8
                drain4!(w,v,m,b,8)
                n-=8
                b+=1
            end
            w.counts[h]=0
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

function refineland!(opt,block,buf,model,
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
        refine!(soil,buf.buf,idx,opt)
        after6!(buf,soil,dt,idx)
    end
    v=soil.variables
    v.actevap .= v.soilevap .+ v.transpiration .+ runoff.variables.ae_openw_r .+ runoff.variables.ae_openw_l .+ W.get_evaporation(demand.paddy)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
mutable struct Refine{B};delta::Float64;capture::Bool;day::Int;records::Vector{Tuple{Int,Int,Int,Float64,Float64,Float64,Float64,Float64}};counts::Vector{Int};block::Int;plan::Layout32;cache::River32;buf::Memory4{B};end
Base.show(io::IO,::Refine)=print(io,"Refine")
function (opt::Refine)(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    opt.day=clock.iteration
    refineland!(opt,opt.block,opt.buf,land,routing,domain,config,dt)
    times[2]+=(time_ns()-t)*1e-9;t=time_ns()
    @assert !W.do_water_demand(config)
    recharge=subsurface_flow.boundary_conditions.recharge
    recharge .= soil.variables.recharge
    recharge .*= domain.land.parameters.flow_width .* 0.001 .* (W.tosecond(W.BASETIMESTEP)/dt)
    subsurface_flow.variables.zi .= soil.variables.zi ./ 1000.0
    W.kh_layered_profile!(soil,subsurface_flow,soil.parameters.kv_profile,dt)
    W.update!(subsurface_flow,domain.land,clock.dt/W.BASETIMESTEP)
    post4!(soil,(;runoff,land.demand,subsurface_flow))
    times[3]+=(time_ns()-t)*1e-9;t=time_ns()
    lateral_fast!(overland_flow,soil,allocation,domain,config,dt)
    slope32!(overland_flow,domain.land,dt,opt.plan)
    times[4]+=(time_ns()-t)*1e-9;t=time_ns()
    river_fast!(river_flow,runoff,overland_flow,subsurface_flow,domain,dt)
    river32!(river_flow,domain,clock,opt.cache)
    times[5]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_total_water_storage!(m)
    W.compute_mass_balance!(m,mass_balance)
    times[6]+=(time_ns()-t)*1e-9
    nothing
end
function Refine(m,delta,capture=false)
    checksoil6(m);checkrates6(m)
    @assert delta>0.
    Refine(delta,capture,0,Tuple{Int,Int,Int,Float64,Float64,Float64,Float64,Float64}[],zeros(Int,4),16384,Layout32(m),River32(m),Memory4(m,Tiles(zeros(56,512),zeros(Int,512))))
end
function observe_layer!(opt,i,l,u,kv,cap,c)
    @assert cap>0. && c>1. && kv>=0. && isfinite(u+kv+cap+c)
    opt.counts[1]+=1
    if u>cap
        opt.counts[2]+=1
        if u-cap<kv
            opt.counts[3]+=1
            _,f=W.unsatzone_flow_layer(u,kv,cap,c)
            opt.counts[4]+=f>kv+1.e-10
        end
    end
    if (i+opt.day*137)%307==0
        _,f=W.unsatzone_flow_layer(u,kv,cap,c)
        push!(opt.records,(opt.day,i,l,u,kv,cap,c,f))
    end
end
