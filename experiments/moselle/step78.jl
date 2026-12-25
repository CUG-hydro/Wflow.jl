# Wflow 1.0.4 src/soil/soil.jl and V4. Preserve scalar order within a cell.
function before78!(a,mode,model,temperature,config,idx)
    v=model.variables;p=model.parameters
    snow=config.model.snow__flag
    reduction=config.model.soil_infiltration_reduction__flag
    mode==1 && fill!(a.used,0)
    @inbounds for i in idx
        u=sum(@view v.ustorelayerdepth[i][1:p.nlayers[i]])
        s=v.satwaterdepth[i]
        zi=max(0.,p.soilthickness[i]-s/(p.theta_s[i]-p.theta_r[i]))
        t=W.set_layerthickness(zi,p.sumlayers[i],p.act_thickl[i])
        v.zi[i]=zi;v.ustoredepth[i]=u
        v.ustorecapacity[i]=p.soilwatercapacity[i]-s-u
        v.ustorelayerthickness[i]=t
        v.n_unsatlayers[i]=W.number_of_active_layers(t)
        if mode==1
            for l=1:v.n_unsatlayers[i]
                j=(a.used[l]+=1)
                a.active[j,l]=i
                a.water[j,l]=v.ustorelayerdepth[i][l]
            end
        end
        v.total_soilwater_storage[i]=s+u
        v.tsoil[i]=W.soil_temperature(v.tsoil[i],p.w_soil[i],temperature[i])
        red=W.infiltration_reduction_factor(v.tsoil[i],p.cf_soil[i];modelsnow=snow,soil_infiltration_reduction=reduction)
        v.f_infiltration_reduction[i]=red
        v.infiltsoilpath[i],v.infiltexcess[i]=W.infiltration(model.boundary_conditions.water_flux_surface[i],
            p.pathfrac[i],p.infiltcapsoil[i],p.infiltcappath[i],v.ustorecapacity[i],red)
    end
end
function drain78!(model,w::Tiles,idx,cache,mode,cutoff)
    G=4
    p=model.parameters;v=model.variables
    a=w.data
    fill!(@view(v.transfer[idx]),0.)
    maxm=maximum(@view v.n_unsatlayers[idx])
    for m in 1:maxm
        compact=mode==1
        @inbounds for j0 in (compact ? (1:cache.used[m]) : idx)
            i=compact ? Int(cache.active[j0,m]) : j0
            nl=v.n_unsatlayers[i]
            !compact && nl<m && continue
            if m<nl
                cap=cache.cap[i,m]
                kv=cache.kv[i,m]
            else
                thick=v.ustorelayerthickness[i]
                cap=thick[m]*(p.theta_s[i]-p.theta_r[i])
                kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,cumsum(thick)[m],i,m)
            end
            u=(compact ? cache.water[j0,m] : v.ustorelayerdepth[i][m])+(m==1 ? v.infiltsoilpath[i] : v.transfer[i])
            c=cache.exponent[i,m]
            if mode==3
                next,flux=analytic_layer(u,kv,cap,c)
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],next,m)
                v.transfer[i]=flux
                continue
            end
            if u<=0.
                v.transfer[i]=0.
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],0.,m)
                continue
            end
            if mode==2 && cutoff==0
                excess=min(kv,max(0.,u-cap))
                s=u-excess
                next,d=kv>excess && s>0. ? matched78(s,kv,cap,c) : (s,0.)
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],next,m)
                v.transfer[i]=excess+d
                continue
            end
            rel=u>=cap ? 1.0 : min(W.pow(u/cap,c),1.)
            st=kv*rel
            f=min(st,max(0.,u-cap))
            u-=f
            n=count6(min(st-f,u))
            if mode==2 && n>cutoff
                next,d=matched78(u,kv,cap,c)
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],next,m)
                v.transfer[i]=f+d
                continue
            end
            # z=(u/u0)^(1-c). Expand the finite Euler recurrence to second order
            # in h=K*(u0/cap)^c/(n*u0). Fallback for steep initial drawdown.
            if mode==4 && n>cutoff
                h=(kv/n)*(f==0. ? rel : min(W.pow(u/cap,c),1.))/u
                if c*h<=0.15
                    b=c-1.0
                    scale=b*(n*h)
                    L=log1p(scale)
                    corr=(c/2)*h*L + h*h*((c*b/4+c*(c+1)/6)*scale-(c*c/4)*(scale-L))/(1+scale)
                    d=-u*expm1(-log1p(scale+corr)/b)
                    v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],u-d,m)
                    v.transfer[i]=f+d
                    continue
                end
            end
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

function land78!(opt,block,buf,model,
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
        before78!(opt.layers,opt.mode,soil,atmospheric_forcing.temperature,config,idx)
        drain78!(soil,buf.buf,idx,opt.layers,opt.mode,opt.cutoff)
        after6!(buf,soil,dt,idx)
    end
    v=soil.variables
    v.actevap .= v.soilevap .+ v.transpiration .+ runoff.variables.ae_openw_r .+ runoff.variables.ae_openw_l .+ W.get_evaporation(demand.paddy)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
struct Step78{B};layers::Layers78;mode::Int;cutoff::Int;block::Int;plan::Layout32;cache::River32;buf::Memory4{B};end
Base.show(io::IO,::Step78)=print(io,"Step78")
function (opt::Step78)(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    land78!(opt,opt.block,opt.buf,land,routing,domain,config,dt)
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

function Step78(m,mode,cutoff=0;block=16384)
    @assert mode in 0:4 && cutoff>=0 && block>0
    Step78(Layers78(m,block),mode,cutoff,block,Layout32(m),River32(m),Memory4(m,Tiles(zeros(56,512),zeros(Int,512))))
end
