struct Buckets
    lists::Vector{Vector{Store}}
end
Buckets()=Buckets([sizehint!(Store[],256) for j=1:128])
function solve_layer!(work,v,m)
    for buf in work.lists
        isempty(buf) && continue
        length(buf)>=8 && solve3!(buf)
        for x in buf
            finish_store!(v,x,m)
        end
        empty!(buf)
    end
end
function soil_sweep!(model,work::Buckets)
    p=model.parameters;v=model.variables
    fill!(v.transfer,0.0)
    for m=1:maximum(v.n_unsatlayers)
        for i in eachindex(v.transfer)
            v.n_unsatlayers[i]<m && continue
            z=cumsum(v.ustorelayerthickness[i])[m]
            cap=v.ustorelayerthickness[i][m]*(p.theta_s[i]-p.theta_r[i])
            kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z,i,m)
            u=v.ustorelayerdepth[i][m]+(m==1 ? v.infiltsoilpath[i] : v.transfer[i])
            c=p.c[i][m]
            if u<=0.0
                v.transfer[i]=0.0
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],0.0,m)
                continue
            end
            st=kv*min(W.pow(u/cap,c),1.0)
            f=min(st,max(0.0,u-cap))
            u-=f
            n=Int(cld(min(st-f,u),0.2))
            x=Store(i,n,u,f,n>0 ? kv/n : 0.0,cap,c)
            if n<8
                finish_store!(v,x,m)
            else
                e=63-leading_zeros(n);bucket=min(128,4*e+(n>>(e-2)))
                push!(work.lists[bucket],x)
            end
        end
        solve_layer!(work,v,m)
    end
    nothing
end
struct Simd3;cache::Vector{Float64};hist::Matrix{Float64};buf::Buckets;end
Base.show(io::IO,::Simd3)=print(io,"Simd3")
function (opt::Simd3)(m,times,data,target)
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
    slope2!(overland_flow,domain.land,dt,opt.hist)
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
