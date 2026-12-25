struct Fast4{B};plan::Layout4;cache::Vector{Float64};buf::Memory4{B};end
Base.show(io::IO,::Fast4)=print(io,"Fast4")
function (opt::Fast4)(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    land4(opt.buf,land,routing,domain,config,dt)
    times[2]+=(time_ns()-t)*1e-9;t=time_ns()
    @assert !W.do_water_demand(config)
    recharge=subsurface_flow.boundary_conditions.recharge
    recharge .= soil.variables.recharge
    recharge .*= domain.land.parameters.flow_width .* 0.001 .* (W.tosecond(W.BASETIMESTEP)/dt)
    subsurface_flow.variables.zi .= soil.variables.zi ./ 1000.0
    W.kh_layered_profile!(soil,subsurface_flow,soil.parameters.kv_profile,dt)
    W.update!(subsurface_flow,domain.land,clock.dt/W.BASETIMESTEP)
    W.update!(soil,(;runoff,land.demand,subsurface_flow))
    times[3]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_lateral_inflow!(overland_flow,(;soil,allocation,subsurface_flow),domain.land.parameters.area,config,dt)
    slope4!(overland_flow,domain.land,dt,opt.plan)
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
Fast4(m,b=Buckets())=Fast4(Layout4(m),zeros(length(m.routing.river_flow.variables.q)),Memory4(m,b))
