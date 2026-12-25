function testpath(e,k,r,step)
    reset!(e)
    v=assign!(e.model,k,r)
    target=inputs(v)
    times=zeros(6)
    q=map(e.days) do data
        step(v,times,data,target)
        v.routing.river_flow.variables.q_av[e.idx]
    end
    (;q,times)
end
function checkfields(v)
    o=v.routing.overland_flow.variables
    h=v.routing.river_flow.variables
    s=v.land.soil.variables
    deepcopy((o.q,o.q_av,o.to_river,o.h,o.storage,o.qin,o.qin_av,h.q,h.q_av,h.storage,s.satwaterdepth,s.ustorelayerdepth,v.routing.subsurface_flow.variables.ssf))
end
function compare_run(e,k,r,step,ref)
    GC.gc(false)
    t=@timed testpath(e,k,r,step)
    v=t.value
    out=checkfields(e.model)
    @assert isequal(out,ref.out) && isequal(v.q,ref.q)
    println(join((e.base.clock.iteration+1,step,t.time,t.compile_time,v.times...,t.bytes),","))
    flush(stdout)
end
function reference_step!(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update!(land,routing,domain,config,dt)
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
    W.update!(overland_flow,domain.land,dt)
    times[4]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_lateral_inflow!(river_flow,(;allocation=river_flow.allocation,runoff,overland_flow,subsurface_flow),domain,dt)
    W.update_inflow!(river_flow.boundary_conditions.reservoir,river_flow,(;overland_flow,subsurface_flow),domain.reservoir.network)
    W.update!(river_flow,domain,clock)
    times[5]+=(time_ns()-t)*1e-9;t=time_ns()
    W.update_total_water_storage!(m)
    W.compute_mass_balance!(m,mass_balance)
    times[6]+=(time_ns()-t)*1e-9
    nothing
end
