const W=Wflow
const parts=["forcing","land","subsurface","overland","river","balance"]
function splitstep!(m,times)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    W.load_dynamic_input!(m)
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
function fork_model(m)
    r,l,b,c=deepcopy((m.routing,m.land,m.mass_balance,m.clock))
    W.Model(m.config,m.domain,r,l,b,c,m.reader,m.writer,m.type)
end
function measure(m,steps)
    v=fork_model(m)
    a=zeros(6)
    for j=1:steps
        splitstep!(v,a)
    end
    println("start ",m.clock.iteration+1," steps ",steps," cost ",round.(a,digits=4)," % ",round.(100a/sum(a),digits=1))
    flush(stdout)
    a
end
function forward!(m,laststep)
    while m.clock.iteration<laststep
        W.run_timestep!(m;write_model_output=false)
    end
    m
end
