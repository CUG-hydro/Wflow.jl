struct Strict9{B};mode::Int;parts::Vector{Float64};block::Int;plan::Layout32;cache::River32;buf::Memory4{B};end
Base.show(io::IO,::Strict9)=print(io,"Strict9")
function (opt::Strict9)(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    splitland!(Val(4),opt.block,opt.buf,land,routing,domain,config,dt)
    times[2]+=(time_ns()-t)*1e-9;t=time_ns()
    @assert !W.do_water_demand(config)
    recharge=subsurface_flow.boundary_conditions.recharge
    recharge .= soil.variables.recharge
    recharge .*= domain.land.parameters.flow_width .* 0.001 .* (W.tosecond(W.BASETIMESTEP)/dt)
    subsurface_flow.variables.zi .= soil.variables.zi ./ 1000.0
    W.kh_layered_profile!(soil,subsurface_flow,soil.parameters.kv_profile,dt)
    z=time_ns()
    opt.parts[1]+=(z-t)*1e-9
    if opt.mode==0
        W.update!(subsurface_flow,domain.land,clock.dt/W.BASETIMESTEP)
    else
        ssf9!(subsurface_flow,domain.land,clock.dt/W.BASETIMESTEP,opt.buf,opt.mode)
    end
    opt.parts[2]+=(time_ns()-z)*1e-9;z=time_ns()
    post4!(soil,(;runoff,land.demand,subsurface_flow))
    opt.parts[3]+=(time_ns()-z)*1e-9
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


function Strict9(m,mode=2)
    checksoil6(m);checkrates6(m)
    Strict9(mode,zeros(3),16384,Layout32(m),River32(m),Memory4(m,Tiles(zeros(56,512),zeros(Int,512))))
end
