# State-independent only with fixed meteorology, canopy and snow parameters, and fixed
# initial snow and interception per event. Rebuild if any of these change.
function canopyfields9(land)
    c=land.interception.variables
    p=land.interception.parameters
    v=p.vegetation_parameter_set
    s=land.snow.variables;b=land.snow.boundary_conditions
    (v.canopygapfraction,v.cmax,p.e_r,c.canopy_potevap,c.throughfall,c.interception_rate,
    c.stemflow,c.canopy_storage,s.snow_storage,s.snow_water,s.swe,s.snow_melt,s.runoff,
    s.snow_in,s.snow_out,b.effective_precip,b.snow_precip,b.liquid_precip)
end
function prepare9(events,buf)
    bank=Dict{Int,NTuple{18,Vector{Float64}}}()
    for ev in events
        x=fork_model(ev.base)
        (;atmospheric_forcing,interception,snow)=x.land
        @assert x.config.model.snow_gravitational_transport__flag
        for data in ev.days
            W.advance!(x.clock)
            foreach(copyto!,inputs(x),data)
            W.update!(interception,atmospheric_forcing)
            W.update_boundary_conditions!(snow,(;interception))
            W.update!(snow,atmospheric_forcing)
            snow4!(buf,snow,x.domain.land)
            @assert !haskey(bank,x.clock.iteration)
            bank[x.clock.iteration]=map(copy,canopyfields9(x.land))
        end
    end
    bank
end
function landreuse9!(opt,day,block,buf,model,
    routing,
    domain,
    config,
    dt,
)
    (; parameters) = domain.land
    (; glacier, snow, interception, runoff, soil, demand, allocation, atmospheric_forcing) =
        model

    foreach(copyto!,canopyfields9(model),opt.bank[day])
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
        vector9!(soil,idx)
        after6!(buf,soil,dt,idx)
    end
    v=soil.variables
    v.actevap .= v.soilevap .+ v.transpiration .+ runoff.variables.ae_openw_r .+ runoff.variables.ae_openw_l .+ W.get_evaporation(demand.paddy)
    @. soil.variables.actevap += interception.variables.interception_rate
    return nothing
end
struct Reuse9{B,T};bank::T;mode::Int;parts::Vector{Float64};block::Int;plan::Layout32;cache::River32;buf::Memory4{B};end
Base.show(io::IO,::Reuse9)=print(io,"Reuse9")
function (opt::Reuse9)(m,times,data,target)
    t=time_ns()
    (;clock,routing,domain,config,land,mass_balance)=m
    (;soil,runoff,allocation)=land
    (;overland_flow,river_flow,subsurface_flow)=routing
    W.advance!(clock)
    foreach(copyto!,target,data)
    W.storage_prev!(m,mass_balance)
    dt=W.tosecond(clock.dt)
    times[1]+=(time_ns()-t)*1e-9;t=time_ns()
    landreuse9!(opt,clock.iteration,opt.block,opt.buf,land,routing,domain,config,dt)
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


function Reuse9(f::Fast9,bank)
    Reuse9(bank,f.mode,zeros(3),f.block,f.plan,f.cache,f.buf)
end
function testreuse9(es,warm,k,r,v9)
    prepare9((warm,),v9.buf)
    prep=@timed prepare9(es,v9.buf)
    bank=prep.value
    open("precompute9.csv","w") do io
        println(io,"days,seconds,jit,bytes")
        println(io,join((length(bank),prep.time,prep.compile_time,Base.summarysize(bank)),","))
    end
    replay=Reuse9(v9,bank)
    paired4(es,warm,k,r,(v9,replay),("v9","cached9"),"reuse9.csv";reps=2)
    return replay
end
# Benchmark construction is performed in the full runner.
