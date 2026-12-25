using Wflow, Dates, Serialization, Logging
cd(@__DIR__)
function setup(out="data/benchmark")
    c=Wflow.Config("sbm_config.toml")
    c.time.endtime=DateTime(2001,1,1)
    c.dir_output=out
    c.model.cold_start__flag=false
    c.model.kinematic_wave__adaptive_time_step_flag=false
    c.model.land_kinematic_wave__time_step=7200.0
    c.model.river_kinematic_wave__time_step=3600.0
    m=Wflow.Model(c)
    Wflow.load_fixed_forcing!(m)
    return m
end
function site(m)
    net=m.domain.river.network
    Wflow.NCDataset("data/input/staticmaps-moselle.nc") do ds
        a=Wflow.read_standardized(ds,"wflow_gauges_grdc",(x=:,y=:,time=1))
        i=only(findall(isequal(9116084),a[net.indices]))
        println("gauge ",i," ",net.indices[i]," land=",length(m.domain.land.network.indices)," river=",length(net.indices))
        i
    end
end
function record(m,i)
    r=m.routing.river_flow
    b=r.boundary_conditions
    rb=b.reservoir.boundary_conditions
    initial=deepcopy(r)
    q=zeros(366)
    global states=Dict{Int,Any}()
    days=map(1:366) do t
        if t in (1,34,55,146)
            states[t]=deepcopy((m.routing,m.land,m.mass_balance,m.clock))
        end
        sec=@elapsed Wflow.run_timestep!(m;write_model_output=false)
        q[t]=r.variables.q_av[i]
        t%30==0 && (println(t," ",m.clock.time," ",q[t]," sec=",sec);flush(stdout))
        (;clock=deepcopy(m.clock),inwater=copy(b.inwater),precip=copy(rb.precipitation),evap=copy(rb.evaporation),over=copy(rb.inflow_overland),sub=copy(rb.inflow_subsurface),sec)
    end
    (;initial,days,q,i,domain=m.domain)
end
if abspath(PROGRAM_FILE)==@__FILE__
    m=setup()
    i=site(m)
    d=record(m,i)
    Wflow.close_files(m)
    serialize("cache.bin",d)
    println("done ",sum(v.sec for v in d.days[2:end]))
end
