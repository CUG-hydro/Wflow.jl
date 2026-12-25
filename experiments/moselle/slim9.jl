# Copy only the state driving snow/interception. One allocation per array and day on first fill.
function slim9!(bank,events,buf)
    seen=Set{Int}()
    for ev in events
        x=ev.base
        @assert x.config.model.snow_gravitational_transport__flag
        (;atmospheric_forcing,interception,snow)=deepcopy((;x.land.atmospheric_forcing,x.land.interception,x.land.snow))
        dst=(atmospheric_forcing.precipitation,atmospheric_forcing.potential_evaporation,atmospheric_forcing.temperature,
             interception.parameters.vegetation_parameter_set.leaf_area_index)
        state=canopyfields9((;interception,snow))
        for (j,data) in enumerate(ev.days)
            day=x.clock.iteration+j
            @assert !(day in seen)
            push!(seen,day)
            foreach(copyto!,dst,data[1:4])
            W.update!(interception,atmospheric_forcing)
            W.update_boundary_conditions!(snow,(;interception))
            W.update!(snow,atmospheric_forcing)
            snow4!(buf,snow,x.domain.land)
            entry=get!(bank,day) do
                map(similar,state)
            end
            foreach(copyto!,entry,state)
        end
    end
    @assert length(seen)==length(bank)
    bank
end
function slimtest9(es,warm,cached9)
    buf=cached9.buf
    slim9!(empty(cached9.bank),(warm,),buf)
    bank=empty(cached9.bank)
    open("slim9.csv","w") do io
        println(io,"rep,seconds,jit,gc")
        for j=1:3
            run=@timed slim9!(bank,es,buf)
            @assert isequal(bank,cached9.bank)
            println(io,join((j,run.time,run.compile_time,run.gctime),","))
        end
    end
end
