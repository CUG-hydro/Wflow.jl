function basinval(es,k,r,m,v6)
    # One fixed start per window. Matched is the reference for the discrete refinement.
    specs=(("matched",Step78(m,2)),("limited",Step78(m,3)),("d200",v6),
           ("d100",Refine(m,.1)),("d050",Refine(m,.05)),("d010",Refine(m,.01)))
    open("basin.csv","w") do io
        println(io,"day,method,Q,mean_abs_unsat,mean_abs_sat,max_unsat,max_sat")
        for ev in es
            t=zeros(6)
            models=[assign!(fork_model(ev.base),k,r) for _ in specs]
            for (day,data) in enumerate(ev.days)
                for (model,(tag,step)) in zip(models,specs)
                    step(model,t,data,inputs(model))
                    q=model.routing.river_flow.variables.q_av[ev.idx]
                    @assert isfinite(q)
                    println(io,join((ev.base.clock.iteration+day,tag,q,soilerr78(models[1],model)...),","))
                end
                flush(io)
            end
        end
    end
end
basinval(es,k,r,m,v6)
