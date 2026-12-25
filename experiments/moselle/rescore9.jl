# Score each trained parameter vector over ALL events using the original V6 solver.
function rescore9(es,m,step)
    events=[share4(ev,es[1].model,step) for ev in es]
    x=features(m)
    obs=parse.(Float64,readlines("qobs.txt"))
    open("rescore9.csv","w") do io
        println(io,"weights,day,obs,Q")
        for tag in ("v6","v8","v9")
            w=parse.(Float64,readlines("params9_"*tag*".txt"))
            k=ratio(w,x)
            for (ev,days) in zip(events,windows)
                q=candidate(ev,k).q
                for (d,y) in zip(days,q)
                    @assert isfinite(y)
                    println(io,join((tag,d,obs[d],y),","))
                end
            end
            flush(io)
        end
    end
end
rescore9(es,m,v6)
