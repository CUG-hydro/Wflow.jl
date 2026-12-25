function calibrate9(es,m,v6,mode)
    mode in ("strict","fast","cache","combined") || error("WFLOW_DRAIN must be strict, fast, cache or combined")
    if mode=="strict"
        step=Strict9(m)
    else
        f=Fast9(m,1)
        if mode=="fast"
            step=f
        else
            bank=slim9!(Dict{Int,NTuple{18,Vector{Float64}}}(),es,f.buf)
            step=mode=="cache" ? Reuse9(f,bank) : Combined9(f,bank)
        end
    end
    events=[share4(ev,es[1].model,step) for ev in es]
    x=features(m)
    candidate(events[1],ones(size(x,2)))
    fitted=@timed optimize(events,x,"candidate_losses_"*mode*".csv")
    w=fitted.value
    @assert all(isfinite,w)
    write("candidate_weights_"*mode*".txt",join(w,"\n"))
    println("training seconds ",fitted.time," compile ",fitted.compile_time)
    multiplier=ratio(w,x)
    observed=parse.(Float64,readlines("qobs.txt"))
    open("candidate_review_"*mode*".csv","w") do io
        println(io,"day,obs,fitted_solver,V6")
        for (ev,win,training) in zip(es,windows,events)
            approx=candidate(training,multiplier).q
            strict=candidate(share4(ev,es[1].model,v6),multiplier).q
            @assert all(isfinite,strict) && all(isfinite,approx)
            for (d,qa,qs) in zip(win,approx,strict)
                println(io,join((d,observed[d],qa,qs),","))
            end
        end
    end
end
