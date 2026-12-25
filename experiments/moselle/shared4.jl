# Immutable window snapshots, one writable model and one shared scratch plan.
struct Event4{E,T}
    source::E
    step::T
end
function share4(ev,x,step)
    @assert x.domain === ev.base.domain
    pairs=Tuple{Array,Array}[]
    b=ev.base
    buffers!(pairs,(x.routing,x.land,x.mass_balance),(b.routing,b.land,b.mass_balance))
    Event4((;base=b,model=x,pairs,ev.idx,ev.days),step)
end
function candidate(ev::Event4,k=1.,r=1.)
    z=testpath(ev.source,k,r,ev.step)
    (;q=z.q,model=ev.source.model)
end
function windows4(m,i,step)
    b=fork_model(m)
    x=fork_model(m)
    map(windows) do win
        forward!(b,first(win)-1)
        snapshot=fork_model(b)
        share4((;base=snapshot,idx=i,days=forcing(snapshot,length(win))),x,step)
    end
end
function memreport(es,events)
    # Include all model arrays tracked by buffers!, count shared objects only once.
    old=map(e->(e.pairs,e.days),es)
    new=map(e->(e.source.pairs,e.source.days),events)
    println("array payload and containers, original ",Base.summarysize(old)," shared ",Base.summarysize(new))
    println("one model buffers ",sum(sizeof(a) for (a,b) in first(es).pairs))
end
function train4(es,m,step)
    x=features(m)
    events=[share4(e,es[1].model,step) for e in es]
    memreport(es,events)
    candidate(events[1],ones(size(x,2)))
    timer=@timed optimize(events,x,"training4.csv")
    println("training time ",timer.time," jit ",timer.compile_time)
    write("weights4.txt",join(timer.value,"\n"))
    checkfit(timer.value,"training4.csv")
end
