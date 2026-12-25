function warmtrain9(es,m,plain,combined)
    x=features(m)
    open("warm9.csv","w") do io
        println(io,"method,seconds,jit")
        for (tag,step) in (("combined",combined),("fast",plain))
            events=[share4(ev,es[1].model,step) for ev in es]
            res=@timed optimize(events,x,"hot9_"*tag*".csv")
            @assert isequal(res.value,parse.(Float64,readlines("params9_v9.txt")))
            println(io,join((tag,res.time,res.compile_time),","))
            flush(io)
        end
    end
end
warmtrain9(es,m,v9,combined9)
