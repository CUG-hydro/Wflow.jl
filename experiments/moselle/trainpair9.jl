function trainpair9(es,m,base,alt)
    x=features(m)
    open("timepair9.csv","w") do io
        println(io,"method,seconds,jit")
        for (step,tag) in ((base,"base9"),(alt,"cached9"))
            events=[share4(ev,es[1].model,step) for ev in es]
            candidate(events[1],ones(size(x,2)))
            path="fit9_"*tag*".csv"
            result=@timed optimize(events,x,path)
            @assert all(isfinite,result.value)
            write("params9_"*tag*".txt",join(result.value,"\n"))
            println(io,join((tag,result.time,result.compile_time),","));flush(io)
        end
    end
end
trainpair9(es,m,v9,cached9)
