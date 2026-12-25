function train9(es,m,v6,v7,v8,corr)
    x=features(m)
    open("time9.csv","w") do io
        println(io,"method,seconds,jit")
        for (step,tag) in ((v6,"v6"),(v7,"strict9"),(v8,"v8"),(corr,"v9"))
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
train9(es,m,v6,precise9,v8,v9)
