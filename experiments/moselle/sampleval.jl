include("refine.jl")
include("testutil9.jl")
function sampleval(es,warm,k,r,m,v6)
    probe=Refine(m,.2,true)
    group4(devnull,warm,k,r,(v6,probe),("v6","check"),0)
    empty!(probe.records);fill!(probe.counts,0)
    open("sample_check.csv","w") do io
        println(io,"rep,day,method,cpu,bytes,input,land,sub,slope,river,balance,Q,fields")
        for ev in es
            group4(io,ev,k,r,(v6,probe),("v6","check"),1)
        end
    end
    open("layers.csv","w") do io
        println(io,"day,cell,layer,U,K,C,c,Qoriginal")
        for t in probe.records
            println(io,join(t,","))
        end
    end
    write("population.csv","total,over,partial,above_K\n"*join(probe.counts,",")*"\n")
    println("population ",probe.counts," sampled ",length(probe.records))
end
sampleval(es,warm,k,r,m,v6)
