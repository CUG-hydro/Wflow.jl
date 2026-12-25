# Stress test the worst and typical crossings. Keep an explicit Euler loop.
function limits()
    rows=readlines("layers.csv")[2:end]
    errs=readlines("convergence.csv")[2:end]
    score(a)=begin
        x=split(a,',')
        abs(parse(Float64,x[11])-parse(Float64,x[5]))
    end
    gap(a)=begin
        x=split(a,',')
        abs(parse(Float64,x[6])-parse(Float64,x[5]))
    end
    id=unique(vcat(sortperm(score.(errs),rev=true)[1:8],sortperm(gap.(errs),rev=true)[1:8]))
    open("stress.csv","w") do io
        println(io,"sample_id,U,K,C,c,delta,matched,limited,original_euler,limited_euler")
        for j in id
            d,i,l,u,K,C,c,q=parse.(Float64,split(rows[j],','))
            a,b=methods_val(u,K,C,c)
            for step in (.2,.01,.001,.0001,.00001)
                f=integrate_val(u,K,C,c,step,false)[2]
                g=u<=C ? f : integrate_val(u,K,C,c,step,true)[2]
                println(io,join((j,u,K,C,c,step,a,b,f,g),","))
            end
            flush(io)
        end
    end
end
limits()
