function profile9(es,warm,k,r,steps)
    labels=("original","flat","flat_newton")
    group4(devnull,warm,k,r,steps,labels,0)
    open("sub9.csv","w") do io
        println(io,"rep,day,method,cpu,bytes,input,land,sub,slope,river,balance,Q,fields")
        open("profile9.csv","w") do out
            println(out,"window,method,prep,ssf,post")
            for ev in es
                for s in steps;fill!(s.parts,0.);end
                group4(io,ev,k,r,steps,labels,1)
                for (tag,step) in zip(labels,steps)
                    println(out,join((ev.base.clock.iteration+1,tag,step.parts...),","))
                end
                flush(out)
            end
        end
    end
end
profile9(es,warm,k,r,(f9,s9,z9))
