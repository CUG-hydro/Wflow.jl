function yearval(k,i)
    src=setup("data/yearval")
    try
        @assert site(src)==i
        tags=("v6","matched","limited")
        steps=(Split6(src,16384,4),Step78(src,2),Step78(src,3))
        models=[assign!(fork_model(src),k,1.) for step in steps]
        x=models[1]
        ref=readlines("annual6.csv")[2:end]
        t=zeros(6)
        open("yearval.csv","w") do io
            println(io,"day,date,method,Q,mean_abs_unsat,mean_abs_sat,max_unsat,max_sat,vs_matched_mean_unsat,vs_matched_mean_sat,vs_matched_max_unsat,vs_matched_max_sat")
            for d=1:366
                W.advance!(src.clock)
                W.load_dynamic_input!(src)
                data=inputs(src)
                dt,_,_,q0=split(ref[d],',')
                @assert dt==string(Date(2000,1,1)+Day(d-1))
                for j in eachindex(steps)
                    v=models[j]
                    steps[j](v,t,data,inputs(v))
                    q=v.routing.river_flow.variables.q_av[i]
                    @assert isfinite(q)
                    j==1 && @assert q==parse(Float64,q0)
                    println(io,join((d,dt,tags[j],q,soilerr78(x,v)...,(j==3 ? soilerr78(models[2],v) : (0.,0.,0.,0.))...),","))
                end
                d%5==0 && flush(io)
            end
        end
    finally
        W.close_files(src)
    end
end
yearval(k,i)
