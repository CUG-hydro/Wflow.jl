function year9(k,i)
    src=setup("data/year9")
    try
        @assert site(src)==i
        tags=("v6","strict9","v8","v9")
        steps=(Split6(src,16384,4),Strict9(src),Step78(src,2),Fast9(src,1))
        models=[assign!(fork_model(src),k,1.) for step in steps]
        pairs=Tuple{Array,Array}[]
        x,y=models[1:2]
        buffers!(pairs,(x.routing,x.land,x.mass_balance),(y.routing,y.land,y.mass_balance))
        @assert length(pairs)==199
        ref=readlines("annual6.csv")[2:end]
        t=zeros(6)
        open("year9.csv","w") do io
            println(io,"day,date,method,Q,mean_abs_unsat,mean_abs_sat,max_unsat,max_sat,vs8_mean_unsat,vs8_mean_sat,vs8_max_unsat,vs8_max_sat")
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
                    println(io,join((d,dt,tags[j],q,soilerr78(x,v)...,(j==4 ? soilerr78(models[3],v) : (0.,0.,0.,0.))...),","))
                end
                for (a,b) in pairs
                    @assert isequal(a,b)
                end
                d%5==0 && flush(io)
            end
        end
    finally
        W.close_files(src)
    end
end
year9(k,i)
