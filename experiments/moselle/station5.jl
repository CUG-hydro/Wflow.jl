# The original Wflow reader advances a separate forcing clock.
function advance_station!(src,v,step,t)
    W.advance!(src.clock)
    W.load_dynamic_input!(src)
    step(v,t,inputs(src),inputs(v))
    @assert src.clock.iteration==v.clock.iteration && src.clock.time==v.clock.time
end
function prepare_station(u,idx,step)
    src=fork_model(u);v=fork_model(u);work=fork_model(u);t=zeros(6)
    map(windows) do win
        while v.clock.iteration<first(win)-1
            advance_station!(src,v,step,t)
        end
        snapshot=fork_model(v)
        share4((;base=snapshot,idx,days=forcing(snapshot,length(win))),work,step)
    end
end
function validate_station(u,idx,step,x,w)
    src=fork_model(u)
    v=assign!(fork_model(u),ratio(w,x),1.)
    t=zeros(6)
    ref=readlines("annual4.csv")[2:end]
    open("station5_year.csv","w") do io
        println(io,"date,original,local_v5")
        for day=1:366
            advance_station!(src,v,step,t)
            q=v.routing.river_flow.variables.q_av[idx]
            stamp,y,_,_=split(ref[day],',')
            @assert abs(q-parse(Float64,y))<1e-7
            println(io,join((stamp,y,q),","))
        end
    end
end
function station5(m,i)
    u=upstream(m,i)
    try
        idx=site(u)
        il,ir=mapping_indices(m,u)
        @assert ir[idx]==i
        x=features(m)[:,il]
        step=Multi5(u,512)
        pre=@timed prepare_station(u,idx,step)
        tr=@timed optimize(pre.value,x,"station5_train.csv")
        checkfit(tr.value,"station5_train.csv")
        write("station5_weights.txt",join(tr.value,"\n"))
        va=@timed validate_station(u,idx,step,x,tr.value)
        open("station5_time.csv","w") do io
            println(io,"phase,wall_s,compile_s")
            for (n,z) in zip(("refresh","train","annual"),(pre,tr,va))
                println(io,join((n,z.time,z.compile_time),","))
                println(n," ",z.time," JIT ",z.compile_time)
            end
        end
    finally
        W.close_files(u)
    end
end
