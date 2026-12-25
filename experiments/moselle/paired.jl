# Linux thread CPU time excludes time descheduled on a shared host.
function cpu_time()
    t=Ref{NTuple{2,Int64}}()
    @assert ccall(:clock_gettime,Cint,(Cint,Ref{NTuple{2,Int64}}),3,t)==0
    t[][1]*1.e9+t[][2]
end
function one_day!(ev,data,step)
    v=ev.model
    a=zeros(6)
    c=cpu_time()
    step(v,a,data,inputs(v))
    (cpu_time()-c)*1.e-9,a
end
function paired!(io,ev,k,r,joint)
    other=event(ev.base,ev.idx,length(ev.days))
    for u in (ev,other)
        reset!(u)
        assign!(u.model,k,r)
    end
    for (d,data) in enumerate(ev.days)
        if isodd(d)
            a,x=one_day!(ev,data,reference_step!)
            b,y=one_day!(other,data,joint)
        else
            b,y=one_day!(other,data,joint)
            a,x=one_day!(ev,data,reference_step!)
        end
        @assert isequal(checkfields(ev.model),checkfields(other.model))
        println(io,join((ev.base.clock.iteration+d,a,b,x...,y...),","))
        flush(io)
    end
end
function paired_benchmark(es,k,r,joint)
    @assert Sys.islinux() && Threads.nthreads()==1
    open("paired.csv","w") do io
        println(io,"day,ref_cpu,new_cpu,ref_in,ref_land,ref_sub,ref_slope,ref_river,ref_balance,new_in,new_land,new_sub,new_slope,new_river,new_balance")
        for ev in es
            paired!(io,ev,k,r,joint)
        end
    end
end
