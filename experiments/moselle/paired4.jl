function timed4!(m,t,data,step)
    target=inputs(m)
    c=cpu_time()
    a=@allocated step(m,t,data,target)
    (cpu_time()-c)*1.e-9,a
end
function group4(io,ev,k,r,steps,labels,rep)
    n=length(steps)
    models=[assign!(fork_model(ev.base),k,r) for _ in steps]
    fields=map(models) do v
        pairs=Tuple{Array,Array}[]
        orig=first(models)
        buffers!(pairs,(orig.routing,orig.land,orig.mass_balance),(v.routing,v.land,v.mass_balance))
        pairs
    end
    t=zeros(6,n);cp=zeros(n);mem=zeros(Int,n)
    for (d,data) in enumerate(ev.days)
        fill!(t,0.)
        for l=1:n
            j=mod1(l+d+rep,n)
            cp[j],mem[j]=timed4!(models[j],view(t,:,j),data,steps[j])
        end
        for j=1:n
            for (index,(a,b)) in enumerate(fields[j])
                isequal(a,b) || error("Mismatch: $(labels[j]) array $index on day $(ev.base.clock.iteration+d)")
            end
            println(io,join((rep,ev.base.clock.iteration+d,labels[j],cp[j],mem[j],t[:,j]...,models[j].routing.river_flow.variables.q_av[ev.idx],length(fields[j])),","))
        end
        flush(io)
    end
end
function paired4(es,warm,k,r,steps,labels,path;reps=2)
    group4(devnull,warm,k,r,steps,labels,0)
    open(path,"w") do io
        println(io,"rep,day,method,cpu,bytes,input,land,sub,slope,river,balance,Q,fields")
        for rep=1:reps,ev in (isodd(rep) ? es : reverse(es))
            group4(io,ev,k,r,steps,labels,rep)
        end
    end
end
