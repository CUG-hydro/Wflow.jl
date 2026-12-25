function soilerr78(x,y)
    a=x.land.soil.variables;b=y.land.soil.variables
    su=ss=0.;mu=ms=0.
    @inbounds for i in eachindex(a.satwaterdepth)
        u=abs(a.ustoredepth[i]-b.ustoredepth[i])
        s=abs(a.satwaterdepth[i]-b.satwaterdepth[i])
        su+=u;ss+=s;mu=max(mu,u);ms=max(ms,s)
    end
    n=length(a.satwaterdepth)
    @assert isfinite(su+ss)
    su/n,ss/n,mu,ms
end
function simulate78(io,ev,k,r,steps,labels,rep)
    n=length(steps)
    models=[assign!(fork_model(ev.base),k,r) for _ in steps]
    t=zeros(6,n);cp=zeros(n);mem=zeros(Int,n)
    for (d,data) in enumerate(ev.days)
        fill!(t,0.)
        for l=1:n
            j=mod1(l+d+rep,n)
            cp[j],mem[j]=timed4!(models[j],view(t,:,j),data,steps[j])
        end
        for j=1:n
            q=models[j].routing.river_flow.variables.q_av[ev.idx]
            @assert isfinite(q)
            println(io,join((rep,ev.base.clock.iteration+d,labels[j],cp[j],mem[j],t[:,j]...,q,soilerr78(models[1],models[j])...),","))
        end
        flush(io)
    end
end
function trials78(es,warm,k,r,steps,labels,file;reps=1)
    simulate78(devnull,warm,k,r,steps,labels,0)
    open(file,"w") do io
        println(io,"rep,day,method,cpu,bytes,input,land,sub,slope,river,balance,Q,mean_abs_unsat,mean_abs_sat,max_unsat,max_sat")
        for rep=1:reps,ev in (isodd(rep) ? es : reverse(es))
            simulate78(io,ev,k,r,steps,labels,rep)
        end
    end
end
