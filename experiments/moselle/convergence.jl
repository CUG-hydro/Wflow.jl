# Reproduce Wflow's scalar iteration, and separately debit the time spent above capacity.
function integrate_val(u,K,C,c,delta,limited)
    u<=0 && return 0.,0.
    st=K*min(W.pow(u/C,c),1.)
    f=min(st,max(0.,u-C))
    s=u-f
    n=Int(cld(min(st-f,s),delta))
    rate=limited ? K-f : K
    for _ in 1:n
        t=min((rate/n)*min(W.pow(s/C,c),1.),s)
        s-=t; f+=t
    end
    return s,f
end
function methods_val(u,K,C,c)
    e=min(K,max(0.,u-C))
    s=u-e
    matched=K>e && s>0. ? e+matched78(s,K,C,c)[2] : e
    limited=analytic_layer(u,K,C,c)[2]
    return matched,limited
end
function convergence_val()
    open("convergence.csv","w") do out
        println(out,"day,cell,layer,group,matched,limited,d200,d100,d050,d010,d001,l200,l100,l050,l010,l001,max_balance")
        for row in readlines("layers.csv")[2:end]
            d,i,l,u,K,C,c,q=parse.(Float64,split(row,','))
            group=u<=C ? "below" : u-C<K ? "cross" : "above"
            a,b=methods_val(u,K,C,c)
            @assert isapprox(q,integrate_val(u,K,C,c,.2,false)[2];atol=1e-12,rtol=1e-13)
            flows=Float64[];err=0.
            for lim in (false,true),step in (.2,.1,.05,.01,.001)
                if lim && group!="cross"
                    push!(flows,flows[length(flows)-4])
                    continue
                end
                s,f=integrate_val(u,K,C,c,step,lim)
                @assert s>=0 && f>=0
                err=max(err,abs(u-(s+f)))
                push!(flows,f)
            end
            println(out,join((Int(d),Int(i),Int(l),group,a,b,flows...,err),","))
        end
    end
end
convergence_val()
