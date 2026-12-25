function randomtest9(m)
    rng=MersenneTwister(832)
    src=fork_model(m).land.soil
    v=src.variables;p=src.parameters
    idx=3:50001
    before=copy(v.ustorelayerdepth)
    for i in idx
        n=rand(rng,0:4)
        v.n_unsatlayers[i]=n
        v.infiltsoilpath[i]=rand(rng)*20
        v.ustorelayerthickness[i]=map(x->rand(rng)*500+1,p.c[i])
        v.ustorelayerdepth[i]=map(x->rand(rng)*250,p.c[i])
        p.c[i]=map(x->rand(rng)*7+7.5,p.c[i])
        p.kvfrac[i]=map(x->rand(rng),p.c[i])
    end
    ref=deepcopy(src)
    before=copy(v.ustorelayerdepth)
    vector9!(src,idx)
    @assert isequal(before[1:2],v.ustorelayerdepth[1:2]) && isequal(before[50002:end],v.ustorelayerdepth[50002:end])
    md=mf=mass=0.
    for i in idx
        z=cumsum(v.ustorelayerthickness[i])
        f=0.;u=ref.variables.ustorelayerdepth[i]
        n=v.n_unsatlayers[i]
        for l in 1:n
            s=u[l]+(l==1 ? v.infiltsoilpath[i] : f)
            cap=v.ustorelayerthickness[i][l]*(p.theta_s[i]-p.theta_r[i])
            kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z[l],i,l)
            e=min(kv,max(0.,s-cap));a=s-e
            y,d=kv>e && a>0. ? matched78(a,kv,cap,p.c[i][l]) : (a,0.)
            f=e+d
            md=max(md,abs(y-v.ustorelayerdepth[i][l]))
        end
        @assert all(isequal(v.ustorelayerdepth[i][l],u[l]) for l=n+1:4)
        mf=max(mf,abs(f-v.transfer[i]))
        mass=max(mass,abs(sum(u)+(n>0 ? v.infiltsoilpath[i] : 0.)-sum(v.ustorelayerdepth[i])-v.transfer[i]))
    end
    @assert max(md,mf,mass)<1e-9
    write("numeric9.csv","cells,max_layer_mm,max_flux_mm,max_balance_mm\n$(length(idx)),$md,$mf,$mass\n")
end
randomtest9(m)
