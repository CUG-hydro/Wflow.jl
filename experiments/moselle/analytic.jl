# Experimental variant. Hold conductivity and capacity fixed over one forcing step.
function analytic_layer(u,kv,cap,c)
    u<=0.0 && return 0.,0.
    cap<=0.0 && return W.unsatzone_flow_layer(u,kv,cap,c)
    excess=min(kv,max(0.,u-cap))
    s=u-excess
    rem=kv-excess
    (s<=0. || rem<=0.) && return s,excess
    c<1.0 && return W.unsatzone_flow_layer(u,kv,cap,c)
    b=c-1.
    z=rem/cap
    logratio=b==0.0 ? -z : -log1p(b*z*W.pow(s/cap,b))/b
    drain=-s*expm1(logratio)
    s-drain,excess+drain
end
function soil_sweep!(model,::Nothing)
    v=model.variables;p=model.parameters
    for i in eachindex(v.transfer)
        z=cumsum(v.ustorelayerthickness[i])
        flux=0.
        for l=1:v.n_unsatlayers[i]
            cap=v.ustorelayerthickness[i][l]*(p.theta_s[i]-p.theta_r[i])
            kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z[l],i,l)
            u=v.ustorelayerdepth[i][l]+(l==1 ? v.infiltsoilpath[i] : flux)
            u,flux=analytic_layer(u,kv,cap,p.c[i][l])
            v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],u,l)
        end
        v.transfer[i]=flux
    end
    nothing
end
