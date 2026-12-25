function assign!(v,ratios,rough)
    s=v.routing.subsurface_flow
    @assert s.parameters.kh_profile isa W.KhExponential
    s.parameters.khfrac .*= ratios
    s.parameters.kh_profile.kh_0 .*= ratios
    s.variables.ssfmax .*= ratios
    v.routing.river_flow.parameters.mannings_n .*= rough
    return v
end
function replay(m,i,n,ratios=1.,rough=1.)
    v=assign!(fork_model(m),ratios,rough)
    q=Vector{Float64}(undef,n)
    for j=1:n
        W.run_timestep!(v;write_model_output=false)
        q[j]=v.routing.river_flow.variables.q_av[i]
    end
    (q=q,model=v)
end
function timed(m,i,n,ratios=1.,rough=1.)
    GC.gc(false)
    b=@timed replay(m,i,n,ratios,rough)
    println("BENCH cells=",length(m.domain.land.network.indices)," start=",m.clock.iteration+1," n=",n," t=",b.time," bytes=",b.bytes," jit=",b.compile_time," peak=",maximum(b.value.q))
    flush(stdout)
    b.value
end
function errors(a,b,il,ir)
    x=a.model; y=b.model
    r1=x.routing;r2=y.routing
    e=length(il)-2
    j=il[1:e]
    # Land nodes follow Cartesian order, not topological order. Remove halo explicitly.
    tg=y.domain.river.network.land_indices[site(y)]
    lnet=y.domain.land.network
    h1=only(W.outneighbors(lnet.graph,tg)); h2=only(W.outneighbors(lnet.graph,h1))
    jl=setdiff(eachindex(il),[h1,h2]); j=il[jl]
    jr=findall(k->k ∉ (h1,h2),y.domain.river.network.land_indices)
    delta=(gauge=maximum(abs.(a.q.-b.q)),
      river=maximum(abs.(r1.river_flow.variables.q_av[ir[jr]].-r2.river_flow.variables.q_av[jr])),
      land=maximum(abs.(r1.overland_flow.variables.q[j].-r2.overland_flow.variables.q[jl])),
      ssf=maximum(abs.(r1.subsurface_flow.variables.ssf[j].-r2.subsurface_flow.variables.ssf[jl])),
      sat=maximum(abs.(x.land.soil.variables.satwaterdepth[j].-y.land.soil.variables.satwaterdepth[jl])),
      unsat=maximum(z->maximum(abs,z),x.land.soil.variables.ustorelayerdepth[j].-y.land.soil.variables.ustorelayerdepth[jl]))
    println("ERRORS ",delta); flush(stdout)
    delta
end
