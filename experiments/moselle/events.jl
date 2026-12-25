# Wflow 1.0.4, Moselle SBM. Cache the processed inputs, not predicted flows.
function inputs(m)
    a=m.land.atmospheric_forcing
    r=m.routing.river_flow.boundary_conditions.reservoir
    rb=isnothing(r) ? () : (r.boundary_conditions.precipitation,r.boundary_conditions.evaporation)
    (a.precipitation,a.potential_evaporation,a.temperature,m.land.vegetation_parameters.leaf_area_index,rb...)
end

function forcing(m,n)
    x=fork_model(m)
    map(1:n) do _
        W.advance!(x.clock)
        W.load_dynamic_input!(x)
        map(copy,inputs(x))
    end
end

# Collect matching mutable arrays once. Ignore immutable scalar metadata.
function buffers!(pairs,a,b)
    if a isa Array && isbitstype(eltype(a))
        push!(pairs,(a,b))
    elseif a isa Tuple || (parentmodule(typeof(a))===W && !isbitstype(typeof(a)))
        for k in 1:fieldcount(typeof(a))
            buffers!(pairs,getfield(a,k),getfield(b,k))
        end
    elseif a isa Array
        for k in eachindex(a)
            buffers!(pairs,a[k],b[k])
        end
    end
end
function event(m,idx,n)
    x=fork_model(m)
    pairs=Tuple{Array,Array}[]
    buffers!(pairs,(x.routing,x.land,x.mass_balance),(m.routing,m.land,m.mass_balance))
    (;base=m,model=x,pairs,idx,days=forcing(m,n))
end

function reset!(e)
    for (a,b) in e.pairs
        copyto!(a,b)
    end
    e.model.clock.time=e.base.clock.time
    e.model.clock.iteration=e.base.clock.iteration
    nothing
end

function candidate(e,soil=1.,river=1.)
    reset!(e)
    v=assign!(e.model,soil,river)
    target=inputs(v)
    q=map(e.days) do data
        W.advance!(v.clock)
        foreach(copyto!,target,data)
        W.storage_prev!(v,v.mass_balance)
        W.update!(v)
        W.compute_mass_balance!(v,v.mass_balance)
        v.routing.river_flow.variables.q_av[e.idx]
    end
    # model is reused on the next call; q belongs to the caller.
    (;q,model=v)
end
function checked(e,a,k,n,il,ir)
    GC.gc(false)
    t=@timed candidate(e,k,n)
    println("CACHED ",t.time," bytes=",t.bytes," jit=",t.compile_time)
    delta=errors(a,t.value,il,ir)
    @assert all(iszero,values(delta))
    t.time
end
