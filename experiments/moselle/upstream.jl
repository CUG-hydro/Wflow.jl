# Single downstream target. Preserve two downstream cells so LDD-derived
# lengths, widths and split fractions at the gauge remain unchanged.
function upstream(m,ir)
    a=m.domain.land.network
    v=m.domain.river.network.land_indices[ir]
    nodes=[v]; seen=falses(length(a.indices));seen[v]=true
    for k in nodes
        for p in W.inneighbors(a.graph,k)
            if !seen[p]
                push!(nodes,p); seen[p]=true
            end
        end
    end
    n=length(nodes)
    for _ in 1:2
        v=only(W.outneighbors(a.graph,v))
        push!(nodes,v)
    end
    mask=falses(a.modelsize)
    mask[a.indices[nodes]].=true
    src=joinpath(@__DIR__,"data","input","staticmaps-moselle.nc")
    dst=joinpath(dirname(src),"moselle_upstream.nc")
    cp(src,dst;force=true)
    W.NCDataset(dst,"a") do ds
        @assert issorted(ds["lon"][:])
        flip=!issorted(ds["lat"][:])
        raw=flip ? reverse(mask,dims=2) : mask
        for key in ("wflow_subcatch","wflow_river")
            data=ds[key][:,:]
            @assert size(data)==size(raw)
            if key=="wflow_subcatch"
                data[.!raw].=missing
            else
                data[.!raw].=0
            end
            ds[key][:,:]=data
        end
        x,y=Tuple(a.indices[v])
        ds["wflow_ldd"][x,flip ? size(raw,2)+1-y : y]=5
    end
    c=deepcopy(m.config)
    c.dir_output="data/local"
    c.output=W.OutputSection()
    c.state.path_output=nothing
    c.input.path_static=basename(dst)
    # Config for this setup is warm-started and fixed-step.
    @assert !c.model.kinematic_wave__adaptive_time_step_flag && !c.model.cold_start__flag
    reduced=W.Model(c)
    W.load_fixed_forcing!(reduced)
    @assert length(reduced.domain.land.network.indices)==n+2
    reduced
end
function mapping_indices(m,u)
    l=m.domain.land.network.reverse_indices[u.domain.land.network.indices]
    r=m.domain.river.network.reverse_indices[u.domain.river.network.indices]
    @assert all(>(0),l) && all(>(0),r)
    l,r
end
