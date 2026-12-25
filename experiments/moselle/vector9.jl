function vector9!(model,idx)
    p=model.parameters;v=model.variables
    @assert 1<=first(idx)<=last(idx)<=length(v.transfer)
    ccall((:drain9,lib9),Cvoid,(Cint,Cint,Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid},Ptr{Int64},
        Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cdouble}),
        first(idx)-1,last(idx),v.ustorelayerdepth,v.transfer,v.ustorelayerthickness,
        v.n_unsatlayers,v.infiltsoilpath,p.theta_s,p.theta_r,p.c,p.kvfrac,p.kv_profile.kv_0,p.kv_profile.f)
end
function validate9(m)
    checksoil6(m);checkrates6(m)
    p=m.land.soil.parameters;v=m.land.soil.variables
    n=length(p.c)
    @assert n<typemax(Int32) && eltype(v.n_unsatlayers)==Int64
    for x in (v.ustorelayerdepth,v.ustorelayerthickness,p.c,p.kvfrac)
        @assert length(x)==n && x isa Vector && isbitstype(eltype(x)) && sizeof(eltype(x))==32 && eltype(eltype(x))==Float64
    end
    for x in (p.kv_profile.kv_0,p.kv_profile.f,p.theta_s,p.theta_r,v.infiltsoilpath,v.transfer)
        @assert x isa Vector{Float64} && length(x)==n
    end
    @assert length(v.n_unsatlayers)==n && all(1 .<=p.nlayers.<=4)
end
