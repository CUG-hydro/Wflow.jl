const tilelib=joinpath(@__DIR__,"tile.so")
struct Tiles
    data::Matrix{Float64}
    counts::Vector{Int}
end
Tiles()=Tiles(zeros(56,128),zeros(Int,128))
@inline function drain4!(w,v,m,b,n)
    a=w.data
    good=n==8 && GC.@preserve a ccall((:tile,tilelib),Cint,(Ptr{Float64},Ptr{Float64}),pointer(a,1+56*(b-1)),tables3)==0
    @inbounds for j=1:n
        i=reinterpret(Int,a[j,b])
        if good
            v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],a[j+16,b],m)
            v.transfer[i]=a[j+24,b]
        else
            finish_store!(v,Store(i,reinterpret(Int,a[8+j,b]),a[j+16,b],a[j+24,b],a[j+32,b],a[j+40,b],a[j+48,b]),m)
        end
    end
    w.counts[b]=0
end
function soil_sweep!(model,w::Tiles)
    p=model.parameters;v=model.variables
    a=w.data
    fill!(v.transfer,0.)
    maxm=maximum(v.n_unsatlayers)
    for m in 1:maxm
        @inbounds for i in eachindex(v.transfer)
            v.n_unsatlayers[i]<m && continue
            thick=v.ustorelayerthickness[i]
            z=cumsum(thick)[m]
            cap=thick[m]*(p.theta_s[i]-p.theta_r[i])
            kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z,i,m)
            u=v.ustorelayerdepth[i][m]+(m==1 ? v.infiltsoilpath[i] : v.transfer[i])
            c=p.c[i][m]
            if u<=0.
                v.transfer[i]=0.
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],0.,m)
                continue
            end
            st=kv*min(W.pow(u/cap,c),1.)
            f=min(st,max(0.,u-cap))
            u-=f
            n=Int(cld(min(st-f,u),0.2))
            if n<8
                finish_store!(v,Store(i,n,u,f,n>0 ? kv/n : 0.,cap,c),m)
            else
                e=63-leading_zeros(n);b=min(128,4*e+(n>>(e-2)))
                j=(w.counts[b]+=1)
                a[j,b]=reinterpret(Float64,i);a[8+j,b]=reinterpret(Float64,n)
                a[16+j,b]=u;a[24+j,b]=f;a[32+j,b]=kv/n;a[40+j,b]=cap;a[48+j,b]=c
                j==8 && drain4!(w,v,m,b,8)
            end
        end
        for b in eachindex(w.counts)
            w.counts[b]==0 || drain4!(w,v,m,b,w.counts[b])
        end
    end
    nothing
end
