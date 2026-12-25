# Wflow 1.0.4 soil_process.jl / soil.jl. Process one layer at a time.
# Reorder long recurrences across cells without changing the order within each cell.
struct Store
    i::Int
    n::Int
    u::Float64
    f::Float64
    rate::Float64
    cap::Float64
    c::Float64
end
function advance_store(x)
    st=x.rate*min(W.pow(x.u/x.cap,x.c),1.0)
    a=min(st,x.u)
    Store(x.i,x.n-1,x.u-a,x.f+a,x.rate,x.cap,x.c)
end
function finish_store!(v,x,m)
    while x.n>0
        x=advance_store(x)
    end
    v.ustorelayerdepth[x.i]=Base.setindex(v.ustorelayerdepth[x.i],x.u,m)
    v.transfer[x.i]=x.f
end
function drain!(buf,v,m)
    n=length(buf)
    while n>=8
        # Run the shortest remaining sequence, then compact the list.
        steps=typemax(Int)
        @inbounds for j=1:n
            steps=min(steps,buf[j].n)
        end
        for _=1:steps
            @inbounds for j=1:n
                buf[j]=advance_store(buf[j])
            end
        end
        @inbounds for j=n:-1:1
            if buf[j].n==0
                finish_store!(v,buf[j],m)
                buf[j]=buf[n]
                n-=1
            end
        end
    end
    for j=1:n
        finish_store!(v,buf[j],m)
    end
    empty!(buf)
end
function soil_sweep!(model,buf)
    p=model.parameters;v=model.variables
    fill!(v.transfer,0.0)
    for m=1:maximum(v.n_unsatlayers)
        for i in eachindex(v.transfer)
            v.n_unsatlayers[i]<m && continue
            z=cumsum(v.ustorelayerthickness[i])[m]
            cap=v.ustorelayerthickness[i][m]*(p.theta_s[i]-p.theta_r[i])
            kv=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z,i,m)
            u=v.ustorelayerdepth[i][m]+(m==1 ? v.infiltsoilpath[i] : v.transfer[i])
            c=p.c[i][m]
            if u<=0.0
                v.transfer[i]=0.0
                v.ustorelayerdepth[i]=Base.setindex(v.ustorelayerdepth[i],0.0,m)
                continue
            end
            st=kv*min(W.pow(u/cap,c),1.0)
            f=min(st,max(0.0,u-cap))
            u-=f
            n=Int(cld(min(st-f,u),0.2))
            x=Store(i,n,u,f,n>0 ? kv/n : 0.0,cap,c)
            if n<8
                finish_store!(v,x,m)
            else
                push!(buf,x)
                length(buf)==64 && drain!(buf,v,m)
            end
        end
        drain!(buf,v,m)
    end
    nothing
end
