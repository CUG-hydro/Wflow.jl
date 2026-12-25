# Static columns indexed by (cell,layer). The dynamic work arrays live for a block.
struct Layers78
    kv::Matrix{Float64}
    cap::Matrix{Float64}
    exponent::Matrix{Float64}
    active::Matrix{Int32}
    water::Matrix{Float64}
    used::Vector{Int}
end
function Layers78(model,block)
    checksoil6(model);checkrates6(model)
    p=model.land.soil.parameters
    n=length(p.c);L=length(p.c[1])
    @assert L==4 && n<typemax(Int32)
    kv=zeros(n,L);cap=zeros(n,L);c=zeros(n,L)
    for i=1:n
        z=cumsum(p.act_thickl[i])
        for l=1:p.nlayers[i]
            kv[i,l]=W.hydraulic_conductivity_at_depth(p.kv_profile,p.kvfrac,z[l],i,l)
            cap[i,l]=p.act_thickl[i][l]*(p.theta_s[i]-p.theta_r[i])
            c[i,l]=p.c[i][l]
        end
    end
    Layers78(kv,cap,c,zeros(Int32,block,L),zeros(block,L),zeros(Int,L))
end
# Two continuous solutions: respect the original Wflow post-excess rate
# or account for time spent draining above capacity (analytic_layer in analytic.jl).
@inline function matched78(s,kv,cap,c)
    b=c-1.0
    d=-s*expm1(-log1p(b*(kv/cap)*W.pow(s/cap,b))/b)
    return s-d,d
end
