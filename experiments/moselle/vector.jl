const vlib=joinpath(@__DIR__,"vec.so")
const tables3=vcat([getindex.(collect(Base.Math.t_log_Float64),i) for i=1:2]...,
    [getindex.(Base.Math.table_unpack.(Int32.(0:255)),i) for i=1:2]...)
function solve3!(b)
    ccall((:solve,vlib),Cint,(Ptr{Store},Cint,Ptr{Float64}),b,length(b),tables3)
end
function test_vec()
    @assert sizeof(Store)==56 && length(tables3)==770
    @assert ccall((:available,vlib),Cint,())==1
    rng=MersenneTwister(42)
    b=[Store(i,rand(rng,1:150),rand(rng)*100+0.01,0.,rand(rng)*0.2,100.,rand(rng)*30+1) for i=1:40000]
    a=copy(b)
    solve3!(b)
    for i in eachindex(a)
        x=a[i]
        for j=1:x.n
            x=advance_store(x)
        end
        a[i]=x
    end
    @show count(x->x.n==0,b) count(a.!=b) maximum(abs(x.u-y.u) for (x,y) in zip(a,b))
    @assert a==b
end
test_vec()
