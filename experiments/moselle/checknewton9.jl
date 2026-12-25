function probe9()
    rng=MersenneTwister(191)
    for j=1:10000
        q=rand(rng)*1000.
        c=10.0^(10*rand(rng)-6)
        dx=10.0 + rand(rng)*1000
        t=1.0/rand(rng,1:10)
        a=rand(rng)*1000.0 - (j%5==0 ? 1000. : 0.)
        @assert isequal(newton9(q,a,c,t,dx),W.kw_ssf_newton_raphson(q,a,c,t,dx))
    end
    println("10000 Newton checks passed")
end
probe9()
