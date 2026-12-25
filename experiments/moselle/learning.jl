using Random
const windows=[34:51,55:72,146:163]
function features(m)
    # Normalize before selecting upstream indices. Otherwise the fitted
    # transfer function itself would change.
    p=m.routing.subsurface_flow.parameters
    z(v)=clamp.((v.-mean(v))./std(v),-3,3)
    hcat(z(log.(m.domain.land.parameters.slope)),z(p.soilthickness),z(p.theta_s-p.theta_r))'
end
function ratio(w,x)
    h=tanh.(reshape(w[1:12],4,3)*x .+ w[13:16])
    a=vec(w[17:20]'*h).+w[21]
    exp.(log(2).*tanh.(a))
end
function optimize(events,x,filename;start=nothing,seed=42)
    rng=MersenneTwister(seed)
    w=[randn(rng,12)*0.4; zeros(9)]
    if !isnothing(start)
        w.=start
    end
    o=parse.(Float64,readlines("qobs.txt"))
    a=zeros(21);b=zeros(21)
    k=0
    open(filename,"w") do io
        println(io,"chunk,plus,minus,seconds")
        for j in randperm(rng,3)
            g=zeros(21)
            y=o[windows[j]]
            function loss(v)
                q=candidate(events[j],ratio(v,x)).q
                mean(abs2,q-y)/mean(abs2,y)
            end
            for _ in 1:2
                delta=rand(rng,[-1.,1.],21)
                sec=@elapsed begin
                    lp=loss(w+0.08delta)
                    lm=loss(w-0.08delta)
                end
                println(io,join((j,lp,lm,sec),","));flush(io)
                g .+= (lp-lm)/0.32 .*delta
            end
            k+=1
            a .= 0.9a + 0.1g
            b .= 0.999b + 0.001g.^2
            w .-= 0.05 .* (a./(1-0.9^k)) ./ (sqrt.(b./(1-0.999^k)).+1e-8)
            println("update ",k);flush(stdout)
        end
    end
    w
end
function checkfit(w,name)
    ref=parse.(Float64,readlines("land_weights.txt"))
    err=maximum(abs.(w.-ref))
    loadloss(p)=reduce(vcat,[parse.(Float64,split(s,',')[2:3]) for s in readlines(p)[2:end]])
    errL=maximum(abs.(loadloss("land_history.csv").-loadloss(name)))
    println("max_delta_weight=",err," max_delta_loss=",errL)
    @assert err<1e-9 && errL<1e-10
end
