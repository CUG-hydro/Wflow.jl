# Equation d*q + a*q^(3/5) = C. Return (q, q^(3/5)).
# Binary exponent estimate only initializes the iteration; never use as result.
@inline function seedroot(z::Float64,invn)
    bias=Int64(0x3ff0000000000000)
    reinterpret(Float64,bias+trunc(Int64,(reinterpret(Int64,z)-bias)*invn))
end
@noinline function original_pair(qin,q,lat,a,b,dt,dx)
    z=W.kinematic_wave(qin,q,lat,a,b,dt,dx)
    z,W.pow(z,b)
end
@inline function wave2(qin,q,lat,a,b,dt,dx,xp)
    qin+q+lat == 0.0 && return (0.,0.)
    d=dt/dx
    c=d*qin+a*xp+dt*lat
    if !(b==0.6 && a>0 && d>0 && 1e-40<c<1e40 && 1e-50<a<1e50 && 1e-50<d<1e50)
        return original_pair(qin,q,lat,a,b,dt,dx)
    end
    x=min(seedroot(c/d,0.2),seedroot(c/a,1/3))
    # Halley for d*x^5+a*x^3-c, with derivatives scaled by x.
    for it=1:5
        xx=x*x
        v=x*xx
        u=v*xx
        p=d*u
        t=a*v
        f=(p+t)-c
        if abs(f)<=1.8e-15*c && u>=1e-30
            return u,v
        end
        h=5p+3t
        x*=1.0-f*h/(h*h-f*(10p+3t))
    end
    original_pair(qin,q,lat,a,b,dt,dx)
end
