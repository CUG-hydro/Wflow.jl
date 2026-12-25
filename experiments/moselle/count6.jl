# For 0 <= x <= 2^32, q is within 1/2 of x/0.2 plus < 1e-5.
# A fused residual distinguishes exact multiples from round-up cases.
@inline function count6(x::Float64)
    0.0<=x<=0x1p32 || return Int(cld(x,0.2))
    q=round(x*5.0)
    return unsafe_trunc(Int,q)+(fma(-q,0.2,x)>0.)
end
