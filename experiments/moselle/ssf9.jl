# Adapted from Wflow 1.0.4 routing_process.jl (see Wflow-LICENSE.txt).
function newton9(ssf, constant_term, celerity, dt, dx)
    epsilon = 1.0e-12
    max_iters = 3000
    count = 0
    while true
        f = (dt / dx) * ssf + (1.0 / celerity) * ssf - constant_term
        df = (dt / dx) + 1.0 / celerity
        prev=ssf
        ssf -= (f / df)
        if isnan(ssf)
            ssf = 0.0
        end
        ssf = max(ssf, 1.0e-30)
        if isequal(prev,ssf) || (abs(f) <= epsilon) || (count >= max_iters)
            break
        end
        count += 1
    end
    return ssf
end
function wave9(
    ssfin,
    ssf_prev,
    zi_prev,
    r,
    slope,
    theta_e,
    d,
    dt,
    dx,
    dw,
    ssfmax,
    kh_profile::W.KhExponential,
    i,
)
    if ssfin + ssf_prev ≈ 0.0 && r <= 0.0
        return 0.0, d, 0.0
    else
        # initial estimate
        ssf = (ssf_prev + ssfin) / 2.0
        # newton-raphson
        celerity = W.ssf_celerity(zi_prev, slope, theta_e, kh_profile, i)
        constant_term = (dt / dx) * ssfin + (1.0 / celerity) * ssf_prev + r * dt
        ssf = newton9(ssf, constant_term, celerity, dt, dx)

        # constrain maximum lateral subsurface flow rate ssf
        ssf = min(ssf, (ssfmax * dw))
        # estimate water table depth zi, exfiltration rate and constrain zi and
        # lower boundary ssf
        zi = zi_prev - (ssfin * dt + r * dt * dx - ssf * dt) / (dw * dx) / theta_e
        if zi > d
            ssf_excess = (dw * dx) * theta_e * (zi - d) / dt
            ssf = max(ssf - ssf_excess, 1.0e-30)
        end
        exfilt = min(zi, 0.0) * -theta_e
        zi = clamp(zi, 0.0, d)

        # constrain water table depth change to 0.1 m per (sub) timestep based on first `zi`
        # computation
        max_delta_zi = 0.1
        its = count6(2.0*abs(max(zi, 0.0) - zi_prev))
        if its > 1
            dt_s = dt / its
            ssf_sum = 0.0
            exfilt_sum = 0.0
            for _ in 1:its
                celerity = W.ssf_celerity(zi_prev, slope, theta_e, kh_profile, i)
                constant_term = (dt_s / dx) * ssfin + (1.0 / celerity) * ssf_prev + r * dt_s
                ssf = newton9(ssf_prev, constant_term, celerity, dt_s, dx)
                # constrain maximum lateral subsurface flow rate ssf
                ssf = min(ssf, (ssfmax * dw))
                # estimate water table depth zi, exfiltration rate and constrain zi and
                # lower boundary ssf
                zi =
                    zi_prev -
                    (ssfin * dt_s + r * dt_s * dx - ssf * dt_s) / (dw * dx) / theta_e
                if zi > d
                    ssf_excess = (dw * dx) * theta_e * (zi - d) / dt_s
                    ssf = max(ssf - ssf_excess, 1.0e-30)
                end
                exfilt_sum += min(zi, 0.0) * -theta_e
                zi = clamp(zi, 0.0, d)
                ssf_sum += ssf
                ssf_prev = ssf
                zi_prev = zi
            end
            ssf = ssf_sum / its
            exfilt = exfilt_sum
        end

        return ssf, zi, exfilt
    end
end
function ssf9!(model,domain,dt,buf,mode)
    (;flow_length,flow_width,area,flow_fraction_to_river,slope)=domain.parameters
    (;recharge)=model.boundary_conditions
    (;ssfin,ssf,ssfmax,to_river,zi,exfiltwater,storage)=model.variables
    (;theta_s,theta_r,soilthickness,kh_profile)=model.parameters
    @assert kh_profile isa W.KhExponential
    @inbounds for (n,v) in enumerate(domain.network.order)
        feed=0.;divert=0.
        for e in buf.snowptr[n]:buf.snowptr[n+1]-1
            i=buf.snowidx[e];s=ssf[i];frac=flow_fraction_to_river[i]
            feed+=s*(1.0-frac)
            divert+=s*frac
        end
        ssfin[v]=feed;to_river[v]=divert
        theta=theta_s[v]-theta_r[v]
        inputs=(feed,ssf[v],zi[v],recharge[v],slope[v],theta,soilthickness[v],dt,flow_length[v],flow_width[v],ssfmax[v],kh_profile,v)
        ssf[v],zi[v],exfiltwater[v]=mode==1 ? W.kinematic_wave_ssf(inputs...) : wave9(inputs...)
        storage[v]=theta*(soilthickness[v]-zi[v])*area[v]
    end
end
