"""
Return kinematic wave `celerity` of lateral subsurface flow based on hydraulic conductivity
profile `KhExponential`
"""
function ssf_celerity(
        water_table_depth,
        slope,
        specific_yield,
        kh_profile::KhExponential,
        i,
    )
    (; kh_0, hydraulic_conductivity_scale_parameter) = kh_profile
    celerity =
        (
        kh_0[i] *
            exp(-hydraulic_conductivity_scale_parameter[i] * water_table_depth) *
            slope
    ) / specific_yield
    return celerity
end

"""
Return kinematic wave `celerity` of lateral subsurface flow based on hydraulic conductivity
profile `KhExponentialConstant`
"""
function ssf_celerity(
        water_table_depth,
        slope,
        specific_yield,
        kh_profile::KhExponentialConstant,
        i,
    )
    (; z_exp) = kh_profile
    (; kh_0, hydraulic_conductivity_scale_parameter) = kh_profile.exponential
    z = water_table_depth < z_exp[i] ? water_table_depth : z_exp[i]
    celerity =
        (kh_0[i] * exp(-hydraulic_conductivity_scale_parameter[i] * z) * slope) /
        specific_yield
    return celerity
end

"""
Return kinematic wave `celerity` of lateral subsurface flow based on hydraulic conductivity
profile `KhLayered`
"""
function ssf_celerity(water_table_depth, slope, specific_yield, kh_profile::KhLayered, i)
    (; kh) = kh_profile
    celerity = (slope * kh[i]) / specific_yield
    return celerity
end

@inline function ssf_newton_step(q, dt_dx, celerity_inv, df, constant_term)
    f = dt_dx * q + celerity_inv * q - constant_term
    trial = q - f / df
    # A NaN trial also falls back to the minimum flow.
    return ifelse(trial > KIN_WAVE_MIN_FLOW, trial, KIN_WAVE_MIN_FLOW), f
end

"""
Return kinematic wave subsurface flow `q` for a single cell and timestep using the Newton-
Raphson method.
"""
function kw_ssf_newton_raphson(q, constant_term, celerity, dt, dx)
    epsilon = 1.0e-12
    max_iters = 3000
    dt_dx = dt / dx
    celerity_inv = inv(celerity)
    df = dt_dx + celerity_inv
    # Start the cycle check only after both previous values exist.
    older = q
    previous, f0 = ssf_newton_step(q, dt_dx, celerity_inv, df, constant_term)
    if abs(f0) <= epsilon || q == previous
        return previous
    end
    for count in 1:max_iters
        q, f = ssf_newton_step(previous, dt_dx, celerity_inv, df, constant_term)
        if q == previous || abs(f) <= epsilon
            return q
        end
        if q == older
            # A two-cycle repeats both residuals until the iteration limit.
            return iseven(max_iters - count) ? q : previous
        end
        older = previous
        previous = q
    end
    return q
end

# Rounding to 12 significant digits can change ceil only near an integer.
# Keep the original decimal rounding at boundaries and for extreme inputs.
@inline function ssf_substeps(change)
    ratio = change / 0.1
    if 1.0e-12 <= ratio < 1.0e9
        lower = floor(ratio)
        if ratio - lower > 1.0e-11 * ratio
            return Int(lower) + 1
        end
    end
    return Int(ceil(round(ratio; sigdigits = 12)))
end

"""
    kinematic_wave_ssf(q_in, q_prev, zi_prev, q_net_bnds, slope, sy, d, dt, dx, dw, q_max, kh_profile, soil, i)

Kinematic wave for lateral subsurface flow for a single cell and timestep. The hydraulic
conductivity profile `kh_profile` is either `KhExponential` or `KhExponentialConstant`.

Returns lateral subsurface flow `q`, water table depth `water_table_depth`, exfiltration rate `exfilt` and
net flux `net_flux`.
"""
function kinematic_wave_ssf(
        q_in,
        q_prev,
        zi_prev,
        q_net_bnds,
        slope,
        sy,
        d,
        dt,
        dx,
        dw,
        q_max,
        kh_profile::Union{KhExponential, KhExponentialConstant},
        soil::SbmSoilModel,
        i,
    )
    if iszero(q_in + q_prev) && q_net_bnds <= 0.0
        return 0.0, d, 0.0, 0.0
    else
        # initial estimate
        q = (q_prev + q_in) / 2.0
        # newton-raphson
        celerity = ssf_celerity(zi_prev, slope, sy, kh_profile, i)
        constant_term = (dt / dx) * (q_in + q_net_bnds) + q_prev / celerity
        q = @inline kw_ssf_newton_raphson(q, constant_term, celerity, dt, dx)

        # constrain maximum lateral subsurface flow rate q
        q = min(q, (q_max * dw))
        # estimate water table depth zi, exfiltration rate and constrain zi and
        # lower boundary q
        net_flux = (q_in + q_net_bnds - q) / (dw * dx)
        dh, exfilt = @inline water_table_change(soil, net_flux, sy, i, dt)
        water_table_depth = zi_prev - dh
        if water_table_depth > d
            q_excess = (dw * dx) * sy * (water_table_depth - d) / dt
            q = max(q - q_excess, KIN_WAVE_MIN_FLOW)
        end
        water_table_depth = clamp(water_table_depth, 0.0, d)
        # constrain water table depth change to 0.1 m per (sub) timestep based on first `zi`
        # computation
        change = abs(water_table_depth - zi_prev)
        its = change <= 0.1 ? 1 : ssf_substeps(change)
        if its > 1
            dt_s = dt / its
            q_sum = 0.0
            exfilt_sum = 0.0
            net_flux_sum = 0.0
            zi_start = zi_prev
            for substep in 1:its
                if substep != 1
                    celerity = ssf_celerity(zi_prev, slope, sy, kh_profile, i)
                end
                constant_term =
                    (dt_s / dx) * q_in + q_prev / celerity + q_net_bnds * (dt_s / dx)
                q = kw_ssf_newton_raphson(q_prev, constant_term, celerity, dt_s, dx)
                # constrain maximum lateral subsurface flow rate q
                q = min(q, (q_max * dw))
                # estimate water table depth zi, exfiltration rate and constrain zi and
                # lower boundary q
                net_flux = (q_in + q_net_bnds - q) / (dw * dx)
                dh, exfilt = water_table_change(soil, net_flux, sy, i, dt_s)
                water_table_depth = zi_prev - dh
                if water_table_depth > d
                    q_excess = (dw * dx) * sy * (water_table_depth - d) / dt_s
                    q = max(q - q_excess, KIN_WAVE_MIN_FLOW)
                end
                water_table_depth = clamp(water_table_depth, 0.0, d)
                update_ustorelayerdepth!(soil, zi_prev, water_table_depth, i)
                exfilt_sum += exfilt
                net_flux_sum += net_flux
                q_sum += q
                q_prev = q
                zi_prev = water_table_depth
            end
            q = q_sum / its
            exfilt = exfilt_sum / its
            net_flux = net_flux_sum / its
            dh = zi_start - water_table_depth
        else
            @inline update_ustorelayerdepth!(soil, zi_prev, water_table_depth, i)
        end
        return q, water_table_depth, exfilt, net_flux
    end
end

"""
    kinematic_wave_ssf(q_in, q_prev, zi_prev, q_net_bnds, slope, sy, d, dt, dx, dw, q_max, kh_profile, soil, i)

Kinematic wave for lateral subsurface flow for a single cell and timestep with a `KhLayered`
conductivity profile, using (average) hydraulic conductivity `kh`.

Return lateral subsurface flow `q`, water table depth `water_table_depth`, exfiltration rate `exfilt` and
net flux `net_flux`.
"""
function kinematic_wave_ssf(
        q_in,
        q_prev,
        zi_prev,
        q_net_bnds,
        slope,
        sy,
        d,
        dt,
        dx,
        dw,
        q_max,
        kh_profile::KhLayered,
        soil::SbmSoilModel,
        i,
    )
    if q_in + q_prev ≈ 0.0 && q_net_bnds <= 0.0
        return 0.0, d, 0.0, 0.0
    else
        # initial estimate
        q_ini = (q_prev + q_in) / 2.0
        # newton-raphson
        celerity = ssf_celerity(zi_prev, slope, sy, kh_profile, i)
        constant_term = (dt / dx) * (q_in + q_net_bnds) + q_prev / celerity
        q = kw_ssf_newton_raphson(q_ini, constant_term, celerity, dt, dx)
        # constrain maximum lateral subsurface flow rate q
        q = min(q, (q_max * dw))

        # estimate water table depth zi, exfiltration rate and constrain zi and lower
        # boundary q
        net_flux = (q_in + q_net_bnds - q) / (dw * dx)
        dh, exfilt = water_table_change(soil, net_flux, sy, i, dt)
        water_table_depth = zi_prev - dh
        sy_d = dh > 0.0 ? (net_flux - exfilt) * dt / dh : sy
        if water_table_depth > d
            q_excess = (dw * dx) * sy_d * (water_table_depth - d) / dt
            q = max(q - q_excess, KIN_WAVE_MIN_FLOW)
        end
        water_table_depth = clamp(water_table_depth, 0.0, d)

        # update unsaturated zone
        update_ustorelayerdepth!(soil, zi_prev, water_table_depth, i)

        return q, water_table_depth, exfilt, net_flux
    end
end
