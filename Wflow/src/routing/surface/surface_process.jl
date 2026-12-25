const TAN80 = 5.67

"""
    lateral_snow_transport!(snow, domain, dt)

Lateral snow transport. Transports snow downhill. Mutates `snow_storage` and `snow_water` of
a `snow` model.
"""
function lateral_snow_transport!(snow::AbstractSnowModel, domain::DomainLand, dt::Float64)
    (; snow_storage, snow_water, snow_in, snow_out) = snow.variables
    (; slope) = domain.parameters
    snow_storage_max = 10.0
    snowflux_frac = @. min(0.5, slope / TAN80) * min(1.0, snow_storage / snow_storage_max)
    maxflux = snowflux_frac .* snow_storage / dt
    snow_out .= accucapacityflux(snow_storage, domain.network, maxflux, dt)
    snow_out .+=
        accucapacityflux(snow_water, domain.network, snow_water .* snowflux_frac / dt, dt)
    flux_in!(snow_in, snow_out, domain.network)
    return nothing
end

lateral_snow_transport!(snow::NoSnowModel, domain::DomainLand, dt::Float64) = nothing

"Kinematic wave surface flow rate for a single cell and timestep"
function kinematic_wave(q_in, q_prev, q_lat, alpha, dt, dx)
    if iszero(q_in + q_prev + q_lat)
        return 0.0, 0.0
    else
        dt_dx = dt / dx
        # constant_term = (dt/dx)*q_in + alpha*q_prev³ᐟ⁵) + dt*q_lat
        u_prev = q_prev > 0.0 ? pow(q_prev, 0.2) : 0.0

        constant_term = dt_dx * q_in + alpha * u_prev * u_prev * u_prev + dt * q_lat

        # Initial estimate: use u_prev as starting point (cheap, no pow calls)
        # Since q changes smoothly between timesteps, u_prev is already close to the root.
        # For the case q_prev == 0, use C/alpha as a rough estimate for u^3, so u ≈ cbrt(C/alpha)
        u = if u_prev > 0.0
            u_prev
        else
            cbrt(constant_term / alpha)
        end

        # Newton iterations on f(u) = dt_dx * u^5 + alpha * u^3 - C = 0
        # f'(u)  = 5*dt_dx * u^4 + 3*alpha * u^2
        max_iters = 3000
        epsilon = 1.0e-12

        const_1 = 5.0 * dt_dx
        const_2 = 3.0 * alpha

        for _ in 1:max_iters
            u2 = u * u
            u3 = u2 * u
            f_u = u3 * (dt_dx * u2 + alpha) - constant_term
            if (abs(f_u) <= epsilon)
                break
            end
            df_u = u2 * (const_1 * u2 + const_2)
            previous = u
            u -= f_u / df_u
            if isnan(u) || u <= 0.0
                u = KIN_WAVE_MIN_FLOW_QROOT
            end
            # Once rounding or the lower bound fixes u, more iterations cannot change it.
            if u == previous
                break
            end
        end
        u = max(u, KIN_WAVE_MIN_FLOW_QROOT)
        u3 = u * u * u
        crossarea = alpha * u3
        q = u3 * u * u
        return q, crossarea
    end
end

# Approximate roots of positive normal Float64 values by scaling the biased exponent
# and mantissa together. Only used to seed Halley iteration, never as a solution.
@inline function wave_root_seed(value::Float64, reciprocal_degree::Float64)
    bias = reinterpret(Int64, 1.0)
    offset = reinterpret(Int64, value) - bias
    return reinterpret(Float64, bias + trunc(Int64, offset * reciprocal_degree))
end

"""
    kinematic_wave_halley(q_in, q_prev, q_lat, alpha, dt, dx)

Solve the same cell balance as `kinematic_wave` for discharge [m³ s⁻¹] and cross
section [m²]. Use the original solver for small or nonpositive right-hand sides,
inputs outside the safe seed range, or an unresolved residual after five iterations.
"""
function kinematic_wave_halley(q_in, q_prev, q_lat, alpha, dt, dx)
    if iszero(q_in + q_prev + q_lat)
        return 0.0, 0.0
    end
    dt_dx = dt / dx
    u_prev = q_prev > 0.0 ? pow(q_prev, 0.2) : 0.0
    constant_term = dt_dx * q_in + alpha * u_prev * u_prev * u_prev + dt * q_lat
    if !(constant_term isa Float64 && dt_dx isa Float64 && alpha isa Float64 &&
            1.0e-12 < constant_term < 1.0e40 && 1.0e-50 < dt_dx < 1.0e50 &&
            1.0e-50 < alpha < 1.0e50 && dt > 0.0 && q_prev >= 0.0 && q_in >= 0.0)
        return kinematic_wave(q_in, q_prev, q_lat, alpha, dt, dx)
    end

    # Each monomial alone gives an upper bound on the positive root u = q^(1/5).
    u = min(
        wave_root_seed(constant_term / dt_dx, 0.2),
        wave_root_seed(constant_term / alpha, 1.0 / 3.0),
    )
    for _ in 1:5
        u3 = u * u * u
        q = u3 * u * u
        transport = dt_dx * q
        crossarea = alpha * u3
        residual = transport + crossarea - constant_term
        if abs(residual) <= 8 * eps(Float64) * constant_term
            if q >= KIN_WAVE_MIN_FLOW
                return q, crossarea
            end
            break
        end
        # Halley update scaled by u, using u f′(u) and u² f″(u) / 2.
        slope = 5 * transport + 3 * crossarea
        curvature = 10 * transport + 3 * crossarea
        u *= 1.0 - residual * slope / (slope * slope - residual * curvature)
    end
    return kinematic_wave(q_in, q_prev, q_lat, alpha, dt, dx)
end

"Kinematic wave surface flow rate over the whole network for a single timestep"
function kin_wave!(q, graph, toposort, q_prev, q_lat, alpha, flow_length, dt)
    for v in toposort
        upstream_nodes = inneighbors(graph, v)
        q_in = sum_at(q, upstream_nodes)
        q[v], _ = kinematic_wave(q_in, q_prev[v], q_lat, alpha[v], dt, flow_length[v])
    end
    return q
end

"""
    local_inertial_flow(q0, zs0, zs1, hf, A, R, length, mannings_n, g, froude_limit, dt)

Local inertial approach for flow through area `A`. Returns the flow `q` between two adjacent
river cells (nodes) for a single timestep.
"""
function local_inertial_flow(
        q0,
        zs0,
        zs1,
        hf,
        A,
        R,
        length,
        mannings_n_sq,
        froude_limit,
        dt,
    )
    slope = (zs1 - zs0) / length
    pow_R = cbrt(R * R * R * R)
    unit = one(hf)
    q = (
        (q0 - GRAVITATIONAL_ACCELERATION * A * dt * slope) / (
            unit + GRAVITATIONAL_ACCELERATION * dt * mannings_n_sq * abs(q0) / (pow_R * A)
        )
    )

    # if froude number > 1.0, limit flow
    fr = ((q / A) / sqrt(GRAVITATIONAL_ACCELERATION * hf)) * froude_limit
    q = ifelse((abs(fr) > 1.0) * (q > 0.0), sqrt(GRAVITATIONAL_ACCELERATION * hf) * A, q)
    q = ifelse((abs(fr) > 1.0) * (q < 0.0), -sqrt(GRAVITATIONAL_ACCELERATION * hf) * A, q)

    return q
end

"""
    local_inertial_flow(theta, q0, qd, qu, zs0, zs1, hf, width, length, mannings_n, g, froude_limit, dt)

Local inertial approach for flow through a rectangular area. Returns the flow `q` between
two adjacent cells (nodes) for a single timestep. Algorithm is based on de Almeida et al.
(2012).
"""
function local_inertial_flow(
        theta,
        q0,
        qd,
        qu,
        zs0,
        zs1,
        hf,
        width,
        length,
        mannings_n_sq,
        froude_limit,
        dt,
    )
    slope = (zs1 - zs0) / length
    unit = one(theta)
    half = oftype(theta, 0.5)
    pow_hf = cbrt(hf * hf * hf * hf * hf * hf * hf)

    q = (
        (
            (theta * q0 + half * (unit - theta) * (qu + qd)) -
                GRAVITATIONAL_ACCELERATION * hf * width * dt * slope
        ) / (
            unit +
                GRAVITATIONAL_ACCELERATION * dt * mannings_n_sq * abs(q0) / (pow_hf * width)
        )
    )
    # if froude number > 1.0, limit flow
    if froude_limit
        fr = (q / width / hf) / sqrt(GRAVITATIONAL_ACCELERATION * hf)
        if abs(fr) > 1.0 && q > 0.0
            q = hf * sqrt(GRAVITATIONAL_ACCELERATION * hf) * width
        elseif abs(fr) > 1.0 && q < 0.0
            q = -hf * sqrt(GRAVITATIONAL_ACCELERATION * hf) * width
        end
    end

    return q
end

"Compute flow using Manning's equation"
function manning_flow(mannings_n, hydraulic_radius, slope, area)
    q = cbrt(hydraulic_radius^2) * sqrt(slope) * area / mannings_n
    return q
end
