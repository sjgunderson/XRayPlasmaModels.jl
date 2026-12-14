# Magdziarz & Zdziarski (1995), MNRAS 273, 837, doi:10.1093/mnras/273.3.837.
# The angle-dependent fits and absorption prescription follow the XSPEC kernel
# documented in MZCompRefl.cxx. Energies are in electron rest mass units, and
# the Green's function uses reciprocal energy (dimensionless wavelength).
function reflect_green_parameters(mu, absorption)
    mu2, mu3, mu4 = mu^2, mu^3, mu^4
    near_slope = 0.254 - 0.041mu^(-3.798)
    near_at_two = 0.911 - 0.549(1 - mu)^1.471
    capped_mu = min(mu, 0.524)
    near = (
        near_at_two - 2near_slope, near_slope,
        0.161 + 0.439mu^0.189 - 0.791mu^7.789,
        max(0.0, -0.871 + 1.740mu^0.176 - 1.088mu^0.907),
        0.934 + 0.054mu^(-0.666),
        4.647 - 11.574capped_mu + 11.046capped_mu^2,
        0.012 + 0.199mu^0.939 + 0.861mu^8.999,
        -1.281 + 2.374mu - 4.332mu2 + 2.630mu3,
        2.882 + 0.035mu^(-1.065),
        30.28 + 69.29mu,
        1.037(1 - sqrt(1 - 0.874mu2))^0.123,
    )
    far = (
        56.50 - 27.54mu + 671.8mu2 - 1245.0mu3 + 708.4mu4,
        -0.897 - 0.826mu + 2.273mu2 - 0.984mu3,
        1.240 - 1.297mu, -0.490 + 1.181mu - 1.038mu2,
        1.858(mu^2.033 + 0.745mu^1.065),
    )
    near_energy = (
        (0.8827 - 0.5885mu + 0.7988mu2 - 0.4117mu3,
            0.0517 + 0.1076mu - 0.1691mu2 + 0.0678mu3,
            0.0014 + 0.0043mu, -0.0003 - 0.0027mu + 0.0021mu2),
        (-1.3259 + 1.6214mu - 3.7007mu2 + 2.1722mu3 + exp(20.3(mu - 1.063)),
            0.0790 - 0.4029mu + 0.6619mu2 + 0.2210mu3 - exp(17.7(mu - 1.041)),
            0.0751 - 0.1848mu + 0.4068mu2 - 0.4126mu3 + exp(9.8(mu - 1.185)),
            -0.0020 - 0.0394mu + 0.1004mu2 - 0.0597mu3),
        (3.2953 - 3.6996mu + 7.9837mu2 - 4.6855mu3,
            -0.5278 + 0.9857mu - 1.7454mu2 - 0.3464mu3 + exp(27.6(mu - 0.959)),
            -0.1919 + 0.5798mu - 1.2879mu2 + 1.4885mu3 - exp(18.3(mu - 0.986)),
            0.0200 + 0.0832mu - 0.0333mu2 - 0.2370mu3 + exp(16.6(mu - 1.086))),
        (-2.2779 + 2.4031mu - 4.0733mu2 + 1.9499mu3 - exp(19.6(mu - 0.968)),
            0.4790 - 1.0166mu + 3.1727mu2 - 4.0108mu3 + 3.0545mu4 - exp(30.4(mu - 0.957)),
            0.1122 - 0.3580mu + 0.4985mu2 - 0.3750mu3 - 0.5349mu4 + exp(31.2(mu - 0.972)),
            -0.0160 - 0.0471mu - 0.0536mu2 + 0.2006mu3 + 0.2929mu4 - exp(30.6(mu - 1.009)),
            0.0005 + 0.0021mu - 0.0447mu2 + 0.1749mu3 - 0.2303mu4 + exp(16.9(mu - 1.130))),
    )
    near_correction = 0.006 + 0.089mu - 0.102mu2 + 0.056mu3
    far_energy = (
        0.618 - 0.830mu, 0.128 - 0.132mu,
        0.632 - 0.875mu, -0.672 - 0.286mu + 0.717mu2 - 0.481mu3,
        0.0126 - 0.0160mu + 0.0077mu2, 0.0111 + 0.0030mu - 0.0014mu2,
        -2.437 - 0.328mu - 0.260mu2 + 0.279mu3,
    )
    absorption_mix = evalpoly(mu, (0.802, -1.019, 2.528, -3.198, 1.457)) + (0.030/mu)^4
    min_lag = 1 - sqrt(1 - (mu - 0.05)^2)
    return (; near, far, near_energy, near_correction, far_energy, absorption_mix, min_lag, absorption)
end

function reflect_green_near(y0, lag, kernel)
    y = y0 + lag
    log_y0 = log(min(y0, 10.0))
    coefficients = map(fit -> log_y0 * evalpoly(log_y0, fit), kernel.near_energy)
    if y0 < 10
        location = log((y0 + 2) / y) / log1p(2 / y0)
        amplitude = one(y0)
    else
        location = 5.4848 * log(12 / (10 + lag))
        correction = 1 + kernel.near_correction * (0.326((y0 / 10)^1.692 - 1) + log_y0 - 2.303)
        amplitude = correction * y / (10 + lag)
    end
    a, b, c, d, e, f, g, h, p, q, r = kernel.near
    angular_correction = lag < e ? (e - lag)^f : zero(lag + f)
    angular = (c + d * angular_correction + g * (2.150 - lag)^h)^p /
        (1 + exp(q * (r - lag^0.123)))
    absorption = kernel.absorption
    opacity = absorption * y^3
    scattering = iszero(dem_primal(opacity)) ? zero(opacity) : sqrt(opacity / (1 + opacity))
    attenuation = kernel.absorption_mix + (1 - kernel.absorption_mix) *
        (1 + (exp(0.381lag) - 2) * scattering) * exp(reflect_absorption_log(y0, lag, absorption))
    return amplitude * exp(evalpoly(location, coefficients)) * min(a + b * lag, angular) *
        attenuation / (1 + absorption * y0^3)
end

function reflect_green_far(y0, lag, kernel)
    y = y0 + lag
    log_y0 = log(y0)
    a, b, c, d, e, f, g = kernel.far_energy
    energy_fit = y0 < 1 ? a + b * log_y0 : c + d * log_y0 + e * (f + inv(y0))^g
    amplitude = 0.230 + 0.033log_y0 + 0.763y0^(-0.507) + 0.007y0^(-1.553)
    exponent = (-0.100 + 0.115log_y0 + 0.100y0^1.623) * (1 + energy_fit / y)
    a, b, c, d, e = kernel.far
    path = 1 + lag
    angular = e * lag^(-1.5) * path * (1 + a / path)^(b + c * path^d)
    return amplitude * (1 + 75.180 / (y0 * y))^exponent * angular *
        exp(reflect_absorption_log(y0, lag - 0.15, kernel.absorption))
end

function reflect_absorption_log(y0, lag, opacity)
    # Use the XSPEC approximation to the absorption integral along the
    # scattering path. The optically thin limit avoids division by zero.
    y = y0 + lag
    opacity * y^3 < 1e-6 && return -opacity * lag * (y + y0) * (y^2 + y0^2) / 4
    u = opacity^0.3333
    a, b = u * y0, u * y
    delta = u * lag
    log_ratio = log1p(delta * (a + b - 1) / (1 - a + a^2)) - 2log1p(delta / (1 + a))
    angle = atan(2 * 0.5774 * delta, 1 + 0.5774^2 * (2a - 1) * (2b - 1))
    return 3lag + y0 * log1p(opacity * y0^3) - y * log1p(opacity * y^3) +
        (log_ratio - 3.4641 * angle) / (2u)
end

function reflect_incident_breakpoints(grid, incident)
    # Resolve isolated incident features even when most integration nodes would
    # otherwise sample zero flux. Smooth continua need no extra subdivisions.
    boundaries = eltype(grid)[]
    left_is_zero = iszero(first(incident))
    for i in 2:length(grid)
        right_is_zero = iszero(incident[i])
        if left_is_zero != right_is_zero
            push!(boundaries, inv(grid[i-1]), inv(grid[i]))
        end
        left_is_zero = right_is_zero
    end
    return unique!(boundaries)
end

function reflected_energy_flux(x, grid, incident, incident_min_y, breakpoints, kernel, precision)
    y = inv(x)
    max_lag = y - incident_min_y
    max_lag <= kernel.min_lag && return zero(first(incident) * x)

    # Integrate the two fits separately at lag = 2, with incident interpolation
    # confined to the supplied grid. Its cut-off is an integration boundary.
    near = reflect_integral(reflect_green_near, y, kernel.min_lag, min(max_lag, 2.0),
        grid, incident, breakpoints, kernel, precision)
    far = reflect_integral(reflect_green_far, y, 2.0, max_lag, grid, incident, breakpoints, kernel, precision)
    return x * (near + far)
end

function reflect_integral(green, y, lo, hi, grid, incident, breakpoints, kernel, precision)
    hi <= lo && return zero(first(incident) * y)
    width = hi - lo
    function integrand(t)
        lag = lo + t * width
        y0 = y - lag
        x0 = inv(y0)
        index = clamp(searchsortedlast(grid, x0; by = dem_primal), 1, length(grid) - 1)
        fraction = (x0 - grid[index]) / (grid[index+1] - grid[index])
        flux = incident[index] + fraction * (incident[index+1] - incident[index])
        return flux * green(y0, lag, kernel)
    end
    if isempty(breakpoints)
        value, _ = quadgk(integrand, 0.0, 1.0; rtol = precision, norm = v -> abs(dem_primal(v)))
    else
        points = [0.0]
        for y0 in breakpoints
            point = dem_primal((y - y0 - lo) / width)
            0 < point < 1 && push!(points, point)
        end
        push!(points, 1.0)
        value, _ = quadgk(integrand, points...; rtol = precision, norm = v -> abs(dem_primal(v)))
    end
    return width * value
end
