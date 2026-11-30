struct NpshockHistory{T<:Real,L<:Real,U<:Real}
    kT_e::T
    tau_low::L
    tau_high::U
end

struct SedovHistory{T<:Real,A<:Real}
    kT_e::T
    tau::A
end

struct ShockZone{W<:Real,T<:Real,A<:Real}
    weight::W
    temperatures::Vector{T}
    ages::Vector{A}
end

nei_age_type(::NpshockHistory{T,L,U}) where {T,L,U} = promote_type(T, L, U)
nei_age_type(::SedovHistory{T,A}) where {T,A} = promote_type(T, A)

@doc """
    npshock(edges, db::AtomDB; kT=1.0, kT_e=0.5, tau_low=0.0, tau_high=1e11, ...)

Evaluate a plane-parallel shock with mean temperature `kT` and immediate
postshock electron temperature `kT_e` in keV. The electron temperature rises
through Coulomb equilibration, and emission measure is uniform in ionization
age between `tau_low` and `tau_high` in s cm⁻³.
""" npshock

"""In-place form of [`npshock`](@ref), with the output array as its first argument."""
function npshock!(output, edges, db::AtomDB; kT_e::Real = 0.5,
        tau_low::Real = 0.0, tau_high::Real = 1e11, options...)
    return nei_spectrum!(output, edges, db, NpshockHistory(kT_e, tau_low, tau_high), nothing; options...)
end

@doc """
    sedov(edges, db::AtomDB; kT=1.0, kT_e=0.5, tau=1e11, ...)

Evaluate a Sedov–Taylor blast wave with mean and electron temperatures at
the shock in keV. The age parameter `tau` is the current postshock electron
density times the remnant age in s cm⁻³. Supply the XSPEC profile to the
database loader as `sedovfile`.
""" sedov

"""In-place form of [`sedov`](@ref), with the output array as its first argument."""
sedov!(output, edges, db::AtomDB; kT_e::Real = 0.5, tau::Real = 1e11, options...) =
    nei_spectrum!(output, edges, db, SedovHistory(kT_e, tau), nothing; options...)

function require_sedov(data::NEIData)
    isnothing(data.sedov) && throw(ArgumentError("Load the AtomDB handle with sedovfile for Sedov models"))
    return data.sedov
end

function shock_temperatures(kT, kT_e)
    if !(isfinite(kT) && kT > 0 && isfinite(kT_e) && kT_e > 0)
        throw(DomainError((kT, kT_e), "Shock temperatures must be positive and finite"))
    end
    # XSPEC interprets the larger input as the mean shock temperature.
    electron, mean = minmax(kT + 0.0, kT_e + 0.0)
    return mean, electron
end

# The XSPEC prescription based on Borkowski et al. (2001) uses ln Λ = 30
# and a helium number abundance of 10^-1.01. Convert electron density
# to total particle density.
const SHOCK_COULOMB_FACTOR = let helium = 10.0^(-1.01)
    (2 * 30.0 / 503.0) * (2 + 3 * helium) / (1 + 2 * helium)
end

function shock_electron_fraction(beta, heating)
    (beta >= 1 || iszero(heating)) && return beta
    root = sqrt(beta)
    initial = if beta > 0.01
        2 * log1p(root) - log1p(-beta) - (2 / 3) * root * (beta + 3)
    else
        2 * root * beta^2 * (1 / 5 + beta * (1 / 7 + beta / 9))
    end
    coordinate = initial + heating
    # Fit to the inverse Coulomb equilibration integral used by XSPEC.
    fraction = if coordinate < 3.95
        x = (2.5 * coordinate)^0.4
        x * evalpoly(x, (1.0000271, -0.28649804, 0.0058116559,
            -0.0022288787, 0.0048568998, -0.00078976963))
    else
        tanh((coordinate + 8 / 3) / 2)^2
    end
    return clamp(fraction, beta, one(beta))
end

function npshock_zone(kT, beta, age, weight, constants)
    kT, beta, age = promote(kT, beta, age)
    heating = SHOCK_COULOMB_FACTOR * age / (kT / constants.kev_per_kelvin)^1.5
    temperatures = [beta * kT]
    ages = [zero(age)]

    # Inspect 1% increments in age. Keep intermediate history points
    # when the temperature has changed by more than 2%.
    previous_temperature = kT * shock_electron_fraction(beta, heating / 100)
    for i in 2:100
        temperature = kT * shock_electron_fraction(beta, heating * (i / 100))
        if abs(temperature - last(temperatures)) > 0.02 * temperature
            push!(temperatures, previous_temperature)
            push!(ages, age * ((i - 1) / 100))
        end
        previous_temperature = temperature
    end
    push!(temperatures, previous_temperature)
    push!(ages, age)
    return ShockZone(weight, temperatures, ages)
end

function shock_zones(history::NpshockHistory, _data, kT, kT_e, constants)
    lower, upper = minmax(history.tau_low, history.tau_high)
    grid = pshock_ages(lower, upper; linear_bins = 20)
    beta = kT_e / kT
    if grid isa Real
        return [npshock_zone(kT, beta, grid, 1.0, constants)]
    end
    return [npshock_zone(kT, beta, age, weight, constants)
        for (age, weight) in zip(grid.ages, grid.weights) if weight > 0]
end

# The reference Sedov quadrature samples fractional emission measure more
# finely toward the ends of the profile.
const SEDOV_EMISSION_MEASURE_EDGES = let
    inner_edges = [10.0^(-4 + 3 * i / 199) for i in 0:199]
    outer_edges = [1 - 10.0^(-4 + (4 + log10(0.9)) * i / 199) for i in 198:-1:0]
    vcat(inner_edges, outer_edges)
end

function sedov_bracket(grid, value)
    # The profile can tabulate a coordinate in either direction.
    lower = searchsortedlast(grid, value; rev = first(grid) > last(grid))
    lower == 0 && return (1, 1, zero(value))
    lower == length(grid) && return (lower, lower, zero(value))
    upper = lower + 1
    return lower, upper, (value - grid[lower]) / (grid[upper] - grid[lower])
end

function sedov_interpolate(values, bracket)
    lo, hi, fraction = bracket
    return (1 - fraction) * values[lo] + fraction * values[hi]
end

function sedov_zone(profile, kT, beta, tau, emission_measure, weight, constants)
    kT, beta, tau = promote(kT, beta, tau)
    bracket = sedov_bracket(profile.emission_measure, emission_measure)
    zeta = min(sedov_interpolate(profile.zeta, bracket), 1.0)
    final_temperature = sedov_interpolate(profile.temperature, bracket)
    past_shock_temperature = inv(zeta^3)
    final_density = (final_temperature / past_shock_temperature)^1.5
    g_final = max(0.0, sedov_interpolate(profile.ionization_coordinate,
        sedov_bracket(profile.density, final_density)))

    # G in the profile scales with preshock density. The fitted age is
    # defined using the postshock density, which is four times larger.
    age_scale = (tau / 4) * zeta^2.5
    lookback = expm1(-2.5 * log(zeta))
    heating = SHOCK_COULOMB_FACTOR * tau * zeta^7 * lookback / (kT / constants.kev_per_kelvin)^1.5
    temperatures = [kT * beta * past_shock_temperature]
    ages = [zero(age_scale)]

    if g_final > 0 && lookback > 0
        for step in 1:9
            g = g_final * (step / 10)
            at_g = sedov_bracket(profile.ionization_coordinate, g)
            zeta_at_g = min(sedov_interpolate(profile.zeta, at_g), 1.0)
            density_at_g = sedov_interpolate(profile.density, at_g)
            elapsed = clamp(expm1(-2.5 * log(zeta_at_g)) / lookback, 0.0, 1.0)
            mean = kT * past_shock_temperature * density_at_g^(2 / 3)
            push!(temperatures, mean * shock_electron_fraction(beta, heating * elapsed))
            push!(ages, age_scale * g)
        end
    end

    push!(temperatures, kT * final_temperature * shock_electron_fraction(beta, heating))
    push!(ages, age_scale * g_final)
    return ShockZone(weight, temperatures, ages)
end

function shock_zones(history::SedovHistory, data, kT, kT_e, constants)
    tau = history.tau + 0.0
    isfinite(tau) && tau >= 0 || throw(DomainError(tau, "Ionization age must be nonnegative and finite"))
    profile = require_sedov(data)
    edges = SEDOV_EMISSION_MEASURE_EDGES
    return map(diff(edges), 1:(length(edges) - 1)) do weight, i
        sedov_zone(profile, kT, kT_e / kT, tau, edges[i] + weight / 2, weight, constants)
    end
end

function evolve_shock_ions!(fractions, table, zone, displacement, modes)
    fill!(fractions, zero(eltype(fractions)))
    fractions[1] = one(eltype(fractions))
    for step in 1:(length(zone.ages) - 1)
        duration = zone.ages[step + 1] - zone.ages[step]
        iszero(duration) && continue
        node = ion_temperature_node(table, zone.temperatures[step])
        equilibrium = view(table.equilibrium, :, node)
        for charge in eachindex(displacement)
            displacement[charge] = fractions[charge + 1] - equilibrium[charge + 1]
        end
        propagate_ion_modes!(fractions, table, node, duration, equilibrium, displacement, modes)
    end
    return fractions
end

function shock_coefficients(data, constants, zones, bins, elements, scales)
    zone = first(zones)
    T = promote_type(typeof(first(scales)), typeof(zone.weight), eltype(zone.temperatures), eltype(zone.ages))
    coefficients = zeros(T, ion_position(length(ELEMENT_NAMES), length(ELEMENT_NAMES) + 1),
        length(data.temperatures))
    for z in elements
        fractions = zeros(T, z + 1)
        fractions[end] = one(T)
        table = z <= 2 ? nothing : ion_balance_table(data, z, constants)
        displacement = similar(fractions, z)
        modes = similar(fractions, z)
        offset = ion_position(z, 1) - 1
        for (zone, (lo, hi, low_weight, high_weight)) in zip(zones, bins)
            if !isnothing(table)
                evolve_shock_ions!(fractions, table, zone, displacement, modes)
            end
            for stage in eachindex(fractions)
                flux_weight = scales[z] * fractions[stage]
                coefficients[offset + stage, lo] += low_weight * flux_weight
                if hi != lo
                    coefficients[offset + stage, hi] += high_weight * flux_weight
                end
            end
        end
    end
    return coefficients
end

function evaluate_nei!(output, edges, db, options, kT, history::Union{NpshockHistory,SedovHistory},
        _kT_init, abundances; redshift, norm = 1.0, velocity, kT_ion = kT)
    kT_mean, kT_e = shock_temperatures(kT, history.kT_e)
    if history isa NpshockHistory && kT_e == kT_mean
        tau = pshock_ages(minmax(history.tau_low, history.tau_high)...)
        return evaluate_nei!(output, edges, db, options, kT_mean, tau, nothing, abundances;
            redshift, norm, velocity)
    end

    data = require_nei(db)
    validate_spectrum_inputs(output, edges, abundances, redshift, norm, velocity)
    source_edges, centers, widths = source_grid(edges, redshift)
    zones = shock_zones(history, data, kT_mean, kT_e, db.constants)

    # Spectral interpolation is linear in the ion weights. Accumulate
    # zone populations at the emitting AtomDB nodes and bin each node once.
    bins = map(zones) do zone
        lo, hi, fraction = temperature_bracket(data.temperatures, last(zone.temperatures))
        return lo, hi, zone.weight * (1 - fraction), zone.weight * fraction
    end
    indices = sort!(unique([i for (lo, hi, _, _) in bins for i in (lo, hi)]))
    slices = [nei_slice(data, i, db.constants) for i in indices]
    elements = unique([z for slice in slices for z in slice.driver_elements])
    scales = abundance_scales(abundances, options)
    coefficients = shock_coefficients(data, db.constants, zones, bins, elements, scales)

    fill!(output, zero(eltype(output)))
    for (i, slice) in zip(indices, slices)
        add_nei_slice!(output, source_edges, centers, widths, slice, view(coefficients, :, i),
            1.0, data.temperatures[i], options.thermal, velocity, db.constants)
    end
    output .*= 1.0e14 * norm / (1.0 + redshift)
    return output
end
