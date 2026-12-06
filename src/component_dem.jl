function custom_dem_components(db, components::DEMComponents)
    require_cie(db)
    lo, hi = first(db.temperatures), last(db.temperatures)
    if !(lo <= dem_primal(first(components.temperatures)) &&
            dem_primal(last(components.temperatures)) <= hi)
        throw(ArgumentError("Component temperatures must lie in the AtomDB range [$lo, $hi] keV"))
    end
    return components
end

function custom_dem_components(db, law::DEMLaw, Tmin, Tmax, parameters)
    limits, _, _ = custom_dem_limits(db, law, Tmin, Tmax, parameters)
    state = law.prepare(parameters)
    return sample_dem(db.temperatures, limits, (kT, _) -> law.density(kT, state))
end

function custom_dem_components(db, bins::DEMBins)
    limits = bins.temperatures
    dem_temperature_limits(db, first(limits), last(limits))
    return sample_dem(db.temperatures, limits, (_, j) -> bins.weights[j] / (limits[j + 1] - limits[j]))
end

function sample_dem(temperatures, limits, density)
    intervals = (begin
        lo, hi = dem_interval_bounds(limits[j], limits[j + 1], temperatures[i], temperatures[i + 1])
        (j, lo, log1p((hi - lo) / lo) / 2)
    end for j in 1:(length(limits) - 1) for i in dem_intervals(temperatures, limits[j], limits[j + 1]))
    samples = [begin
        offset, weight = dem_quadrature_point(density, j, lo, halfwidth, x, w)
        (lo + offset, weight)
    end for (j, lo, halfwidth) in intervals for (x, w) in DEM_QUADRATURE]
    return DEMComponents(map(first, samples), map(last, samples))
end

function component_temperature_bracket(temperatures, kT)
    length(temperatures) == 1 && return (1, 1, zero(kT))
    lower = clamp(searchsortedlast(temperatures, dem_primal(kT)), 1, length(temperatures) - 1)
    upper = lower + 1
    fraction = (kT - temperatures[lower]) / (temperatures[upper] - temperatures[lower])
    return lower, upper, fraction
end

function custom_dem_weights(db, components::DEMComponents)
    custom_dem_components(db, components)
    T = promote_type(eltype(components.temperatures), eltype(components.weights))
    weights = zeros(T, length(db.temperatures))
    for (kT, weight) in zip(components.temperatures, components.weights)
        lower, upper, fraction = component_temperature_bracket(db.temperatures, kT)
        weights[lower] += weight * (1 - fraction)
        weights[upper] += weight * fraction
    end
    return weights
end

struct ComponentLinePair
    wavelengths::Vector{Float64}
    elements::Vector{UInt8}
    lower_flux::Vector{Float64}
    upper_flux::Vector{Float64}
end

function component_line_pair(db, lower, upper, wavelength_edges)
    wavelengths, elements = Float64[], UInt8[]
    lower_flux, upper_flux = Float64[], Float64[]
    index = Dict{Tuple{Float64,UInt8},Int}()
    hc = db.constants.kev_angstrom
    # APED only includes lines whose centers lie on the model grid. Leave
    # the exact bin-edge decision to the wavelength-space line evaluator.
    low_energy = prevfloat(Float64(hc / dem_primal(last(wavelength_edges))))
    high_energy = nextfloat(Float64(hc / dem_primal(first(wavelength_edges))))
    for (node, flux) in ((lower, lower_flux), (upper, upper_flux))
        lines = temperature_lines(db, node)
        first_line = searchsortedfirst(lines.energies, low_energy)
        last_line = searchsortedlast(lines.energies, high_energy)
        first_line > last_line && continue
        for i in first_line:last_line
            wavelength = hc / Float64(lines.energies[i])
            element = lines.elements[i]
            # Coincident lines of one element share the same Gaussian kernel.
            # Retain distinct tabulated wavelengths through interpolation.
            j = get!(index, (wavelength, element)) do
                push!(wavelengths, wavelength)
                push!(elements, element)
                push!(lower_flux, 0.0)
                push!(upper_flux, 0.0)
                return length(wavelengths)
            end
            flux[j] += lines.emissivities[i]
        end
    end
    order = sortperm(wavelengths)
    return ComponentLinePair(wavelengths[order], elements[order], lower_flux[order], upper_flux[order])
end

struct ComponentLineSpectrum{T}
    pair::ComponentLinePair
    fraction::T
end

line_centers(lines::ComponentLineSpectrum) = lines.pair.wavelengths
line_elements(lines::ComponentLineSpectrum) = lines.pair.elements
line_drivers(lines::ComponentLineSpectrum) = lines.pair.elements
function synthesis_line_emissivity(lines::ComponentLineSpectrum, index)
    lo, hi = lines.pair.lower_flux[index], lines.pair.upper_flux[index]
    return (1 - lines.fraction) * lo + lines.fraction * hi
end

function add_component_lines!(output, wavelength_edges, db, components, scales, thermal, velocity, profile)
    # Samples are sorted by temperature so one line pair is enough at a time.
    pair = nothing
    previous = 0
    for (kT, weight) in zip(components.temperatures, components.weights)
        iszero(weight) && continue
        lower, upper, fraction = component_temperature_bracket(db.temperatures, kT)
        if lower != previous
            pair = component_line_pair(db, lower, upper, wavelength_edges)
            previous = lower
        end
        lines = ComponentLineSpectrum(pair, fraction)
        coefficients = map(scale -> weight * scale, scales)
        if !isnothing(profile)
            add_profiled_lines!(output, wavelength_edges, lines, coefficients, nothing, kT, db.constants,
                profile, Val(:wavelength); offgrid_wings = false)
        elseif thermal || !iszero(velocity)
            widths = line_width_fractions(kT, thermal, velocity, db.constants)
            add_broadened_lines!(output, wavelength_edges, lines, coefficients, widths, nothing;
                offgrid_wings = false)
        else
            add_lines!(output, wavelength_edges, lines, coefficients, nothing; upper_edge_bin = true)
        end
    end
    return output
end

function evaluate_custom_dem!(::Nothing, edges, db, abundances, options, components::DEMComponents;
        redshift, norm, velocity, binning, profile = nothing)
    T = promote_type(Float64, eltype(edges), eltype(components.temperatures), eltype(components.weights),
        typeof(redshift), typeof(norm), typeof(velocity), profile_parameter_type(profile), map(typeof, abundances)...)
    output = Vector{T}(undef, max(0, length(edges) - 1))
    return evaluate_custom_dem!(output, edges, db, abundances, options, components;
        redshift, norm, velocity, binning, profile)
end

function evaluate_custom_dem!(output::AbstractVector, edges, db, abundances, options, components::DEMComponents;
        redshift, norm = 1.0, velocity, cache = nothing, binning, profile = nothing)
    validate_spectrum_inputs(output, edges, abundances, redshift, norm, velocity)
    weights = custom_dem_weights(db, components)
    # Continuum linearity lets this path reuse binned node continua even when
    # the line profiles must be calculated at the requested temperatures.
    synthesize_cie!(output, edges, db, abundances, options, weights, redshift, 0.0, cache, binning)
    wavelength_edges = cie_binning_edges(edges .* (1.0 + redshift), db.constants, binning)
    add_component_lines!(view(output, reverse(eachindex(output))), wavelength_edges, db, components,
        abundance_scales(abundances, options), options.thermal, velocity, profile)
    # In the APED convention the photon rate scales by inverse Lorentz gamma.
    shift = 1 + redshift
    output .*= 1e14 * norm * (2 * shift / (1 + shift^2))
    return output
end
