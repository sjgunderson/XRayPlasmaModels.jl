# XSPEC's element masses in atomic mass units, ordered by atomic number.
const ATOMIC_MASSES = (
    1.00794, 4.002602, 6.941, 9.012182, 10.811, 12.0107, 14.0067, 15.9994,
    18.9984032, 20.1797, 22.989770, 24.3050, 26.981538, 28.0855, 30.973761,
    32.065, 35.4527, 39.948, 39.0983, 40.078, 44.955910, 47.867, 50.9415,
    51.9961, 54.938049, 55.845, 58.933200, 58.6934, 63.456, 65.39,
)
const GAUSSIAN_SIGMAS = 8

function line_width_fractions(kT, thermal, velocity, constants::PlasmaConstants)
    turbulent = (velocity / constants.light_speed_km_s)^2
    # The thermal variance uses the temperature of each emissivity slice.
    thermal_scale = thermal ? kT / constants.kev_per_atomic_mass : 0.0
    return map(mass -> sqrt(thermal_scale / mass + turbulent), ATOMIC_MASSES)
end

line_centers(lines) = lines.energies
line_elements(lines) = lines.elements
synthesis_line_emissivity(lines, index) = lines.emissivities[index]

function line_profile_edge(edge, center, scale)
    # An unbounded wavelength bin has an exact CDF endpoint. Avoid
    # multiplying infinity by a differentiated line width.
    value = dem_primal(edge)
    if isinf(value)
        return value > 0 ? one(scale) : -one(scale)
    end
    return erf((edge - center) * scale)
end

function add_broadened_lines!(output, edges, lines, coefficients, fractions, columns; offgrid_wings = true)
    centers = line_centers(lines)
    elements = line_elements(lines)
    drivers = line_drivers(lines)
    radius_fraction = offgrid_wings ? GAUSSIAN_SIGMAS * maximum(fractions) : 0.0
    first_line = searchsortedfirst(centers, first(edges) / (1 + radius_fraction))
    last_line = radius_fraction < 1 ? searchsortedlast(centers, last(edges) / (1 - radius_fraction)) :
        length(centers)
    @inbounds for j in first_line:last_line
        center = centers[j]
        z = elements[j]
        sigma = center * fractions[z]
        column = spectrum_column_index(columns, z)
        strength = coefficients[drivers[j]] * synthesis_line_emissivity(lines, j)
        if iszero(sigma)
            if first(edges) <= center <= last(edges)
                i = max(1, searchsortedfirst(edges, center) - 1)
                output[i, column] += strength
            end
            continue
        end
        radius = GAUSSIAN_SIGMAS * sigma
        first_bin = max(1, searchsortedlast(edges, center - radius))
        last_bin = min(size(output, 1), searchsortedfirst(edges, center + radius) - 1)
        first_bin > last_bin && continue
        scale = inv(sqrt(2) * sigma)
        previous = line_profile_edge(edges[first_bin], center, scale)
        for i in first_bin:last_bin
            current = line_profile_edge(edges[i + 1], center, scale)
            output[i, column] += (current - previous) / 2 * strength
            previous = current
        end
    end
    return nothing
end
