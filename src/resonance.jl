const RESONANCE_SIGMAS = 6
const CLASSICAL_ELECTRON_RADIUS_CM = 2.8179403205e-13

# Eight-point Gauss–Legendre rule on intervals at most one sigma wide.
const RESONANCE_QUADRATURE = (
    (0.1834346424956498, 0.3626837833783620),
    (0.5255324099163290, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745),
    (0.9602898564975363, 0.1012285362903763),
)

"""
    rsapec(edges, db; kT=1.0, abundance=1.0, redshift=0.0, velocity=0.0, rs_column=0.0, norm=1.0)

Evaluate the experimental tied-abundance resonance-scattering APEC spectrum.
Thermal broadening is included and `velocity` is the additional Gaussian sigma
in km/s. `rs_column` is the scattering plasma's hydrogen column in units of
10²² cm⁻². Flux is in photons cm⁻² s⁻¹ per bin. A positive column requires
oscillator strengths in the CIE line table and equilibrium ion fractions
(see the `cie_eigenfile` option to `XRayPlasmaModels.load`).
The attenuation prescription is provisional pending XSPEC parity checks.
"""
function rsapec(edges::AbstractVector, db::AtomDB; kT::Real = 1.0, abundance::Real = 1.0,
        redshift::Real = 0.0, velocity::Real = 0.0, rs_column::Real = 0.0, norm::Real = 1.0,
        abundance_table = :angr, trace_abundance = 1.0)
    T = promote_type(Float64, eltype(edges), typeof(kT), typeof(abundance), typeof(redshift),
        typeof(velocity), typeof(rs_column), typeof(norm))
    output = Vector{T}(undef, max(0, length(edges) - 1))
    return rsapec!(output, edges, db; kT, abundance, redshift, velocity, rs_column, norm,
        abundance_table, trace_abundance)
end

"""Evaluate [`rsapec`](@ref) into a preallocated output vector."""
function rsapec!(output::AbstractVector, edges::AbstractVector, db::AtomDB; kT::Real = 1.0,
        abundance::Real = 1.0, redshift::Real = 0.0, velocity::Real = 0.0, rs_column::Real = 0.0,
        norm::Real = 1.0, abundance_table = :angr, trace_abundance = 1.0)
    options = apec_options(abundance_table, trace_abundance, true)
    abundances = tied_abundances(abundance, options.trace)
    return evaluate_rsapec!(output, edges, db, abundances, options, kT; redshift, velocity, rs_column, norm)
end

function evaluate_rsapec!(output, edges, db, abundances, options, kT;
        redshift, velocity, rs_column, norm = 1.0)
    column_value = something(cache_value(rs_column), rs_column)
    isfinite(column_value) && column_value >= 0 ||
        throw(DomainError(rs_column, "Resonance scattering column must be nonnegative and finite"))
    if resonance_iszero(rs_column)
        return evaluate_cie!(output, edges, db, abundances, options, kT; redshift, velocity, norm)
    end
    require_cie(db)
    validate_spectrum_inputs(output, edges, abundances, redshift, norm, velocity)
    isnothing(db.cie_ions) &&
        throw(ArgumentError("Resonance scattering requires equilibrium ion fractions. Load AtomDB with cie_eigenfile."))
    lower, upper, fraction = emission_bracket(db, kT)
    source_edges, centers, widths = source_grid(edges, redshift)
    scales = abundance_scales(abundances, options)
    load_temperature_slices!(db, (lower, upper))

    fill!(output, zero(eltype(output)))
    add_rsapec_slice!(output, source_edges, centers, widths, db, lower, scales, 1 - fraction,
        velocity, rs_column)
    if lower != upper
        add_rsapec_slice!(output, source_edges, centers, widths, db, upper, scales, fraction,
            velocity, rs_column)
    end
    output .*= 1.0e14 * norm / (1.0 + redshift)
    return output
end

resonance_iszero(x) = iszero(x) && (isnothing(cache_value(x)) || !isnothing(cache_constant(x)))

function add_rsapec_slice!(output, edges, centers, widths, db, index, scales, weight, velocity, rs_column)
    slice = temperature_slice(db, index)
    temperature = db.temperatures[index]
    lines = slice.lines
    resonance = temperature_resonance_lines(db, index, lines)
    coefficients = map(scale -> weight * scale, scales)
    fractions = line_width_fractions(temperature, true, velocity, db.constants)
    for (z, continuum) in slice.continua
        add_continuum!(output, centers, widths, continuum, coefficients[z])
    end
    add_broadened_lines!(output, edges, lines, coefficients, fractions, nothing)

    energies = lines.energies
    radius_fraction = RESONANCE_SIGMAS * maximum(fractions)
    first_line = searchsortedfirst(energies, first(edges) / (1 + radius_fraction))
    last_line = radius_fraction < 1 ? searchsortedlast(energies, last(edges) / (1 - radius_fraction)) :
        length(energies)
    first_record = searchsortedfirst(resonance.indices, first_line)
    last_record = searchsortedlast(resonance.indices, last_line)
    opacity_scale = sqrt(pi / 2) * CLASSICAL_ELECTRON_RADIUS_CM * db.constants.kev_angstrom * 1e14
    populations = Vector{Union{Nothing,Vector{Float64}}}(nothing, length(ELEMENT_NAMES))
    for record in first_record:last_record
        j = resonance.indices[record]
        z = lines.elements[j]
        strength = coefficients[z] * lines.emissivities[j]
        resonance_iszero(strength) && continue
        center = energies[j]
        sigma = center * fractions[z]
        radius = RESONANCE_SIGMAS * sigma
        first_bin = max(1, searchsortedlast(edges, center - radius))
        last_bin = min(length(output), searchsortedfirst(edges, center + radius) - 1)
        first_bin > last_bin && continue
        if isnothing(populations[z])
            populations[z] = resonance_ion_fractions(db, z, temperature)
        end
        ion_fraction = populations[z][resonance.stages[record]]
        # CIE emissivities are relative to angr. Optical depth uses the absolute ratio to H.
        element_ratio = XSPEC_ABUNDANCES.angr[z] * scales[z]
        tau0 = opacity_scale * rs_column * element_ratio * ion_fraction *
            resonance.oscillator_strengths[record] / sigma
        resonance_iszero(tau0) && continue
        for bin in first_bin:last_bin
            lo = max((edges[bin] - center) / sigma, -RESONANCE_SIGMAS)
            hi = min((edges[bin + 1] - center) / sigma, RESONANCE_SIGMAS)
            output[bin] -= strength * resonance_loss(lo, hi, tau0)
        end
    end
    return nothing
end

function temperature_resonance_lines(db, index, lines)
    return lock(db.cache_lock) do
        cached = db.resonance_lines[index]
        if isnothing(cached)
            cached = read_resonance_lines(db, index, lines)
            db.resonance_lines[index] = cached
        end
        return cached::ResonanceLines
    end
end

function read_resonance_lines(db, index, lines)
    indices, stages, strengths = Int[], UInt8[], Float64[]
    isempty(lines.elements) && return ResonanceLines(indices, stages, strengths)
    hdu = db.line_hdus[index]
    data, cards = hdu.data, hdu.cards
    name = findfirst(key -> uppercase(String(key)) in ("OSCIL_STR", "OSC_STR"), keys(data))
    isnothing(name) && throw(ArgumentError(
        "Missing oscillator strengths in $(db.linefile), temperature index $index. Use reprocessed AtomDB CIE files."))
    oscillator = atomdb_column(data, cards, String(collect(keys(data))[name]))
    ions = atomdb_column(data, cards, "Ion")
    _, order = ordered_line_energies(atomdb_column(data, cards, "Lambda"), db.constants)
    for (i, row) in enumerate(order)
        f = oscillator[row]
        iszero(f) && continue
        z, stage = lines.elements[i], ions[row]
        isfinite(f) && f > 0 && valid_driver((z, stage)) ||
            throw(ArgumentError("Invalid resonance line in $(db.linefile), temperature index $index, row $row"))
        push!(indices, i)
        push!(stages, UInt8(stage))
        push!(strengths, f)
    end
    return ResonanceLines(indices, stages, strengths)
end

function resonance_ion_fractions(db, z, kT)
    ion_data = db.cie_ions::EquilibriumIonData
    temperatures, equilibrium = lock(db.cache_lock) do
        get!(ion_data.tables, z) do
            hdu = get(ion_data.hdus, z, nothing)
            isnothing(hdu) &&
                throw(ArgumentError("AtomDB eigenvector file is missing Z=$z: $(ion_data.path)"))
            data = hdu.data
            ismissing(data) &&
                throw(ArgumentError("Empty eigenvector extension for Z=$z in $(ion_data.path)"))
            read_equilibrium_balance(data, hdu.cards, z, db.constants, ion_data.path)
        end
    end
    lower, upper, fraction = temperature_bracket(temperatures, kT)
    return [(1 - fraction) * equilibrium[stage, lower] + fraction * equilibrium[stage, upper]
        for stage in axes(equilibrium, 1)]
end

function resonance_loss_density(u, tau0)
    profile = exp(-u^2 / 2)
    # Provisional frequency-dependent attenuation from the PyAtomDB fit,
    # rescaled to give unit transmission at zero optical depth.
    lost = -(0.936 / 0.976) * expm1(-0.276 * tau0 * profile)
    return profile * lost / sqrt(2pi)
end

function resonance_loss(lo, hi, tau0)
    width = hi - lo
    width <= 0 && return zero(width * tau0)
    pieces = max(1, ceil(Int, width))
    half_step = width / (2 * pieces)
    integral = zero(half_step * tau0)
    for i in 1:pieces
        midpoint = lo + (2 * i - 1) * half_step
        for (node, weight) in RESONANCE_QUADRATURE
            offset = node * half_step
            integral += weight * (resonance_loss_density(midpoint - offset, tau0) +
                resonance_loss_density(midpoint + offset, tau0))
        end
    end
    return half_step * integral
end
