const NEI_METALS = (6, 7, 8, 10, 12, 14, 16, 18, 20, 26, 28)
const NEI_INDEX = element_indices((2, NEI_METALS...))

"""
    nei(edges, db::AtomDB; kT=1.0, tau=1e11, abundance=1.0, redshift=0.0, norm=1.0)

Evaluate an ionizing AtomDB NEI spectrum in photons cm⁻² s⁻¹ per bin.
Electrons have a fixed temperature `kT` (keV) and ionization age
`tau = ∫ nₑ dt` (s cm⁻³). Metals start neutral. Hydrogen and helium
are taken to be fully ionized in the time-dependent calculation.
"""
nei(edges, db::AtomDB; tau::Real = 1e11, options...) =
    nei_spectrum(edges, db, tau, nothing; options...)

"""In-place form of [`nei`](@ref), with the output array as its first argument."""
nei!(output, edges, db::AtomDB; tau::Real = 1e11, options...) =
    nei_spectrum!(output, edges, db, tau, nothing; options...)

"""
    rnei(edges, db::AtomDB; kT=1.0, kT_init=2.0, tau=1e11, ...)

Evaluate an AtomDB NEI spectrum starting from metal charge fractions in
collisional equilibrium at `kT_init` (keV), then evolving at `kT`.
"""
rnei(edges, db::AtomDB; kT_init::Real = 2.0, tau::Real = 1e11, options...) =
    nei_spectrum(edges, db, tau, kT_init; options...)

"""In-place form of [`rnei`](@ref), with the output array as its first argument."""
rnei!(output, edges, db::AtomDB; kT_init::Real = 2.0, tau::Real = 1e11, options...) =
    nei_spectrum!(output, edges, db, tau, kT_init; options...)

"""
    equil(edges, db::AtomDB; kT=1.0, ...)

Evaluate an equilibrium spectrum using the NEI ion balance and the
ion-resolved emissivities in `db`.
"""
equil(edges, db::AtomDB; options...) =
    nei_spectrum(edges, db, nothing, nothing; options...)

"""In-place form of [`equil`](@ref), with the output array as its first argument."""
equil!(output, edges, db::AtomDB; options...) =
    nei_spectrum!(output, edges, db, nothing, nothing; options...)

function require_nei(db::AtomDB)
    data = db.nei
    isnothing(data) && throw(ArgumentError("This model requires AtomDB NEI line, continuum, and eigenvector files"))
    return data
end

function nei_spectrum(edges, db, tau, kT_init;
        kT::Real = 1.0, abundance::Real = 1.0, redshift::Real = 0.0, norm::Real = 1.0,
        velocity::Real = 0.0, options...)
    T = promote_type(Float64, eltype(edges), typeof(kT), typeof(abundance), typeof(redshift),
        typeof(norm), typeof(velocity), typeof(something(tau, 0.0)), typeof(something(kT_init, 0.0)))
    output = Vector{T}(undef, max(length(edges) - 1, 0))
    return nei_spectrum!(output, edges, db, tau, kT_init;
        kT, abundance, redshift, norm, velocity, options...)
end

function nei_spectrum!(output, edges, db, tau, kT_init;
        kT::Real = 1.0, abundance::Real = 1.0, redshift::Real = 0.0, norm::Real = 1.0,
        velocity::Real = 0.0, thermal_broadening::Bool = false,
        abundance_table = :angr, trace_abundance = 1.0)
    options = apec_options(abundance_table, trace_abundance, thermal_broadening, NEI_INDEX)
    return evaluate_nei!(output, edges, db, options, kT, tau, kT_init, abundance;
        redshift, norm, velocity)
end

function evaluate_nei!(output, edges, db, options, kT, tau, kT_init, abundance;
        redshift, norm = 1.0, velocity)
    data = require_nei(db)
    abundances = tied_abundances(abundance, options.trace, NEI_INDEX)
    validate_spectrum_inputs(output, edges, abundances, redshift, norm, velocity)
    isfinite(kT) && kT > 0 || throw(DomainError(kT, "Plasma temperature must be positive and finite"))
    if !isnothing(kT_init) && !(isfinite(kT_init) && kT_init > 0)
        throw(DomainError(kT_init, "Initial plasma temperature must be positive and finite"))
    end
    if !isnothing(tau) && !(isfinite(tau) && tau >= 0)
        throw(DomainError(tau, "Ionization age must be nonnegative and finite"))
    end
    source_edges, centers, widths = source_grid(edges, redshift)
    lower, upper, fraction = temperature_bracket(data.temperatures, kT)
    lower_slice = nei_slice(data, lower, db.constants)
    upper_slice = lower == upper ? lower_slice : nei_slice(data, upper, db.constants)
    elements = lower == upper ? lower_slice.driver_elements :
        union(lower_slice.driver_elements, upper_slice.driver_elements)
    scales = abundance_scales(abundances, options)
    coefficients = nei_coefficients(data, elements, db.constants, scales, kT, tau, kT_init)

    fill!(output, zero(eltype(output)))
    add_nei_slice!(output, source_edges, centers, widths, lower_slice, coefficients,
        1 - fraction, data.temperatures[lower], options.thermal, velocity, db.constants)
    if lower != upper
        add_nei_slice!(output, source_edges, centers, widths, upper_slice, coefficients,
            fraction, data.temperatures[upper], options.thermal, velocity, db.constants)
    end
    output .*= 1.0e14 * norm / (1.0 + redshift)
    return output
end

function equilibrium_fraction(table::IonBalanceTable, kT, stage)
    lower, upper, fraction = temperature_bracket(table.temperatures, kT)
    return (1 - fraction) * table.equilibrium[stage, lower] + fraction * table.equilibrium[stage, upper]
end

function nei_coefficients(data, elements, constants, scales, kT, tau, kT_init)
    T = promote_type(typeof(first(scales)), typeof(kT), typeof(something(tau, 0.0)),
        typeof(something(kT_init, 0.0)))
    coefficients = zeros(T, ion_position(length(ELEMENT_NAMES), length(ELEMENT_NAMES) + 1))
    for z in elements
        stages = ion_position(z, 1):ion_position(z, z + 1)
        fractions = view(coefficients, stages)
        if !isnothing(tau) && z <= 2
            fractions[end] = 1.0
        else
            table = ion_balance_table(data, z, constants)
            if isnothing(tau)
                for stage in 1:(z + 1)
                    fractions[stage] = equilibrium_fraction(table, kT, stage)
                end
            else
                evolve_ions!(fractions, table, kT, tau, kT_init)
            end
        end
        fractions .*= scales[z]
    end
    return coefficients
end

function evolve_ions!(fractions, table::IonBalanceTable, kT, tau, kT_init)
    z = length(fractions) - 1
    lower, upper, fraction = temperature_bracket(table.temperatures, kT)
    node = fraction <= 0.5 ? lower : upper
    equilibrium = view(table.equilibrium, :, node)
    displacement = similar(fractions, z)
    modes = similar(fractions, z)
    # The neutral stage is eliminated in the eigensystem. The left vectors
    # project the remaining stages, and the right vectors reconstruct them.
    for charge in 1:z
        initial = isnothing(kT_init) ? zero(eltype(fractions)) :
            equilibrium_fraction(table, kT_init, charge + 1)
        displacement[charge] = initial - equilibrium[charge + 1]
    end
    for mode in 1:z
        amplitude = sum(charge -> table.left[(mode - 1) * z + charge, node] * displacement[charge], 1:z)
        modes[mode] = amplitude * exp(table.rates[mode, node] * tau)
    end
    for charge in 1:z
        value = equilibrium[charge + 1] + sum(mode ->
            table.right[(mode - 1) * z + charge, node] * modes[mode], 1:z)
        fractions[charge + 1] = max(zero(value), value)
    end
    ionized = sum(view(fractions, 2:(z + 1)))
    fractions[1] = max(zero(ionized), one(ionized) - ionized)
    # Remove small excursions due to roundoff in the eigenvector tables.
    if ionized > 1
        fractions ./= ionized
    end
    return fractions
end

function add_nei_slice!(output, edges, centers, widths, slice::NEITemperatureSlice, coefficients,
        weight, kT, thermal, velocity, constants)
    scaled = coefficients .* weight
    for (driver, continuum) in slice.continua
        add_continuum!(output, centers, widths, continuum, scaled[driver])
    end
    if thermal || !iszero(velocity)
        widths_fraction = line_width_fractions(kT, thermal, velocity, constants)
        add_broadened_lines!(output, edges, slice.lines, scaled, widths_fraction, nothing)
    else
        add_lines!(output, edges, slice.lines, scaled, nothing)
    end
    return nothing
end
