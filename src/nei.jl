const NEI_METALS = (6, 7, 8, 10, 12, 14, 16, 18, 20, 26, 28)
const NEI_VARIABLE_ELEMENTS = (2, NEI_METALS...)
const NEI_VARIABLE_NAMES = map(z -> ELEMENT_NAMES[z], NEI_VARIABLE_ELEMENTS)
const NEI_INDEX = element_indices(NEI_VARIABLE_ELEMENTS)

# Evaluator, constructor, fit model type, ionization history, abundances, broadening.
const NEI_VARIANTS = (
    (:nei, :Nei, :NeiModel, :ionizing, :tied, false),
    (:vnei, :Vnei, :VneiModel, :ionizing, :partial, false),
    (:vvnei, :Vvnei, :VvneiModel, :ionizing, :full, false),
    (:bnei, :Bnei, :BneiModel, :ionizing, :tied, true),
    (:bvnei, :Bvnei, :BvneiModel, :ionizing, :partial, true),
    (:bvvnei, :Bvvnei, :BvvneiModel, :ionizing, :full, true),
    (:rnei, :Rnei, :RneiModel, :recombining, :tied, false),
    (:vrnei, :Vrnei, :VrneiModel, :recombining, :partial, false),
    (:vvrnei, :Vvrnei, :VvrneiModel, :recombining, :full, false),
    (:brnei, :Brnei, :BrneiModel, :recombining, :tied, true),
    (:bvrnei, :Bvrnei, :BvrneiModel, :recombining, :partial, true),
    (:bvvrnei, :Bvvrnei, :BvvrneiModel, :recombining, :full, true),
    (:gnei, :Gnei, :GneiModel, :generalized, :tied, false),
    (:vgnei, :Vgnei, :VgneiModel, :generalized, :partial, false),
    (:vvgnei, :Vvgnei, :VvgneiModel, :generalized, :full, false),
    (:bgnei, :Bgnei, :BgneiModel, :generalized, :tied, true),
    (:bvgnei, :Bvgnei, :BvgneiModel, :generalized, :partial, true),
    (:bvvgnei, :Bvvgnei, :BvvgneiModel, :generalized, :full, true),
    (:pshock, :Pshock, :PshockModel, :plane_shock, :tied, false),
    (:vpshock, :Vpshock, :VpshockModel, :plane_shock, :partial, false),
    (:vvpshock, :Vvpshock, :VvpshockModel, :plane_shock, :full, false),
    (:bpshock, :Bpshock, :BpshockModel, :plane_shock, :tied, true),
    (:bvpshock, :Bvpshock, :BvpshockModel, :plane_shock, :partial, true),
    (:bvvpshock, :Bvvpshock, :BvvpshockModel, :plane_shock, :full, true),
    (:npshock, :Npshock, :NpshockModel, :nonuniform_shock, :tied, false),
    (:vnpshock, :Vnpshock, :VnpshockModel, :nonuniform_shock, :partial, false),
    (:vvnpshock, :Vvnpshock, :VvnpshockModel, :nonuniform_shock, :full, false),
    (:bnpshock, :Bnpshock, :BnpshockModel, :nonuniform_shock, :tied, true),
    (:bvnpshock, :Bvnpshock, :BvnpshockModel, :nonuniform_shock, :partial, true),
    (:bvvnpshock, :Bvvnpshock, :BvvnpshockModel, :nonuniform_shock, :full, true),
    (:sedov, :Sedov, :SedovModel, :sedov, :tied, false),
    (:vsedov, :Vsedov, :VsedovModel, :sedov, :partial, false),
    (:vvsedov, :Vvsedov, :VvsedovModel, :sedov, :full, false),
    (:bsedov, :Bsedov, :BsedovModel, :sedov, :tied, true),
    (:bvsedov, :Bvsedov, :BvsedovModel, :sedov, :partial, true),
    (:bvvsedov, :Bvvsedov, :BvvsedovModel, :sedov, :full, true),
    (:equil, :Equil, :EquilModel, :equilibrium, :tied, false),
    (:vequil, :Vequil, :VequilModel, :equilibrium, :equil_partial, false),
    (:bequil, :Bequil, :BequilModel, :equilibrium, :tied, true),
    (:bvequil, :Bvequil, :BvequilModel, :equilibrium, :equil_partial, true),
)

nei_abundance_names(::Val{:tied}) = (:abundance,)
nei_abundance_names(::Val{:partial}) = (:H, NEI_VARIABLE_NAMES...)
nei_abundance_names(::Val{:equil_partial}) = NEI_VARIABLE_NAMES
nei_abundance_names(::Val{:full}) = ELEMENT_NAMES

nei_abundances(::Val{:tied}, values, options) =
    tied_abundances(only(values), options.trace, NEI_INDEX)
nei_abundances(::Val{:partial}, values, options) =
    partial_abundances(Base.tail(values), options.trace, NEI_INDEX; hydrogen = first(values))
nei_abundances(::Val{:equil_partial}, values, options) =
    partial_abundances(values, options.trace, NEI_INDEX)
nei_abundances(::Val{:full}, values, _options) = values

function nei_options(mode, abundance_table, trace_abundance, thermal_broadening)
    if mode isa Val{:full} && !isnothing(trace_abundance)
        throw(ArgumentError("Use per-element abundances for the full NEI variants"))
    end
    return apec_options(abundance_table, something(trace_abundance, 1.0), thermal_broadening, NEI_INDEX)
end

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

for (evaluator, _, _, family, mode, broadened) in NEI_VARIANTS
    evaluator in (:nei, :rnei, :equil) && continue
    kind = Val(mode)
    if family === :ionizing
        @eval function $evaluator(edges, db::AtomDB; tau::Real = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            return nei_spectrum(edges, db, tau, nothing, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :recombining
        @eval function $evaluator(edges, db::AtomDB; kT_init::Real = 2.0, tau::Real = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            return nei_spectrum(edges, db, tau, kT_init, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :generalized
        @eval function $evaluator(edges, db::AtomDB; tau::Real = 1e11, kT_ave::Real = 1.0,
                thermal_broadening::Bool = $broadened, options...)
            return nei_spectrum(edges, db, tau, nothing, $kind, $broadened, kT_ave;
                thermal_broadening, options...)
        end
    elseif family === :plane_shock
        @eval function $evaluator(edges, db::AtomDB; tau_low::Real = 0.0, tau_high::Real = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            tau = pshock_ages(tau_low, tau_high)
            return nei_spectrum(edges, db, tau, nothing, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :nonuniform_shock
        @eval function $evaluator(edges, db::AtomDB; kT_e::Real = 0.5,
                tau_low::Real = 0.0, tau_high::Real = 1e11, thermal_broadening::Bool = $broadened, options...)
            history = NpshockHistory(kT_e, tau_low, tau_high)
            return nei_spectrum(edges, db, history, nothing, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :sedov
        @eval function $evaluator(edges, db::AtomDB; kT_e::Real = 0.5, tau::Real = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            history = SedovHistory(kT_e, tau)
            return nei_spectrum(edges, db, history, nothing, $kind, $broadened; thermal_broadening, options...)
        end
    else
        @eval function $evaluator(edges, db::AtomDB; thermal_broadening::Bool = $broadened, options...)
            return nei_spectrum(edges, db, nothing, nothing, $kind, $broadened; thermal_broadening, options...)
        end
    end
end

@doc """
    gnei(edges, db::AtomDB; kT=1.0, tau=1e11, kT_ave=1.0, ...)

Evaluate a generalized ionizing NEI spectrum. The ion populations evolve at
the ionization-age-averaged temperature `kT_ave`, and `kT` sets the
emissivity and any thermal line broadening. Both temperatures are in keV.
""" gnei

"""In-place form of [`gnei`](@ref), with the output array as its first argument."""
gnei!(output, edges, db::AtomDB; tau::Real = 1e11, kT_ave::Real = 1.0, options...) =
    nei_spectrum!(output, edges, db, tau, nothing, kT_ave; options...)

@doc """
    pshock(edges, db::AtomDB; kT=1.0, tau_low=0.0, tau_high=1e11, ...)

Evaluate a constant-temperature plane-parallel shock with uniform emission
measure per unit ionization age between `tau_low` and `tau_high` (s cm⁻³).
Equal bounds give the single-age `nei` spectrum.
""" pshock

"""In-place form of [`pshock`](@ref), with the output array as its first argument."""
function pshock!(output, edges, db::AtomDB; tau_low::Real = 0.0, tau_high::Real = 1e11, options...)
    return nei_spectrum!(output, edges, db, pshock_ages(tau_low, tau_high), nothing; options...)
end

struct ShockAgeGrid{T<:Real}
    ages::Vector{T}
    weights::Vector{T}
end

function pshock_ages(tau_low, tau_high; linear_bins = 40)
    lower, upper = promote(tau_low + 0.0, tau_high + 0.0)
    if !(isfinite(lower) && isfinite(upper) && 0 <= lower <= upper)
        throw(DomainError((tau_low, tau_high), "Shock ages must be finite and satisfy 0 <= tau_low <= tau_high"))
    end
    lower == upper && return lower + (upper - lower) / 2

    span = upper - lower
    # The zero-lower-bound grid uses a first bin from zero to 1e8 s cm⁻³,
    # followed by logarithmic bins. Other intervals use equal-width bins.
    edges = if lower == 0 && upper > 1e8
        step = log(upper / 1e8) / 199
        [lower; [1e8 * exp(i * step) for i in 0:199]]
    else
        [lower + span * (i / linear_bins) for i in 0:linear_bins]
    end
    edges[end] = upper
    widths = diff(edges)
    ages = [edges[i] + widths[i] / 2 for i in eachindex(widths)]
    widths ./= span
    return ShockAgeGrid(ages, widths)
end

nei_age_type(tau) = typeof(something(tau, 0.0))
nei_age_type(::ShockAgeGrid{T}) where {T} = T

nei_mode_decay(rate, tau::Real) = exp(rate * tau)

function nei_mode_decay(rate, grid::ShockAgeGrid)
    # Ion populations are linear in the evolved eigenmode amplitudes.
    return sum(i -> grid.weights[i] * exp(rate * grid.ages[i]), eachindex(grid.ages))
end

function require_nei(db::AtomDB)
    data = db.nei
    isnothing(data) && throw(ArgumentError("This model requires AtomDB NEI line, continuum, and eigenvector files"))
    return data
end

function nei_velocity_option(broadened, velocity)
    if !broadened && !isnothing(velocity)
        throw(ArgumentError("Use a B variant of an NEI model to set velocity"))
    end
    return something(velocity, 0.0)
end

function nei_spectrum(edges, db, tau, kT_init, mode::Val = Val(:tied), broadened = false, kT_ave = nothing;
        kT::Real = 1.0, redshift::Real = 0.0, norm::Real = 1.0,
        velocity::Union{Nothing,Real} = nothing, thermal_broadening::Bool = false,
        abundance_table = :angr, trace_abundance = nothing, elements...)
    velocity = nei_velocity_option(broadened, velocity)
    options = nei_options(mode, abundance_table, trace_abundance, thermal_broadening)
    values = element_parameters(elements, nei_abundance_names(mode))
    abundances = nei_abundances(mode, values, options)
    kT_ion = something(kT_ave, kT)
    T = promote_type(Float64, eltype(edges), typeof(kT), typeof(kT_ion), typeof(redshift), typeof(norm),
        typeof(velocity), nei_age_type(tau), typeof(something(kT_init, 0.0)),
        map(typeof, abundances)...)
    output = Vector{T}(undef, max(length(edges) - 1, 0))
    return evaluate_nei!(output, edges, db, options, kT, tau, kT_init, abundances;
        redshift, norm, velocity, kT_ion)
end

function nei_spectrum!(output, edges, db, tau, kT_init, kT_ave = nothing;
        kT::Real = 1.0, abundance::Real = 1.0, redshift::Real = 0.0, norm::Real = 1.0,
        thermal_broadening::Bool = false, abundance_table = :angr, trace_abundance = 1.0)
    options = nei_options(Val(:tied), abundance_table, trace_abundance, thermal_broadening)
    abundances = nei_abundances(Val(:tied), (abundance,), options)
    return evaluate_nei!(output, edges, db, options, kT, tau, kT_init, abundances;
        redshift, norm, velocity = 0.0, kT_ion = something(kT_ave, kT))
end

function evaluate_nei!(output, edges, db, options, kT, tau, kT_init, abundances;
        redshift, norm = 1.0, velocity, kT_ion = kT, rs_column = nothing)
    data = require_nei(db)
    validate_spectrum_inputs(output, edges, abundances, redshift, norm, velocity)
    isfinite(kT) && kT > 0 || throw(DomainError(kT, "Plasma temperature must be positive and finite"))
    if !isnothing(kT_init) && !(isfinite(kT_init) && kT_init > 0)
        throw(DomainError(kT_init, "Initial plasma temperature must be positive and finite"))
    end
    if !(isfinite(kT_ion) && kT_ion > 0)
        throw(DomainError(kT_ion, "Ionization temperature must be positive and finite"))
    end
    if tau isa Real && !(isfinite(tau) && tau >= 0)
        throw(DomainError(tau, "Ionization age must be nonnegative and finite"))
    end
    source_edges, centers, widths = source_grid(edges, redshift)
    lower, upper, fraction = temperature_bracket(data.temperatures, kT)
    lower_slice = nei_slice(data, lower, db.constants)
    upper_slice = lower == upper ? lower_slice : nei_slice(data, upper, db.constants)
    elements = lower == upper ? lower_slice.driver_elements :
        union(lower_slice.driver_elements, upper_slice.driver_elements)
    lower_resonance = upper_resonance = nothing
    if !isnothing(rs_column)
        lower_resonance = temperature_resonance_lines(data, lower, lower_slice.lines, db.constants)
        upper_resonance = lower == upper ? lower_resonance :
            temperature_resonance_lines(data, upper, upper_slice.lines, db.constants)
        elements = union(elements, lower_resonance.elements, upper_resonance.elements)
    end
    scales = abundance_scales(abundances, options)
    coefficients = nei_coefficients(data, elements, db.constants, scales, kT_ion, tau, kT_init)

    fill!(output, zero(eltype(output)))
    add_nei_slice!(output, source_edges, centers, widths, lower_slice, coefficients,
        1 - fraction, data.temperatures[lower], options.thermal, velocity, db.constants;
        resonance = lower_resonance, rs_column)
    if lower != upper
        add_nei_slice!(output, source_edges, centers, widths, upper_slice, coefficients,
            fraction, data.temperatures[upper], options.thermal, velocity, db.constants;
            resonance = upper_resonance, rs_column)
    end
    output .*= 1.0e14 * norm / (1.0 + redshift)
    return output
end

function equilibrium_fraction(table::IonBalanceTable, kT, stage)
    lower, upper, fraction = temperature_bracket(table.temperatures, kT)
    return (1 - fraction) * table.equilibrium[stage, lower] + fraction * table.equilibrium[stage, upper]
end

function nei_coefficients(data, elements, constants, scales, kT, tau, kT_init)
    T = promote_type(typeof(first(scales)), typeof(kT), nei_age_type(tau),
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

function ion_temperature_node(table::IonBalanceTable, kT)
    lower, upper, fraction = temperature_bracket(table.temperatures, kT)
    return fraction <= 0.5 ? lower : upper
end

function evolve_ions!(fractions, table::IonBalanceTable, kT, tau, kT_init)
    z = length(fractions) - 1
    node = ion_temperature_node(table, kT)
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
    return propagate_ion_modes!(fractions, table, node, tau, equilibrium, displacement, modes)
end

function propagate_ion_modes!(fractions, table::IonBalanceTable, node, tau, equilibrium, displacement, modes)
    z = length(fractions) - 1
    for mode in 1:z
        amplitude = sum(charge -> table.left[(mode - 1) * z + charge, node] * displacement[charge], 1:z)
        modes[mode] = amplitude * nei_mode_decay(table.rates[mode, node], tau)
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

function advance_ions!(fractions, table, kT, duration, displacement, modes)
    iszero(duration) && return fractions
    node = ion_temperature_node(table, kT)
    equilibrium = view(table.equilibrium, :, node)
    for charge in eachindex(displacement)
        displacement[charge] = fractions[charge + 1] - equilibrium[charge + 1]
    end
    return propagate_ion_modes!(fractions, table, node, duration, equilibrium, displacement, modes)
end

function add_nei_slice!(output, edges, centers, widths, slice::NEITemperatureSlice, coefficients,
        weight, kT, thermal, velocity, constants; resonance = nothing, rs_column = nothing, profile = nothing)
    scaled = coefficients .* weight
    for (driver, continuum) in slice.continua
        add_continuum!(output, centers, widths, continuum, scaled[driver])
    end
    if !isnothing(profile)
        add_profiled_lines!(output, edges, slice.lines, scaled, nothing, kT, constants, profile, Val(:energy))
    elseif thermal || !iszero(velocity)
        widths_fraction = line_width_fractions(kT, thermal, velocity, constants)
        add_broadened_lines!(output, edges, slice.lines, scaled, widths_fraction, nothing)
        if !isnothing(resonance)
            subtract_resonance!(output, edges, slice.lines, resonance, scaled, widths_fraction,
                    constants, rs_column) do z, stage
                # Opacity uses the emitting ion and the full plasma column at every emissivity node.
                return XSPEC_ABUNDANCES.angr[z] * coefficients[ion_position(Int(z), Int(stage))]
            end
        end
    else
        add_lines!(output, edges, slice.lines, scaled, nothing)
    end
    return nothing
end
