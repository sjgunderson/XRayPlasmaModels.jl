"""
    CIEInitial(kT)

Start an experimental NEI history from equilibrium at electron temperature
`kT` in keV. The history uses the AtomDB eigenvector table's equilibrium
fractions for metals and the built-in NEI convention for hydrogen and helium.
"""
struct CIEInitial{T<:Real}
    kT::T

    function CIEInitial(kT::Real)
        valid_dem_temperature(kT) ||
            throw(DomainError(kT, "The initial equilibrium temperature must be positive and finite"))
        return new{typeof(kT)}(kT)
    end
end

function checked_ion_fractions(ions::NamedTuple)
    for (element, fractions) in pairs(ions)
        z = line_atomic_number(element)
        ELEMENT_NAMES[z] === element || throw(ArgumentError("Use the element symbol $(ELEMENT_NAMES[z])"))
        fractions isa Union{Tuple,AbstractVector} && length(fractions) == z + 1 ||
            throw(ArgumentError("$element requires $(z + 1) charge-state fractions"))
        all(valid_dem_density, fractions) ||
            throw(ArgumentError("$element fractions must be finite and nonnegative"))
        abs(dem_primal(sum(fractions)) - 1) <= 1e-6 ||
            throw(ArgumentError("$element fractions must sum to one"))
    end
    return map(Tuple, ions)
end

"""
    NEIHistory(temperature, tau_end; initial = :neutral, steps = 128)

Define an experimental collisional history using a callable `temperature(tau)`
returning electron temperature in keV. Ionization age is in s cm⁻³. Set
`initial` to `:neutral` for neutral metals, [`CIEInitial`](@ref) for
equilibrium metal fractions, or a named tuple of initial charge-state fractions.
Hydrogen and helium start and remain fully ionized unless explicitly specified.
The solver uses `steps` equal age intervals with midpoint temperatures.
"""
struct NEIHistory{F,A<:Real,I}
    temperature::F
    tau_end::A
    initial::I
    steps::Int

    function NEIHistory(temperature, tau_end::Real; initial = :neutral, steps::Integer = 128)
        valid_dem_density(tau_end) || throw(DomainError(tau_end, "Ionization age must be finite and nonnegative"))
        steps > 0 || throw(ArgumentError("An NEI history needs a positive number of integration steps"))
        if initial isa NamedTuple
            initial = checked_ion_fractions(initial)
        elseif !(initial === :neutral || initial isa CIEInitial)
            throw(ArgumentError("Use :neutral, CIEInitial(kT), or a named tuple of initial ion fractions"))
        end
        return new{typeof(temperature),typeof(tau_end),typeof(initial)}(temperature, tau_end, initial, Int(steps))
    end
end

struct NEIPopulation{T<:Real,I<:NamedTuple}
    kT::T
    ions::I
    other_ions::Symbol
end

struct NEIHistorySample{H<:NEIHistory,A<:Real}
    history::H
    at_tau::A
end

"""
    NEIZone(kT; ions, other_ions = :error, weight = 1.0)
    NEIZone(history::NEIHistory; at_tau = history.tau_end, weight = 1.0)

Describe one emitting zone in an experimental custom NEI model. Supply
`ions` as a named tuple keyed by element symbol. Each tuple or vector runs
from neutral to fully stripped. Use `other_ions=:cie` for equilibrium
fractions of unspecified elements at the emitting temperature.
`weight` gives the zone's relative emission measure.
"""
struct NEIZone{S,W<:Real}
    state::S
    weight::W

    function NEIZone(state::Union{NEIPopulation,NEIHistorySample}, weight::Real)
        valid_dem_density(weight) || throw(DomainError(weight, "Zone weight must be finite and nonnegative"))
        return new{typeof(state),typeof(weight)}(state, weight)
    end
end

function NEIZone(kT::Real; ions::NamedTuple, other_ions = :error, weight::Real = 1.0)
    valid_dem_temperature(kT) || throw(DomainError(kT, "The emitting temperature must be positive and finite"))
    other_ions in (:error, :cie) || throw(ArgumentError("Use other_ions=:error or :cie"))
    return NEIZone(NEIPopulation(kT, checked_ion_fractions(ions), other_ions), weight)
end

function NEIZone(history::NEIHistory; at_tau::Real = history.tau_end, weight::Real = 1.0)
    valid_dem_density(at_tau) && dem_primal(at_tau) <= dem_primal(history.tau_end) ||
        throw(DomainError(at_tau, "The emitting ionization age must lie within the history"))
    return NEIZone(NEIHistorySample(history, at_tau), weight)
end

const FixedNEIZones = Union{NEIZone,Tuple,AbstractVector}

function custom_nei_zones(zones::FixedNEIZones, parameters)
    isempty(parameters) || throw(ArgumentError("Supply a callback to use custom NEI parameters"))
    return zones isa NEIZone ? (zones,) : zones
end

function custom_nei_zones(model, parameters)
    zones = model(parameters)
    return zones isa NEIZone ? (zones,) : zones
end

emitting_temperature(state::NEIPopulation) = state.kT
emitting_temperature(state::NEIHistorySample) = state.history.temperature(state.at_tau)

ion_fraction_type(ions::NamedTuple) = foldl(values(ions); init = Float64) do T, fractions
    promote_type(T, map(typeof, fractions)...)
end
ion_fraction_type(initial::CIEInitial) = typeof(initial.kT)
ion_fraction_type(::Symbol) = Float64
ion_fraction_type(state::NEIPopulation) = ion_fraction_type(state.ions)
ion_fraction_type(state::NEIHistorySample) = promote_type(typeof(state.at_tau),
    typeof(state.history.tau_end), ion_fraction_type(state.history.initial))

function check_nei_temperature(grid, kT, context)
    if !(valid_dem_temperature(kT) && first(grid) <= dem_primal(kT) <= last(grid))
        throw(DomainError(kT, "$context temperature must lie in [$(first(grid)), $(last(grid))] keV"))
    end
    return kT
end

function equilibrium_ions!(fractions, table, kT)
    check_nei_temperature(table.temperatures, kT, "Equilibrium")
    for stage in eachindex(fractions)
        fractions[stage] = equilibrium_fraction(table, kT, stage)
    end
    return fractions
end

function add_zone_ions!(coefficients, z, fractions, bins, scale)
    offset = ion_position(z, 1) - 1
    for (node, weight) in bins
        for stage in eachindex(fractions)
            coefficients[offset + stage, node] += weight * scale * fractions[stage]
        end
    end
    return nothing
end

function add_explicit_nei_zone!(coefficients, data, constants, state, bins, elements, scales)
    for z in elements
        iszero(scales[z]) && continue
        element = ELEMENT_NAMES[z]
        fractions = if haskey(state.ions, element)
            values = getproperty(state.ions, element)
            total = sum(values)
            map(x -> x / total, values)
        elseif state.other_ions === :cie
            table = ion_balance_table(data, z, constants)
            equilibrium_ions!(zeros(eltype(coefficients), z + 1), table, state.kT)
        else
            throw(ArgumentError("Missing ion fractions for $element. Specify them or use other_ions=:cie"))
        end
        add_zone_ions!(coefficients, z, fractions, bins, scales[z])
    end
    return nothing
end

function initial_history_ions!(fractions, initial, table, element)
    if initial isa CIEInitial
        equilibrium_ions!(fractions, table, initial.kT)
    elseif initial isa NamedTuple
        haskey(initial, element) || throw(ArgumentError("Missing initial ion fractions for $element"))
        values = getproperty(initial, element)
        total = sum(values)
        for stage in eachindex(fractions)
            fractions[stage] = values[stage] / total
        end
    else
        fractions[1] = one(eltype(fractions))
    end
    return fractions
end

function add_history_zones!(coefficients, data, constants, history, zones, indices, bins, elements, scales)
    ages = [history.tau_end * (i / history.steps) for i in 0:history.steps]
    sort!(indices; by = i -> dem_primal(zones[i].state.at_tau))
    cells = [max(1, searchsortedfirst(ages, zones[i].state.at_tau; by = dem_primal) - 1) for i in indices]
    midpoints = [ages[j] + (ages[j + 1] - ages[j]) / 2 for j in 1:last(cells)]
    temperatures = map(history.temperature, midpoints)
    initial = history.initial
    for z in unique(z for i in indices for z in elements[i])
        iszero(scales[z]) && continue
        element = ELEMENT_NAMES[z]
        fractions = zeros(eltype(coefficients), z + 1)
        if z <= 2 && !(initial isa NamedTuple && haskey(initial, element))
            fractions[end] = one(eltype(fractions))
            for i in indices
                z in elements[i] && add_zone_ions!(coefficients, z, fractions, bins[i], scales[z])
            end
            continue
        end
        table = ion_balance_table(data, z, constants)
        initial_history_ions!(fractions, initial, table, element)
        displacement, modes = similar(fractions, z), similar(fractions, z)
        sample = similar(fractions)
        current = 1
        for (i, cell) in zip(indices, cells)
            z in elements[i] || continue
            # Advance the shared trajectory once. Partial-cell samples leave
            # the state at the start of the current cell intact.
            while current < cell
                advance_custom_nei!(fractions, table, temperatures[current],
                    ages[current + 1] - ages[current], displacement, modes)
                current += 1
            end
            copyto!(sample, fractions)
            advance_custom_nei!(sample, table, temperatures[cell],
                zones[i].state.at_tau - ages[cell], displacement, modes)
            add_zone_ions!(coefficients, z, sample, bins[i], scales[z])
        end
    end
    return nothing
end

function advance_custom_nei!(fractions, table, kT, duration, displacement, modes)
    iszero(duration) && return fractions
    check_nei_temperature(table.temperatures, kT, "History")
    return advance_ions!(fractions, table, dem_primal(kT), duration, displacement, modes)
end

function custom_nei_emission_nodes(data, constants, zones, temperatures, total)
    bins = map(zones, temperatures) do zone, kT
        check_nei_temperature(data.temperatures, kT, "Emitting")
        lo, hi, fraction = component_temperature_bracket(data.temperatures, kT)
        weight = zone.weight / total
        return filter(pair -> !iszero(last(pair)), ((lo, weight * (1 - fraction)), (hi, weight * fraction)))
    end
    indices = sort!(unique(node for bin in bins for (node, _) in bin))
    slices = Dict(node => nei_slice(data, node, constants) for node in indices)
    elements = map(bin -> unique(z for (node, _) in bin for z in slices[node].driver_elements), bins)
    return bins, indices, slices, elements
end

function evaluate_custom_nei!(output, edges, db, options, abundances, model, parameters;
        redshift, norm = 1.0, velocity, profile = nothing)
    data = require_nei(db)
    states = custom_nei_zones(model, parameters)
    states isa Union{Tuple,AbstractVector} && all(zone -> zone isa NEIZone, states) ||
        throw(ArgumentError("A custom NEI model must return a NEIZone or a tuple or vector of NEIZones"))
    zones = filter(zone -> !iszero(zone.weight), states)
    isempty(zones) && throw(ArgumentError("A custom NEI model needs a positive total emission measure"))
    total = sum(zone -> zone.weight, zones)
    valid_dem_density(total) && dem_primal(total) > 0 ||
        throw(DomainError(total, "The total zone weight must be finite and positive"))
    temperatures = map(zone -> emitting_temperature(zone.state), zones)
    T = promote_type(Float64, eltype(edges), typeof(redshift), typeof(norm), typeof(velocity), profile_parameter_type(profile),
        map(typeof, abundances)...)
    for (zone, kT) in zip(zones, temperatures)
        T = promote_type(T, typeof(kT), typeof(zone.weight), ion_fraction_type(zone.state))
    end
    if isnothing(output)
        output = Vector{T}(undef, max(0, length(edges) - 1))
    end
    validate_spectrum_inputs(output, edges, abundances, redshift, norm, velocity)
    source_edges, centers, widths = source_grid(edges, redshift)
    bins, indices, slices, elements = custom_nei_emission_nodes(data, db.constants, zones, temperatures, total)
    scales = abundance_scales(abundances, options)
    coefficients = zeros(T, ion_position(length(ELEMENT_NAMES), length(ELEMENT_NAMES) + 1), length(data.temperatures))
    histories = IdDict{NEIHistory,Vector{Int}}()
    for (i, zone) in enumerate(zones)
        state = zone.state
        if state isa NEIPopulation
            add_explicit_nei_zone!(coefficients, data, db.constants, state, bins[i], elements[i], scales)
        else
            push!(get!(() -> Int[], histories, state.history), i)
        end
    end
    for (history, samples) in histories
        add_history_zones!(coefficients, data, db.constants, history, zones, samples, bins, elements, scales)
    end
    fill!(output, zero(eltype(output)))
    for i in indices
        add_nei_slice!(output, source_edges, centers, widths, slices[i], view(coefficients, :, i),
            1.0, data.temperatures[i], options.thermal, velocity, db.constants; profile)
    end
    output .*= 1e14 * norm / (1 + redshift)
    return output
end

custom_nei_abundances(::Val{:tied}, parameters, options) =
    nei_abundances(Val(:tied), (parameters.abundance,), options)
custom_nei_abundances(::Val{:full}, parameters, options) =
    custom_dem_abundances(Val(:full), parameters, options)

function custom_nei_spectrum(output, edges, db, model; parameters::NamedTuple = (;),
        abundance = nothing, abundances = nothing, abundance_table = :angr, trace_abundance = nothing,
        thermal_broadening::Bool = false, velocity::Real = 0.0, redshift::Real = 0.0, norm::Real = 1.0,
        line_profile = nothing, profile_parameters::NamedTuple = (;))
    profile = configure_line_profile(line_profile, profile_parameters, thermal_broadening, !iszero(velocity))
    kind, values = custom_dem_abundance_parameters(abundance, abundances)
    options = nei_options(kind, abundance_table, trace_abundance, thermal_broadening)
    scales = custom_nei_abundances(kind, values, options)
    return evaluate_custom_nei!(output, edges, db, options, scales, model, parameters;
        redshift, norm, velocity, profile = prepare_line_profile(profile, profile_parameters))
end

"""
    custom_nei(edges, db, model; parameters = (;), norm = 1.0, ...)

Evaluate an experimental custom NEI spectrum in integrated photon flux per bin.
Pass a Julia callable `model(p)` returning one or more [`NEIZone`](@ref) values,
or pass fixed zones directly. Zone weights are relative and `norm` sets the
total plasma normalization. The interface will be further updated.

Pass `line_profile` and a named tuple of `profile_parameters` to supply a
custom intrinsic line shape. See [`LineProfile`](@ref) and
[`LineProfileDensity`](@ref) for the callback interface.
"""
custom_nei(edges::AbstractVector, db::AtomDB, model; kwargs...) =
    custom_nei_spectrum(nothing, edges, db, model; kwargs...)

"""Write [`custom_nei`](@ref) into a preallocated flux vector."""
custom_nei!(output::AbstractVector, edges::AbstractVector, db::AtomDB, model; kwargs...) =
    custom_nei_spectrum(output, edges, db, model; kwargs...)
