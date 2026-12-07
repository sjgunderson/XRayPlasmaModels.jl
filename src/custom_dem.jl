# Eight-point Gauss–Legendre rule on [-1, 1].
const DEM_QUADRATURE = (
    (-0.9602898564975363, 0.1012285362903763),
    (-0.7966664774136267, 0.2223810344533745),
    (-0.5255324099163290, 0.3137066458778873),
    (-0.1834346424956498, 0.3626837833783620),
    ( 0.1834346424956498, 0.3626837833783620),
    ( 0.5255324099163290, 0.3137066458778873),
    ( 0.7966664774136267, 0.2223810344533745),
    ( 0.9602898564975363, 0.1012285362903763),
)

dem_primal(x::Real) = x
valid_dem_density(x) = x isa Real && isfinite(dem_primal(x)) && dem_primal(x) >= 0
valid_dem_temperature(x) = x isa Real && isfinite(dem_primal(x)) && dem_primal(x) > 0
ordered_dem_temperatures(ts) =
    all(i -> dem_primal(ts[i - 1]) < dem_primal(ts[i]), 2:length(ts))

"""
    DEMBins(temperatures, weights)

Specify integrated emission measure in consecutive temperature bins. Give
increasing bin edges in keV and one finite, nonnegative weight per bin.
Within a bin the differential emission measure per keV is uniform.
The weights are used relatively, with the total set by the model normalization.
"""
struct DEMBins{T<:AbstractVector,W<:AbstractVector}
    temperatures::T
    weights::W

    function DEMBins(temperatures, weights)
        edges = collect(temperatures)
        measures = collect(weights)
        length(edges) >= 2 && length(measures) == length(edges) - 1 ||
            throw(DimensionMismatch("DEMBins requires one weight per temperature bin"))
        all(valid_dem_temperature, edges) && ordered_dem_temperatures(edges) ||
            throw(ArgumentError("DEMBins edges must be positive, finite, and strictly increasing"))
        all(valid_dem_density, measures) && any(w -> dem_primal(w) > 0, measures) ||
            throw(ArgumentError("DEMBins weights must be finite and nonnegative with a positive total"))
        return new{typeof(edges),typeof(measures)}(edges, measures)
    end
end

"""
    DEMComponents(temperatures, weights)

Specify discrete plasma components with temperatures in keV and nonnegative
emission-measure weights. The sum of the weights is normalized to one.
Use the model normalization for the total.
"""
struct DEMComponents{T<:Real,W<:Real}
    temperatures::Vector{T}
    weights::Vector{W}

    function DEMComponents(temperatures, weights)
        ts, ws = collect(temperatures), collect(weights)
        length(ts) == length(ws) > 0 ||
            throw(DimensionMismatch("Supply one weight per component temperature"))
        all(valid_dem_temperature, ts) ||
            throw(ArgumentError("Component temperatures must be positive and finite"))
        all(valid_dem_density, ws) ||
            throw(ArgumentError("Component weights must be finite and nonnegative"))
        order = sortperm(ts; by = dem_primal)
        ts = dem_numeric_vector(ts[order])
        ws = normalize_dem_weights!(dem_numeric_vector(ws[order]))
        return new{eltype(ts),eltype(ws)}(ts, ws)
    end
end

function dem_numeric_vector(values)
    T = foldl((T, value) -> promote_type(T, typeof(value)), values; init = Float64)
    return convert(Vector{T}, values)
end

struct DEMLaw{F,B,P}
    density::F
    breakpoints::B
    prepare::P
end

dem_breakpoints(points::Union{AbstractVector,Tuple}, _parameters) = points
dem_breakpoints(f, parameters) = f(parameters)
dem_limits(lo, points, hi) = (lo, points..., hi)
dem_limits(lo, points::AbstractVector, hi) = vcat(lo, points, hi)

function dem_temperature_limits(db, Tmin, Tmax)
    require_cie(db)
    temperatures = db.temperatures
    length(temperatures) >= 2 ||
        throw(ArgumentError("A DEM requires at least two AtomDB CIE temperature nodes"))
    lo = something(Tmin, first(temperatures))
    hi = something(Tmax, last(temperatures))
    if !(valid_dem_temperature(lo) && valid_dem_temperature(hi) &&
            first(temperatures) <= dem_primal(lo) < dem_primal(hi) <= last(temperatures))
        throw(ArgumentError("DEM limits must satisfy $(first(temperatures)) ≤ Tmin < Tmax ≤ $(last(temperatures)) keV"))
    end
    return lo, hi
end

function dem_quadrature_point(density, p, lo, halfwidth, x, w)
    offset = lo * expm1((1 + x) * halfwidth)
    kT = lo + offset
    value = density(kT, p)
    valid_dem_density(value) ||
        throw(DomainError(value, "The DEM at $(dem_primal(kT)) keV must be finite and nonnegative"))
    return offset, (w * halfwidth * kT) * value # d(kT) = kT * d(log(kT))
end

function integrated_dem_pair(density, p, lo, hi, t1, t2)
    halfwidth = log1p((hi - lo) / lo) / 2
    return mapreduce((a, b) -> (a[1] + b[1], a[2] + b[2]), DEM_QUADRATURE) do (x, w)
        offset, measure = dem_quadrature_point(density, p, lo, halfwidth, x, w)
        fraction = ((lo - t1) + offset) / (t2 - t1)
        return measure * (1 - fraction), measure * fraction
    end
end

# A movable limit coincident with a table node belongs to the interval on
# its interior side. Interval selection uses the primal values only.
dem_intervals(temperatures, lo, hi) =
    searchsortedlast(temperatures, dem_primal(lo)):(searchsortedfirst(temperatures, dem_primal(hi)) - 1)

dem_interval_bounds(lo, hi, t1, t2) =
    (dem_primal(lo) >= t1 ? lo : t1, dem_primal(hi) <= t2 ? hi : t2)

function project_custom_dem(integrate, temperatures, limits, ::Type{T}) where {T}
    weights = zeros(T, length(temperatures))
    for j in 1:(length(limits) - 1)
        lo, hi = limits[j], limits[j + 1]
        for i in dem_intervals(temperatures, lo, hi)
            t1, t2 = temperatures[i], temperatures[i + 1]
            left, right = dem_interval_bounds(lo, hi, t1, t2)
            low_weight, high_weight = integrate(j, left, right, t1, t2)
            W = promote_type(eltype(weights), typeof(low_weight), typeof(high_weight))
            # A callable can return a wider type than its explicit parameters.
            W === eltype(weights) || (weights = convert(Vector{W}, weights))
            weights[i] += low_weight
            weights[i + 1] += high_weight
        end
    end
    return normalize_dem_weights!(weights)
end

function normalize_dem_weights!(weights)
    total = sum(weights)
    valid_dem_density(total) && dem_primal(total) > 0 ||
        throw(DomainError(total, "The integrated DEM must be finite and positive"))
    weights ./= total
    return weights
end

function custom_dem_limits(db, law::DEMLaw, Tmin, Tmax, p)
    lo, hi = dem_temperature_limits(db, Tmin, Tmax)
    limits = dem_limits(lo, dem_breakpoints(law.breakpoints, p), hi)
    all(valid_dem_temperature, limits) && ordered_dem_temperatures(limits) ||
        throw(ArgumentError("DEM breakpoints must be finite, strictly increasing, and inside the temperature limits"))
    return limits, lo, hi
end

function custom_dem_weights(db, law::DEMLaw, Tmin, Tmax, p::NamedTuple)
    limits, lo, hi = custom_dem_limits(db, law, Tmin, Tmax, p)
    state = law.prepare(p)
    parameter_types = map(value -> value isa Real ? typeof(value) : Float64, values(p))
    T = promote_type(Float64, typeof(lo), typeof(hi), parameter_types...)
    return project_custom_dem(db.temperatures, limits, T) do _, left, right, t1, t2
        integrated_dem_pair(law.density, state, left, right, t1, t2)
    end
end

function custom_dem_weights(db, bins::DEMBins)
    limits = bins.temperatures
    dem_temperature_limits(db, first(limits), last(limits))
    return project_custom_dem(db.temperatures, limits, Float64) do j, left, right, t1, t2
        width = right - left
        measure = bins.weights[j] * (width / (limits[j + 1] - limits[j]))
        # The overlapping part of the bin has a linear interpolation basis.
        fraction = ((left - t1) + width / 2) / (t2 - t1)
        return measure * (1 - fraction), measure * fraction
    end
end

function custom_dem_binning(method, continuum)
    if method === :table
        binning = something(continuum, :midpoint)
        binning in (:midpoint, :integrated) ||
            throw(ArgumentError("The table method accepts continuum=:midpoint or :integrated"))
        return binning
    elseif method === :component_temperature
        continuum in (nothing, :wavelength) ||
            throw(ArgumentError("The component-temperature method integrates the continuum in wavelength"))
        return :wavelength
    end
    throw(ArgumentError("Choose method=:table or :component_temperature"))
end

custom_dem_emission(db, dem, binning, args...) = binning === :wavelength ?
    custom_dem_components(db, dem, args...) : custom_dem_weights(db, dem, args...)

custom_dem_element(name) = name === :K ? :K_abundance : name

function custom_dem_abundance_parameters(abundance, abundances)
    if isnothing(abundances)
        return Val(:tied), (abundance = something(abundance, 1.0),)
    end
    isnothing(abundance) || throw(ArgumentError("Pass either abundance or abundances"))
    abundances isa NamedTuple || throw(ArgumentError("abundances must be a named tuple"))
    for name in keys(abundances)
        name in map(custom_dem_element, ELEMENT_NAMES) ||
            throw(ArgumentError("Unknown abundance parameter $name"))
    end
    return Val(:full), abundances
end

custom_dem_abundances(::Val{:tied}, p, options) = tied_abundances(p.abundance, options.trace)
custom_dem_abundances(::Val{:full}, p, _options) =
    map(name -> get(p, custom_dem_element(name), 1.0), ELEMENT_NAMES)

function custom_dem_spectrum(output, edges, db, dem; Tmin = nothing, Tmax = nothing,
        parameters::NamedTuple = (;), breakpoints = (), prepare = identity, norm::Real = 1.0,
        abundance = nothing, abundances = nothing, abundance_table = :angr, trace_abundance = 1.0,
        redshift::Real = 0.0, thermal_broadening::Bool = false, velocity::Real = 0.0,
        method = :table, continuum = nothing, line_profile = nothing, profile_parameters::NamedTuple = (;))
    binning = custom_dem_binning(method, continuum)
    profile = configure_line_profile(line_profile, profile_parameters, thermal_broadening, !iszero(velocity))
    emission = if dem isa Union{DEMBins,DEMComponents}
        if !(isnothing(Tmin) && isnothing(Tmax) && isempty(parameters) &&
                breakpoints === () && prepare === identity)
            throw(ArgumentError("A binned or discrete DEM supplies its own temperatures and weights"))
        end
        custom_dem_emission(db, dem, binning)
    else
        law = DEMLaw(dem, breakpoints, prepare)
        custom_dem_emission(db, law, binning, Tmin, Tmax, parameters)
    end
    kind, p = custom_dem_abundance_parameters(abundance, abundances)
    options = apec_options(abundance_table, trace_abundance, thermal_broadening)
    scales = custom_dem_abundances(kind, p, options)
    return evaluate_custom_dem!(output, edges, db, scales, options, emission; redshift, norm, velocity, binning,
        profile = prepare_line_profile(profile, profile_parameters))
end

evaluate_custom_dem!(::Nothing, edges, db, scales, options, weights::AbstractVector; kwargs...) =
    evaluate_cie(edges, db, scales, options, weights; kwargs...)
evaluate_custom_dem!(output::AbstractVector, edges, db, scales, options, weights::AbstractVector; kwargs...) =
    evaluate_cie!(output, edges, db, scales, options, weights; kwargs...)

"""
    cie_dem(edges, db, dem; Tmin, Tmax, parameters = (;), breakpoints = (), norm = 1.0, ...)
    cie_dem(edges, db, dem::Union{DEMBins,DEMComponents}; norm = 1.0, ...)

Evaluate a custom CIE temperature distribution on observed energy bin edges in
keV. The result is integrated photon flux per bin. A Julia callable `dem(kT, p)`
returns the nonnegative shape of dEM/d(kT) with kT in keV and receives the named
tuple `p = parameters`. Its integral is normalized to one. The default limits
are the first and last temperatures in the loaded CIE files.

Use `breakpoints` for known sharp features, as a sorted tuple or vector of
interior temperatures or a callable `p -> (p.Tbreak,)`. An optional
`prepare(p)` runs once per trial, and its result is passed to `dem` in place of
`p`. Breakpoints always receive the original parameters.

Use `method=:component_temperature` for thermal widths at the requested
component temperatures and wavelength-space binning. With the default
`method=:table`, pass `continuum=:integrated` for bin-integrated energy-space
continuum.

Pass `line_profile` and a named tuple of `profile_parameters` to supply a
custom intrinsic line shape. See [`LineProfile`](@ref) and
[`LineProfileDensity`](@ref) for the callback interface.
"""
cie_dem(edges::AbstractVector, db::AtomDB, dem; kwargs...) =
    custom_dem_spectrum(nothing, edges, db, dem; kwargs...)

"""Evaluate [`cie_dem`](@ref) in a preallocated output vector."""
cie_dem!(output::AbstractVector, edges::AbstractVector, db::AtomDB, dem; kwargs...) =
    custom_dem_spectrum(output, edges, db, dem; kwargs...)
