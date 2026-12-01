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

function integrated_dem_pair(density, p, lo, hi, t1, t2)
    halfwidth = log1p((hi - lo) / lo) / 2
    return mapreduce((a, b) -> (a[1] + b[1], a[2] + b[2]), DEM_QUADRATURE) do (x, w)
        offset = lo * expm1((1 + x) * halfwidth)
        kT = lo + offset
        value = density(kT, p)
        valid_dem_density(value) ||
            throw(DomainError(value, "The DEM at $(dem_primal(kT)) keV must be finite and nonnegative"))
        measure = (w * halfwidth * kT) * value # d(kT) = kT * d(log(kT))
        fraction = ((lo - t1) + offset) / (t2 - t1)
        return measure * (1 - fraction), measure * fraction
    end
end

function project_custom_dem(integrate, temperatures, limits, ::Type{T}) where {T}
    weights = zeros(T, length(temperatures))
    for j in 1:(length(limits) - 1)
        lo, hi = limits[j], limits[j + 1]
        # At a native node keep the moving bound in the interval on its
        # interior side. Only interval selection uses the primal value.
        first_interval = searchsortedlast(temperatures, dem_primal(lo))
        last_interval = searchsortedfirst(temperatures, dem_primal(hi)) - 1
        for i in first_interval:last_interval
            t1, t2 = temperatures[i], temperatures[i + 1]
            left = i == first_interval ? lo : t1
            right = i == last_interval ? hi : t2
            low_weight, high_weight = integrate(j, left, right, t1, t2)
            W = promote_type(eltype(weights), typeof(low_weight), typeof(high_weight))
            # A callable can return a wider type than its explicit parameters.
            W === eltype(weights) || (weights = convert(Vector{W}, weights))
            weights[i] += low_weight
            weights[i + 1] += high_weight
        end
    end
    total = sum(weights)
    valid_dem_density(total) && dem_primal(total) > 0 ||
        throw(DomainError(total, "The integrated DEM must be finite and positive"))
    weights ./= total
    return weights
end

function custom_dem_weights(db, law::DEMLaw, Tmin, Tmax, p::NamedTuple)
    lo, hi = dem_temperature_limits(db, Tmin, Tmax)
    limits = dem_limits(lo, dem_breakpoints(law.breakpoints, p), hi)
    all(valid_dem_temperature, limits) && ordered_dem_temperatures(limits) ||
        throw(ArgumentError("DEM breakpoints must be finite, strictly increasing, and inside the temperature limits"))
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
        redshift::Real = 0.0, thermal_broadening::Bool = false, velocity::Real = 0.0)
    weights = if dem isa DEMBins
        if !(isnothing(Tmin) && isnothing(Tmax) && isempty(parameters) &&
                breakpoints === () && prepare === identity)
            throw(ArgumentError("DEMBins supplies its own temperatures and weights"))
        end
        custom_dem_weights(db, dem)
    else
        law = DEMLaw(dem, breakpoints, prepare)
        custom_dem_weights(db, law, Tmin, Tmax, parameters)
    end
    kind, p = custom_dem_abundance_parameters(abundance, abundances)
    options = apec_options(abundance_table, trace_abundance, thermal_broadening)
    scales = custom_dem_abundances(kind, p, options)
    if isnothing(output)
        return evaluate_cie(edges, db, scales, options, weights; redshift, norm, velocity)
    end
    return evaluate_cie!(output, edges, db, scales, options, weights; redshift, norm, velocity)
end

"""
    cie_dem(edges, db, dem; Tmin, Tmax, parameters = (;), breakpoints = (), norm = 1.0, ...)
    cie_dem(edges, db, bins::DEMBins; norm = 1.0, ...)

Evaluate a custom CIE temperature distribution on observed energy bin edges in
keV. The result is integrated photon flux per bin. A Julia callable `dem(kT, p)`
returns the nonnegative shape of dEM/d(kT) with kT in keV and receives the named
tuple `p = parameters`. Its integral is normalized to one. The default limits
are the first and last temperatures in the loaded CIE files.

Use `breakpoints` for known sharp features, as a sorted tuple or vector of
interior temperatures or a callable `p -> (p.Tbreak,)`. An optional
`prepare(p)` runs once per trial, and its result is passed to `dem` in place of
`p`. Breakpoints always receive the original parameters.
"""
cie_dem(edges::AbstractVector, db::AtomDB, dem; kwargs...) =
    custom_dem_spectrum(nothing, edges, db, dem; kwargs...)

"""Evaluate [`cie_dem`](@ref) in a preallocated output vector."""
cie_dem!(output::AbstractVector, edges::AbstractVector, db::AtomDB, dem; kwargs...) =
    custom_dem_spectrum(output, edges, db, dem; kwargs...)
