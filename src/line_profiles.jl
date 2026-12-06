abstract type AbstractLineProfile end

"""
    LineProfile(cdf; support = (-1.0, Inf), prepare = identity)

Use a normalized cumulative distribution `cdf(x, line, p)` for an emission
line, where x = (λ - λ₀)/λ₀ in the source frame. The line context exposes
`energy` (keV), `wavelength` (Å), `atomic_number`, `atomic_mass` (u), and
`kT` (keV).

Give the support as (lower, upper) in x, or as a callable `support(p)` or
`support(line, p)`.
The cumulative mass is taken to be zero at and below the lower limit and one
at and above the upper limit. All callbacks receive the result of
`prepare(profile_parameters)`, which is called once per spectrum.
"""
struct LineProfile{F,S,P} <: AbstractLineProfile
    cdf::F
    support::S
    prepare::P
end

LineProfile(cdf; support = (-1.0, Inf), prepare = identity) =
    LineProfile(cdf, support, prepare)

"""
    LineProfileDensity(density; support = (-1.0, Inf), breakpoints = (),
                       prepare = identity, rtol = 1e-7)

Numerically integrate the nonnegative callable `density(x, line, p)` in
source-frame fractional wavelength. The density is normalized over its full
support, including any flux outside the model grid. The optional breakpoints
are a sorted tuple or vector of offsets strictly inside the support, or a
callable `breakpoints(line, p)` returning those offsets. See [`LineProfile`](@ref)
for the line context and the support and preparation callbacks.
"""
struct LineProfileDensity{F,S,B,P,R<:Real} <: AbstractLineProfile
    density::F
    support::S
    breakpoints::B
    prepare::P
    rtol::R
end

function LineProfileDensity(density; support = (-1.0, Inf), breakpoints = (),
        prepare = identity, rtol::Real = 1e-7)
    isfinite(rtol) && 0 < rtol < 1 ||
        throw(DomainError(rtol, "Line profile quadrature rtol must be between zero and one"))
    return LineProfileDensity(density, support, breakpoints, prepare, rtol)
end

struct LineProfileContext{E,W,T}
    energy::E
    wavelength::W
    atomic_number::Int
    atomic_mass::Float64
    kT::T
end

struct PreparedLineProfile{S,P,B,T}
    profile::S
    state::P
    support::B
    parameter_type::Type{T}
end

line_profile_config(profile::Union{Nothing,AbstractLineProfile}) = profile
line_profile_config(cdf) = LineProfile(cdf)

function configure_line_profile(profile, parameters, thermal, has_velocity)
    if isnothing(profile)
        isempty(parameters) || throw(ArgumentError("profile_parameters requires a line_profile"))
    elseif thermal || has_velocity
        throw(ArgumentError("A custom line profile replaces thermal and velocity broadening"))
    end
    return line_profile_config(profile)
end

prepare_line_profile(::Nothing, _) = nothing
function prepare_line_profile(profile::AbstractLineProfile, parameters)
    state = profile.prepare(parameters)
    support = profile.support
    if support isa Tuple
        support = check_profile_support(support)
    elseif applicable(support, state)
        support = check_profile_support(support(state))
    end
    T = promote_type(Float64, map(value -> value isa Real ? typeof(value) : Float64, values(parameters))...)
    return PreparedLineProfile(profile, state, support, T)
end

profile_parameter_type(::Nothing) = Float64
profile_parameter_type(profile::PreparedLineProfile) = profile.parameter_type

profile_option(option::Union{Tuple,AbstractVector}, _line, _p) = option
profile_option(option, line, p) = option(line, p)

function check_profile_support(support)
    support isa Tuple{Real,Real} ||
        throw(ArgumentError("Line profile support must be a pair of fractional wavelength offsets"))
    lo, hi = support
    -1 <= dem_primal(lo) < dem_primal(hi) ||
        throw(DomainError(support, "Line profile support must be increasing and start at or above -1"))
    return support
end

function checked_profile_value(value, upper, description)
    if !(value isa Real && isfinite(dem_primal(value)) && 0 <= dem_primal(value) <= upper)
        throw(DomainError(value, description))
    end
    return value
end

function profile_density_integral(density, lo, hi, rtol)
    # Integrate on a fixed real interval. The map inside the integrand keeps
    # derivatives of moving support, breakpoints, and energy-bin boundaries.
    origin = float(dem_primal(lo))
    integrand = if isinf(dem_primal(hi))
        t -> density(lo + t / (1 - t)) / (1 - t)^2
    else
        span = hi - lo
        t -> span * density(lo + t * span)
    end
    value, error = quadgk(integrand, zero(origin), one(origin); rtol, norm = x -> abs(dem_primal(x)))
    error <= rtol * abs(dem_primal(value)) ||
        throw(DomainError(error, "Line profile density quadrature did not reach its requested tolerance"))
    return value
end

function profile_density_area(density, lo, hi, breaks, rtol)
    points = filter(x -> dem_primal(lo) < dem_primal(x) < dem_primal(hi), breaks)
    edges = (lo, points..., hi)
    return sum(i -> profile_density_integral(density, edges[i], edges[i + 1], rtol), 1:(length(edges) - 1))
end

struct CumulativeLineMass{F}
    cdf::F
end

function line_mass_integrator(profile::LineProfile, line, state, lo, hi)
    function cumulative(x)
        dem_primal(x) <= dem_primal(lo) && return zero(x)
        dem_primal(x) >= dem_primal(hi) && return one(x)
        return checked_profile_value(profile.cdf(x, line, state), 1, "Line profile CDF must be in [0, 1]")
    end
    return CumulativeLineMass(cumulative)
end

function line_mass_integrator(profile::LineProfileDensity, line, state, lo, hi)
    breaks = profile_option(profile.breakpoints, line, state)
    (breaks isa Union{Tuple,AbstractVector} &&
        all(x -> x isa Real && dem_primal(lo) < dem_primal(x) < dem_primal(hi), breaks) &&
        all(i -> dem_primal(breaks[i - 1]) < dem_primal(breaks[i]), 2:length(breaks))) ||
        throw(ArgumentError("Line profile breakpoints must be strictly increasing inside the support"))
    density(x) = checked_profile_value(profile.density(x, line, state), Inf,
        "Line profile density must be finite and nonnegative")
    total = profile_density_area(density, lo, hi, breaks, profile.rtol)
    isfinite(dem_primal(total)) && dem_primal(total) > 0 ||
        throw(DomainError(total, "Integrated line profile density must be finite and positive"))
    function fraction(left, right)
        a = dem_primal(left) < dem_primal(lo) ? lo : left
        b = dem_primal(right) > dem_primal(hi) ? hi : right
        dem_primal(a) < dem_primal(b) || return zero(total)
        return profile_density_area(density, a, b, breaks, profile.rtol) / total
    end
    return fraction
end

initial_line_mass(f::CumulativeLineMass, x) = f.cdf(x)
initial_line_mass(_f, _x) = nothing

function line_interval_mass(f::CumulativeLineMass, _lo, hi, previous)
    current = f.cdf(hi)
    fraction = checked_profile_value(current - previous, 1, "Line profile CDF must be nondecreasing")
    return fraction, current
end

line_interval_mass(f, lo, hi, _previous) = f(lo, hi), nothing

profile_center_limits(edges, lo, hi, ::Val{:energy}) = first(edges) * (1 + lo), last(edges) * (1 + hi)
profile_center_limits(edges, lo, hi, ::Val{:wavelength}) = first(edges) / (1 + hi), last(edges) / (1 + lo)
profile_bin_limits(center, lo, hi, ::Val{:energy}) = center / (1 + hi), center / (1 + lo)
profile_bin_limits(center, lo, hi, ::Val{:wavelength}) = center * (1 + lo), center * (1 + hi)

function profile_offset(edge, center, ::Val{:energy})
    iszero(dem_primal(edge)) && return oftype(edge, Inf)
    return (center - edge) / edge
end
function profile_offset(edge, center, ::Val{:wavelength})
    isinf(dem_primal(edge)) && return oftype(edge, Inf)
    return (edge - center) / center
end

# Energy bins run in the reverse order of increasing wavelength.
profile_bin_order(first, last, ::Val{:energy}) = (last:-1:first, last + 1, 0)
profile_bin_order(first, last, ::Val{:wavelength}) = (first:last, first, 1)

profile_context(center, z, kT, hc, ::Val{:energy}) =
    LineProfileContext(center, hc / center, Int(z), ATOMIC_MASSES[z], kT)
profile_context(center, z, kT, hc, ::Val{:wavelength}) =
    LineProfileContext(hc / center, center, Int(z), ATOMIC_MASSES[z], kT)

function add_profiled_lines!(output, edges, lines, coefficients, columns, kT, constants,
        prepared::PreparedLineProfile, coordinate; offgrid_wings = true)
    centers, elements, drivers = line_centers(lines), line_elements(lines), line_drivers(lines)
    profile, state = prepared.profile, prepared.state
    support = prepared.support
    first_center, last_center = if !offgrid_wings
        first(edges), last(edges)
    elseif support isa Tuple
        profile_center_limits(edges, map(dem_primal, support)..., coordinate)
    else
        -Inf, Inf
    end
    first_line = searchsortedfirst(centers, dem_primal(first_center))
    last_line = searchsortedlast(centers, dem_primal(last_center))
    @inbounds for j in first_line:last_line
        strength = coefficients[drivers[j]] * synthesis_line_emissivity(lines, j)
        iszero(strength) && continue
        center, z = centers[j], elements[j]
        line = profile_context(center, z, kT, constants.kev_angstrom, coordinate)
        lo, hi = support isa Tuple ? support : check_profile_support(profile_option(support, line, state))
        bin_lo, bin_hi = profile_bin_limits(center, dem_primal(lo), dem_primal(hi), coordinate)
        first_bin = max(1, searchsortedlast(edges, bin_lo; by = dem_primal))
        last_bin = min(size(output, 1), searchsortedfirst(edges, bin_hi; by = dem_primal) - 1)
        first_bin > last_bin && continue
        integrate = line_mass_integrator(profile, line, state, lo, hi)
        bins, first_edge, offset = profile_bin_order(first_bin, last_bin, coordinate)
        left = profile_offset(edges[first_edge], center, coordinate)
        previous = initial_line_mass(integrate, left)
        column = spectrum_column_index(columns, z)
        for i in bins
            right = profile_offset(edges[i + offset], center, coordinate)
            fraction, previous = line_interval_mass(integrate, left, right, previous)
            output[i, column] += strength * fraction
            left = right
        end
    end
    return nothing
end
