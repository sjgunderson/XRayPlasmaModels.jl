const REFLECT_ELECTRON_ENERGY = 511.0  # keV, as used for the XSPEC kernel
const REFLECT_MIN_X = 2e-4
const REFLECT_BLEND_LO = 0.01957
const REFLECT_BLEND_HI = 0.02348
const REFLECT_OPACITY_ANCHOR = 0.01947
const REFLECT_MIN_Y = 0.03333
const REFLECT_ELECTRONS_PER_H = 1.21
const REFLECT_SUBSHELL_L = (0, 0, 1, 0, 1, 2, 0)

struct ReflectOptions
    abundances::NTuple{30,Float64}
    precision::Float64
    max_energy::Float64
end

function reflect_options(abundance_table, precision, max_energy)
    0 < precision < 1 || throw(DomainError(precision, "Reflection precision must be between zero and one"))
    max_energy > 0 || throw(DomainError(max_energy, "Maximum reflection energy must be positive"))
    return ReflectOptions(Tuple(solar_abundances(abundance_table)), precision, max_energy)
end

"""
    reflect(edges, flux; rel_refl=0.0, redshift=0.0, abundance=1.0,
            iron_abundance=1.0, cos_incl=0.45, abundance_table=:angr,
            precision=0.01, max_energy=Inf)

Apply neutral Compton reflection (XSPEC `reflect`) to bin-integrated photon
`flux` on increasing observed energy `edges` in keV. Positive `rel_refl`
adds reflection to the incident spectrum. Negative `rel_refl` returns only
reflection with scale `abs(rel_refl)`. Zero gives the incident spectrum.
The grid must extend high enough to include photons that down-scatter into
the band of interest. `max_energy` limits the reflected output in source-frame
keV, and `precision` sets the relative integration tolerance.
"""
function reflect(edges::AbstractVector, flux::AbstractVector; rel_refl = 0.0, redshift = 0.0,
        abundance = 1.0, iron_abundance = 1.0, cos_incl = 0.45, abundance_table = :angr,
        precision = 0.01, max_energy = Inf)
    T = promote_type(Float64, eltype(edges), eltype(flux), typeof(rel_refl), typeof(redshift),
        typeof(abundance), typeof(iron_abundance), typeof(cos_incl))
    output = Vector{T}(flux)
    options = reflect_options(abundance_table, precision, max_energy)
    return evaluate_reflect!(output, edges, options, rel_refl, redshift, abundance, iron_abundance, cos_incl)
end

"""
    reflect!(flux, edges; options...)

Apply [`reflect`](@ref) by replacing the contents of `flux` in place.
"""
function reflect!(flux::AbstractVector, edges::AbstractVector; rel_refl = 0.0, redshift = 0.0,
        abundance = 1.0, iron_abundance = 1.0, cos_incl = 0.45, abundance_table = :angr,
        precision = 0.01, max_energy = Inf)
    options = reflect_options(abundance_table, precision, max_energy)
    return evaluate_reflect!(flux, edges, options, rel_refl, redshift, abundance, iron_abundance, cos_incl)
end

function evaluate_reflect!(flux, edges, options, rel_refl, redshift, abundance, iron_abundance, cos_incl)
    validate_spectrum_inputs(flux, edges, (abundance, iron_abundance), redshift, 1.0, 0.0)
    isfinite(rel_refl) || throw(DomainError(rel_refl, "Reflection scaling must be finite"))
    0 <= cos_incl <= 1 || throw(DomainError(cos_incl, "The inclination cosine must be in [0, 1]"))
    all(isfinite, flux) || throw(ArgumentError("The incident photon flux must be finite"))
    _, midpoints, widths = source_grid(edges, redshift)
    # Preserve the right derivative at zero when rel_refl is an active fit parameter.
    if iszero(rel_refl) && (rel_refl === dem_primal(rel_refl) || rel_refl === zero(rel_refl))
        return flux
    end

    x = midpoints ./ REFLECT_ELECTRON_ENERGY
    to_energy_flux = x .^ 2 ./ (widths ./ REFLECT_ELECTRON_ENERGY)
    incident = flux .* to_energy_flux
    incident_breakpoints = reflect_incident_breakpoints(x, incident)
    mu = clamp(cos_incl, 0.05, 0.95)
    photoelectric = reflect_opacity(REFLECT_OPACITY_ANCHOR * REFLECT_ELECTRON_ENERGY,
        options.abundances, abundance, iron_abundance)
    absorption = photoelectric * REFLECT_OPACITY_ANCHOR^3 / REFLECT_ELECTRONS_PER_H
    kernel = reflect_green_parameters(mu, absorption)
    incident_min_y = max(REFLECT_MIN_Y, inv(last(x)))
    max_x = options.max_energy / REFLECT_ELECTRON_ENERGY
    with_direct = dem_primal(rel_refl) >= 0
    scale = with_direct ? rel_refl : -rel_refl

    @inbounds for i in eachindex(flux)
        energy = x[i]
        direct = with_direct ? flux[i] : zero(eltype(flux))
        if energy < REFLECT_MIN_X || energy > max_x
            flux[i] = direct
            continue
        end
        elastic = zero(direct)
        if energy < REFLECT_BLEND_HI
            opacity = reflect_opacity(energy * REFLECT_ELECTRON_ENERGY, options.abundances,
                abundance, iron_abundance)
            elastic = incident[i] * reflect_low_energy_albedo(mu, opacity / REFLECT_ELECTRONS_PER_H)
        end
        scattered = zero(direct)
        if energy >= REFLECT_BLEND_LO
            scattered = reflected_energy_flux(energy, x, incident, incident_min_y,
                incident_breakpoints, kernel, options.precision)
        end
        weight = reflect_transition_weight(energy)
        reflected = (1 - weight) * elastic + weight * scattered
        flux[i] = direct + scale * reflected / to_energy_flux[i]
    end
    return flux
end

function reflect_transition_weight(x)
    x <= REFLECT_BLEND_LO && return zero(x)
    x >= REFLECT_BLEND_HI && return one(x)
    blend = log(x / REFLECT_BLEND_LO) / log(REFLECT_BLEND_HI / REFLECT_BLEND_LO)
    return (1 - cos(pi * blend)) / 2
end

function reflect_opacity(energy, abundances, abundance, iron_abundance)
    # Verner's fits return megabarns. Convert to units of 10⁻²² cm² and
    # divide by the Thomson cross section in the same units, as in XSPEC.
    eV = 1e3 * energy
    opacity = zero(energy + abundance + iron_abundance)
    for (z, n_inner, shells, valence) in REFLECT_VERNER_DATA
        scale = z == 26 ? iron_abundance : abundance
        cross_section = reflect_photoionization(eV, n_inner, shells, valence)
        opacity += scale * abundances[z] * cross_section
    end
    return 1.503e6 * opacity
end

function reflect_photoionization(energy, n_inner, shells, valence)
    use_valence = !isnothing(valence) && energy < shells[n_inner][1]
    limit = use_valence ? n_inner - 1 : length(shells)
    total = zero(energy)
    for i in 1:limit
        threshold, e0, s0, ya, p, yw = shells[i]
        energy < threshold && continue
        y = energy / e0
        total += s0 * ((y - 1)^2 + yw^2) * y^(p/2 - REFLECT_SUBSHELL_L[i] - 5.5) /
            (1 + sqrt(y / ya))^p
    end
    if use_valence && energy >= last(shells)[1]
        e0, s0, ya, p, yw, y0, y1 = valence
        x = energy / e0 - y0
        y = hypot(x, y1)
        total += s0 * ((x - 1)^2 + yw^2) * y^(p/2 - 5.5) / (1 + sqrt(y / ya))^p
    end
    return total
end

function reflect_low_energy_albedo(mu, opacity)
    omega = inv(1 + opacity)
    q = iszero(dem_primal(opacity)) ? zero(opacity) : sqrt(opacity / (1 + opacity))
    root3 = sqrt(3.0)
    t = root3 * q
    # (t - log(1 + t)) / t² has a finite limit for a pure scattering slab.
    ratio = t < 1e-4 ? 0.5 - t/3 + t^2/4 : (t - log1p(t)) / t^2
    log_mu = log1p(inv(mu))
    mu2 = mu^2
    single = 0.375 * ((3 - 2mu2 + 3mu2^2) * log_mu + (3mu2 - 1) * (0.5 - mu))
    multiple = (1 + (1 - q) * root3 * ratio) * (1 + mu * root3) / (1 + mu * t) - 1
    return 0.5 * omega * mu * (single + multiple * log_mu)
end

"""
    Reflect(; rel_refl=0.0, redshift=0.0, abundance=1.0, iron_abundance=1.0, cos_incl=0.45, ...)

Construct a neutral reflection convolution after loading SpectralFitting.jl.
Use `Reflect(; rel_refl=1.0)(continuum)` to add reflected photons to a continuum.
See [`reflect`](@ref) for the grid and normalization conventions.
"""
function Reflect end
