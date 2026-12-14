# Hölzer et al. (1997), doi:10.1103/PhysRevA.56.4554, as corrected in
# XSPEC 12.15.0d. The third column is the relative integrated photon flux.
# The first two columns are rest energy and Lorentzian FWHM, both in keV.
const FE_KALPHA_COMPONENTS = (
    (6.404148, 0.001613, 0.278),
    (6.403295, 0.001965, 0.182),
    (6.400653, 0.004833, 0.106),
    (6.402077, 0.002803, 0.094),
    (6.391190, 0.002487, 0.207),
    (6.389106, 0.002339, 0.066),
    (6.390275, 0.004433, 0.065),
)
const FE_KALPHA_TOTAL_WEIGHT = sum(last, FE_KALPHA_COMPONENTS)

"""
    feklor(edges; norm=1.0)
    zfeklor(edges; redshift=0.0, norm=1.0)
    bfeklor(edges; velocity=0.0, norm=1.0)
    zbfeklor(edges; velocity=0.0, redshift=0.0, norm=1.0)

Evaluate neutral Fe Kα fluorescence in photons cm⁻² s⁻¹ per energy bin.
`edges` are increasing observed energy bin edges in keV. `norm` is the total
source-frame photon flux, and `velocity` is the Gaussian velocity σ in km/s.
The seven components use the integrated flux fractions from XSPEC 12.15.0d.
Each function also has an in-place form with `output` as the first argument.
"""
feklor(edges; norm = 1.0) = zbfeklor(edges; norm)

"""Redshifted neutral Fe Kα fluorescence. See [`feklor`](@ref)."""
zfeklor(edges; redshift = 0.0, norm = 1.0) = zbfeklor(edges; redshift, norm)

"""Velocity-broadened neutral Fe Kα fluorescence. See [`feklor`](@ref)."""
bfeklor(edges; velocity = 0.0, norm = 1.0) = zbfeklor(edges; velocity, norm)

"""Redshifted and velocity-broadened neutral Fe Kα fluorescence. See [`feklor`](@ref)."""
function zbfeklor(edges::AbstractVector; velocity = 0.0, redshift = 0.0, norm = 1.0)
    T = promote_type(Float64, eltype(edges), typeof(velocity), typeof(redshift), typeof(norm))
    output = Vector{T}(undef, max(0, length(edges) - 1))
    return zbfeklor!(output, edges; velocity, redshift, norm)
end

feklor!(output, edges; norm = 1.0) = zbfeklor!(output, edges; norm)
zfeklor!(output, edges; redshift = 0.0, norm = 1.0) = zbfeklor!(output, edges; redshift, norm)
bfeklor!(output, edges; velocity = 0.0, norm = 1.0) = zbfeklor!(output, edges; velocity, norm)

function zbfeklor!(output::AbstractVector, edges::AbstractVector;
        velocity = 0.0, redshift = 0.0, norm = 1.0)
    validate_spectrum_inputs(output, edges, (), redshift, norm, velocity)
    source_edges = source_energy_edges(edges, redshift)
    fill!(output, zero(eltype(output)))
    scale = norm / ((1 + redshift) * FE_KALPHA_TOTAL_WEIGHT)
    velocity_fraction = velocity / CODATA2022_CONSTANTS.light_speed_km_s

    for (energy, fwhm, fraction) in FE_KALPHA_COMPONENTS
        half_width = fwhm / 2
        sigma = energy * velocity_fraction
        # Normalize each profile over positive energies, independently of the output grid.
        weight = scale * fraction / voigt_bin_mass(-energy, Inf, half_width, sigma)
        @inbounds for i in eachindex(output)
            lower = source_edges[i] - energy
            upper = source_edges[i + 1] - energy
            output[i] += weight * voigt_bin_mass(lower, upper, half_width, sigma)
        end
    end
    return output
end

function lorentzian_bin_mass(lower, upper, half_width)
    isinf(upper) && return atan(half_width, lower) / pi
    # Evaluate the difference of two arctangents without cancellation in the wings.
    return atan(half_width * (upper - lower), half_width^2 + lower * upper) / pi
end

function voigt_bin_mass(lower, upper, half_width, sigma)
    iszero(dem_primal(sigma)) && return lorentzian_bin_mass(lower, upper, half_width)

    # Convolve the analytic Lorentzian bin mass with a standard Gaussian.
    # Nine Gaussian sigmas leave less than 3e-19 of the Gaussian mass outside.
    integrand(t) = exp(-t^2 / 2) * lorentzian_bin_mass(lower - sigma * t, upper - sigma * t, half_width)
    # Resolve the Lorentzian transitions when the Gaussian is much wider than the line.
    width = half_width / dem_primal(sigma)
    points = [-9.0, 0.0, 9.0]
    if width < 1
        for edge in (lower, upper)
            crossing = dem_primal(edge) / dem_primal(sigma)
            for point in (crossing - width, crossing + width)
                -9 < point < 9 && push!(points, point)
            end
        end
        sort!(unique!(points))
    end
    integral, _ = quadgk(integrand, points...; rtol = 1e-8, norm = x -> abs(dem_primal(x)))
    return integral / sqrt(2 * pi)
end

"""Fit-ready neutral Fe Kα fluorescence model. `K` is the total source-frame photon flux."""
function Feklor end

"""Fit-ready Fe Kα fluorescence model with a `redshift` parameter."""
function Zfeklor end

"""Fit-ready Fe Kα fluorescence model with a Gaussian `velocity` σ in km/s."""
function Bfeklor end

"""Fit-ready Fe Kα fluorescence model with `redshift` and Gaussian `velocity` σ in km/s."""
function Zbfeklor end
