# Custom line profiles

`CIEDEM` and `CustomNEI` accept a `line_profile` that distributes the
photon flux of each AtomDB line over the model grid before instrument folding.
Use the same keywords with `cie_dem`, `cie_dem!`, `custom_nei`, and
`custom_nei!`. The profile replaces intrinsic thermal and velocity
broadening. Leave `thermal_broadening` at its default and omit `velocity` when
setting a custom profile.

## Fit the ISIS square-top profile

The full width `width` is the fractional wavelength width Δλ/λ₀. In the ISIS
example, a bin receives flux in proportion to its overlap with the
square top in wavelength. The cumulative distribution below gives the
same result. [ISIS technical manual, §7.5](https://space.mit.edu/cxc/software/isis/manual.pdf#page=169)

```julia
using XRayPlasmaModels, SpectralFitting

square_cdf(x, _, p) = clamp(x / p.width + 0.5, 0, 1)
square_support(p) = (-p.width / 2, p.width / 2)
square_top = LineProfile(square_cdf; support = square_support)

dem = DEMComponents([0.8], [1.0])
model = CIEDEM(db, dem; method = :component_temperature,
    line_profile = square_top,
    profile_parameters = (width = FitParam(0.004; lower_limit = 1e-5, upper_limit = 0.05),),
    K = 1e-3)
flux = invokemodel(edges, model)

direct = cie_dem(edges, db, dem; method = :component_temperature,
    line_profile = square_top, profile_parameters = (width = 0.004,), norm = 1e-3)
```

Pass the same `line_profile` and `profile_parameters` keywords to
`CustomNEI(db, zones; ...)` with an NEI-loaded database and your zones or zone
callback. Numeric profile parameters are fixed in a fit. `FitParam` values
can vary, and their names must be distinct from the plasma model's parameters.

## Callback coordinates and support

The cumulative callback `cdf(x, line, p)` takes the source-frame fractional
wavelength offset `x = (λ - λ₀) / λ₀`. A positive offset is toward longer
wavelength and lower energy. Supply a normalized CDF that increases from zero
to one over its support. A bare callable passed to `line_profile` is treated
as a CDF over the full physical domain `(-1.0, Inf)`.

| Callback field | Meaning |
| --- | --- |
| `line.energy` | Rest energy in keV |
| `line.wavelength` | Rest wavelength in Å |
| `line.atomic_number` | Emitting element's atomic number |
| `line.atomic_mass` | Element mass in atomic mass units |
| `line.kT` | Line synthesis temperature in keV |

`line.kT` is the DEM component temperature with
`method=:component_temperature`, and the AtomDB emissivity-node temperature
with `method=:table` and `CustomNEI`. In custom NEI, contributions from
different zones can share an emissivity node.

Use `support=(lower, upper)` for a fixed support or `support(p)` for a
parameter-dependent support shared by all lines. Either form lets the
evaluator skip lines whose wings miss the grid. A callable
`support(line, p)` can select individual bounds when the shape depends on
the line context. `prepare(p)` can precompute any shared state once per
spectrum. Its result is passed to the CDF or density, support, and breakpoint
callbacks in place of the parameter tuple.

The engine integrates the line fraction between the transformed bin edges.
Flux falling outside those edges stays outside the model spectrum.
The component-temperature method follows ISIS by selecting only lines whose
centers are inside the grid. The table and custom NEI methods include
overlapping wings from lines centered outside the grid. With a custom
profile, the table method evaluates the lines directly and the component
method can still cache the continuum.

## Supply a density function

Use `LineProfileDensity` when the shape is easier to define as a density.
The evaluator integrates it with adaptive quadrature and normalizes the
total area over the specified support. For example, this profile puts
three times as much density on the red side as on the blue side.

```julia
skew_density(x, _, p) = x < 0 ? 1.0 : p.red_weight
skew_profile = LineProfileDensity(skew_density;
    support = (-0.01, 0.01), breakpoints = (0.0,))
flux = cie_dem(edges, db, dem; line_profile = skew_profile,
    profile_parameters = (red_weight = 3.0,), norm = 1e-3)
```

The density must be finite and nonnegative where evaluated, with a finite,
positive integral. Supply breakpoints for jumps or other sharp features. An
analytic CDF and compact support are preferable for repeated fits with many
lines.
