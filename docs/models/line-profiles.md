# Custom line profiles

Supply `line_profile` when a custom plasma model needs a square-top,
asymmetric, or other user-defined intrinsic line shape. The model
distributes the photons from each resolved AtomDB line over the energy
grid before applying the instrument response. The continuum and
pseudo-continuum keep the chosen synthesis method's treatment.

| Your profile function | What to pass as `line_profile` |
| --- | --- |
| A normalized cumulative distribution | `LineProfile(cdf; support)` |
| A nonnegative density | `LineProfileDensity(density; support, breakpoints)` |

Both forms work with `cie_dem`, `CIEDEM`, `custom_nei`, and `CustomNEI`,
including the in-place evaluators. A custom profile supplies the full
intrinsic shape, including any thermal or turbulent width you want it
to have. Leave `thermal_broadening=false` and omit `velocity`.

## Fit the ISIS square-top profile

In the square-top profile, the photon density is constant in wavelength
across the line. Here `width` is the full fractional wavelength width
Δλ/λ₀. The CDF is linear across that interval. The fraction in each bin
is its wavelength overlap divided by the full width.
[ISIS technical manual, §7.5](https://space.mit.edu/cxc/software/isis/manual.pdf#page=169)

```julia
import XRayPlasmaModels as pl
using SpectralFitting: FitParam, invokemodel

db = pl.load("/path/to/apec_v3.1.3")
edges = range(0.3, 8.0; length=2001)
dem = pl.DEMComponents([0.8], [1.0])

square_cdf(x, _, p) = clamp(x / p.width + 0.5, 0, 1)
square_support(p) = (-p.width / 2, p.width / 2)
square_top = pl.LineProfile(square_cdf; support=square_support)

model = pl.CIEDEM(db, dem; method=:component_temperature,
    line_profile=square_top,
    profile_parameters=(width=FitParam(0.004; lower_limit=1e-5, upper_limit=0.05),),
    K=1e-3)
flux = invokemodel(edges, model)

direct = pl.cie_dem(edges, db, dem; method=:component_temperature,
    line_profile=square_top, profile_parameters=(width=0.004,), norm=1e-3)
```

The same keywords apply to `pl.CustomNEI(nei_db, zones; ...)` with an NEI
database and your zones or zone callback. In a fit, use a number to fix a
profile parameter or a `FitParam` to vary it. Choose names distinct from the
plasma model's parameters. [Custom NEI models](custom-nei.md)

## Callback coordinates and support

The CDF and density callbacks both take `(x, line, p)`. The coordinate is
the source-frame fractional wavelength offset `x = (λ - λ₀) / λ₀`.
Positive offsets are redward, toward longer wavelength and lower energy.
The third argument is the named tuple `profile_parameters`, unless you
supply a preparation function.

| Field | Meaning |
| --- | --- |
| `line.energy` | Rest energy in keV |
| `line.wavelength` | Rest wavelength in Å |
| `line.atomic_number` | Atomic number of the emitting element |
| `line.atomic_mass` | Element mass in atomic mass units |
| `line.kT` | Line synthesis temperature in keV |

`line.kT` is the individual component or quadrature temperature for
`method=:component_temperature`. It is the AtomDB temperature node for
`method=:table` and `CustomNEI`.

Give `support` as a tuple `(lower, upper)`, a function `support(p)` for
parameter-dependent bounds shared across lines, or `support(line, p)`
for bounds that vary by line. The lower bound must be at least −1 and
the upper must exceed the lower. A bare callable passed as `line_profile`
is treated as a CDF on `(-1.0, Inf)`. A CDF must be finite, nondecreasing,
and between zero and one. At the support boundaries, cumulative mass is
zero at and below the lower bound and one at and above the upper bound.

Use `prepare(p)` to compute shared values once per spectrum. Its return
value replaces `p` in the CDF or density and in any support or breakpoint
callbacks.

## Supply a density function

`LineProfileDensity` integrates the supplied density numerically and
normalizes it over the full support. The density must be finite and
nonnegative where evaluated, with a finite positive integral. This example
puts three quarters of the line photons on the red side when the grid covers
the full profile.

```julia
skew_density(x, _, p) = x < 0 ? 1.0 : p.red_weight
skew_profile = pl.LineProfileDensity(skew_density;
    support=(-0.01, 0.01), breakpoints=(0.0,))

flux = pl.cie_dem(edges, db, dem; line_profile=skew_profile,
    profile_parameters=(red_weight=3.0,), norm=1e-3)
```

Set `breakpoints` to a sorted tuple or vector of distinct offsets within
the support at jumps or sharp features. Use `breakpoints(line, p)` for
breaks that change with the line or fit parameters. For repeated fits
with many lines, a closed-form CDF avoids numerical integration. Compact,
shared support also helps the evaluator skip lines whose wings miss the grid.

## Energy grid and line wings

Flux outside the requested energy grid is excluded from the result.
With `method=:table` or `CustomNEI`, a line centered outside the grid can
still contribute if its wings overlap. With
`method=:component_temperature`, the ISIS center-selection rule includes
only lines with centers inside the grid. These choices matter when
evaluating a broad profile on a narrow band.
[Custom CIE synthesis methods](custom-cie.md#choosing-how-to-synthesize-the-spectrum)
