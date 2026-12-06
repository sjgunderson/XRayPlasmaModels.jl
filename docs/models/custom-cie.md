# Custom CIE temperature distributions

Use `cie_dem` to evaluate your own differential emission measure (DEM) with
AtomDB CIE emissivities. Use the same distribution with `CIEDEM` to fit
it in SpectralFitting.

| Your input | What to supply |
| --- | --- |
| An analytic or interpolated distribution | A Julia function `dem(kT, p)` that returns the shape of dEM/d(kT) |
| Integrated emission measures over temperature intervals | `DEMBins(temperature_edges, weights)` |
| Emission measures at individual temperatures | `DEMComponents(temperatures, weights)` |

Temperatures are in keV. Provide finite, nonnegative weights with a positive
total. The model normalizes the distribution to unit weight, so `norm` in a
direct evaluation or `K` in a fit sets the total plasma normalization.

## Power-law DEM

The callback takes the current temperature and the named tuple passed as
`parameters`. With `alpha=-1`, each decade has the same emission measure.
If your distribution is per decade, convert dEM/dlog₁₀(kT) to dEM/d(kT) by
dividing by `kT * log(10)` inside the callback.

```julia
import XRayPlasmaModels as pl
using SpectralFitting: FitParam, invokemodel

db = pl.load("/path/to/apec_v3.1.3")
edges = range(0.3, 8.0; length=2001)

powerlaw_dem(kT, p) = (kT / 1.0)^p.alpha

flux = pl.cie_dem(edges, db, powerlaw_dem;
    Tmin=0.15, Tmax=2.0, parameters=(alpha=-2.0,), norm=1e-3)

model = pl.CIEDEM(db, powerlaw_dem;
    Tmin=0.15, Tmax=2.0,
    parameters=(alpha=FitParam(-2.0; lower_limit=-8.0, upper_limit=8.0),),
    K=1e-3)
fit_flux = invokemodel(edges, model)
```

`Tmin` and `Tmax` default to the ends of the loaded CIE grid. Keep
`Tmin < Tmax` and both limits inside the grid, including during a fit.
Numbers passed as shape parameters or limits are fixed in `CIEDEM`. Use
`FitParam` to vary them. `K` starts free. Use
`cie_dem!(output, edges, db, dem; ...)` to reuse an output vector with one
entry per energy bin.

Use `abundance` for a shared APEC metal multiplier or `abundances=(Fe=0.6,)`
to specify elemental multipliers. In named mode, unspecified elements keep
their reference values. Use `K_abundance` for potassium in the tuple.
Abundances, redshift, and velocity apply to the whole distribution. Turn on
`thermal_broadening=true` for the Gaussian thermal width and set `velocity`
in km/s for an additional Gaussian width, or provide a custom profile.
[Custom line profiles](line-profiles.md)

## Breaks and numerical distributions

Use `breakpoints` to split the integration at known changes of slope or
other sharp features. Pass a sorted tuple or vector of distinct interior
temperatures, or a function of the current parameters for a break that moves
during the fit. The integrator also splits at the AtomDB temperature nodes.

```julia
function broken_dem(kT, p)
    slope = kT < p.Tbreak ? p.alpha_low : p.alpha_high
    return (kT / p.Tbreak)^slope
end

broken = pl.CIEDEM(db, broken_dem;
    Tmin=0.15, Tmax=2.0,
    parameters=(Tbreak=FitParam(0.6; lower_limit=0.2, upper_limit=1.8),
                alpha_low=1.5, alpha_high=-2.0),
    breakpoints=p -> (p.Tbreak,),
    K=1e-3)
```

For a smooth exponential such as `exp(-kT / p.Tscale)`, the AtomDB intervals
usually suffice. For tabulated differential values, use an interpolant as
the callback and supply its interior knots as breakpoints. Extra breakpoints
resolve features in the DEM within an AtomDB interval. The plasma
emissivities still have the resolution of the AtomDB grid.

If your callback depends on a numerical solution, pass a preparation function
such as `prepare=p -> solve_dem(p)`. It runs once per spectrum and its
return value replaces the second argument of `dem(kT, p)`. The breakpoint
function continues to receive the original parameter tuple. For fits using
ForwardDiff, let the callback and any numerical routines accept dual numbers.
When fitting redshift, unbroadened lines can make the spectrum jump as they
cross bin edges.

## Temperature bins and discrete components

Use `DEMBins` for one integrated weight per interval. The model treats the
emission measure per keV as uniform within each interval. Use
`DEMComponents` for one weight per discrete temperature. Both take relative
weights and use the same overall normalization as a callable DEM.

```julia
bins = pl.DEMBins([0.15, 0.4, 1.0, 2.0], [0.2, 0.5, 0.3])
tabulated = pl.CIEDEM(db, bins; K=1e-3)

component_norms = [2e-4, 5e-4, 3e-4]
components = pl.DEMComponents([0.25, 0.65, 1.35], component_norms)
discrete = pl.CIEDEM(db, components; K=sum(component_norms))
```

If you are porting a model with a separate normalization for each component,
give those normalizations as the weights and their sum as `K`.

## Choosing how to synthesize the spectrum

Both `cie_dem` and `CIEDEM` accept these options.

| Options | Line treatment | Continuum |
| --- | --- | --- |
| `method=:table` (default) | Projects the DEM onto AtomDB temperatures. Line profiles use those temperatures. | Samples the energy-bin midpoint, as in APEC. |
| `method=:table, continuum=:integrated` | Uses the same temperature projection. | Integrates the piecewise-linear continuum in energy. Use this if the integrated continuum should add up consistently when you subdivide bins. |
| `method=:component_temperature` | Evaluates line emissivities and widths at each requested component or quadrature temperature. | Integrates the continuum in wavelength using the APED convention. |

The table method can reuse whole spectra at the AtomDB nodes when fitting
with the default line treatment or Gaussian broadening. The component method
can reuse continuum spectra on a fixed fit grid. It evaluates the line
profiles at each requested temperature, which can increase fit time for a
finely sampled distribution. [Fitting and caching](../fitting.md#repeated-evaluation)

```julia
table_model = pl.CIEDEM(db, components; K=sum(component_norms),
    continuum=:integrated, thermal_broadening=true)
component_model = pl.CIEDEM(db, components; K=sum(component_norms),
    method=:component_temperature, thermal_broadening=true)
```

When comparing with ISIS, the Gaussian velocity standard deviation
corresponds to `velocity = vturb / sqrt(2)` for the ISIS thermal profile.
The component-temperature method uses AtomDB FITS wavelengths, the
eight-sigma Gaussian cutoff, and the APED complete-bin rule at the ends of
continuum tables. Its redshift-dependent photon rate uses the inverse Lorentz
factor. The table method scales the photon rate by `1 / (1 + redshift)`.
