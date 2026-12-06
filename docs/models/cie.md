# Collisional ionization equilibrium (CIE) models

These families share AtomDB's CIE line and continuum emissivities. See
[Loading AtomDB](../loading.md) for the matching FITS pair. Standalone
evaluators return integrated photon flux per observed energy bin and take
`norm`. SpectralFitting constructors take `K`. Temperatures are in keV.
Use `apec!` to evaluate into a preallocated output vector. When APEC's
temperature is outside the tabulated range, it uses the spectrum at the
nearest endpoint.

## APEC variants and abundance tables

| XSPEC | Julia spectrum | SpectralFitting model | Abundance parameters |
| --- | --- | --- | --- |
| `apec` | `apec` | `Apec` | One multiplier for 12 metals |
| `bapec` | `bapec` | `Bapec` | One multiplier for 12 metals |
| `vapec` | `vapec` | `Vapec` | He plus 12 metals |
| `vvapec` | `vvapec` | `Vvapec` | All 30 elements, H through Zn |
| `bvapec` | `bvapec` | `Bvapec` | He plus 12 metals |
| `bvvapec` | `bvvapec` | `Bvvapec` | All 30 elements, H through Zn |

In plain APEC, `abundance` scales C, N, O, Ne, Mg, Al, Si, S, Ar, Ca, Fe,
and Ni. H, He, and the trace elements keep their reference-table values by
default.

The `b` models broaden resolved lines by default. `velocity` is the additional
Gaussian sigma in km/s. It adds in quadrature to the thermal width computed
from each temperature slice and element mass. Use `thermal_broadening=false`
for velocity-only broadening. The continuum and pseudo-continuum retain their
standard interpolation. The Julia implementation integrates the Gaussian over
each bin and includes wings down to eight sigma.

The default abundance table is `angr`. Use `abundance_table=:wilm` to set the
reference per evaluation or model.
The built-in XSPEC tables are `angr`, `aspl`, `feld`, `aneb`, `grsa`, `wilm`,
`lodd`, `lpgp`, `lpgs`, and `felc`. `solar_abundances(:wilm).Fe` returns the Fe/H
number ratio. For a custom table, pass a path with 30 whitespace-separated
ratios in atomic-number order. Model abundance parameters are multipliers of
the selected table. In variants with tied or selected-element abundances, set
`trace_abundance` to a multiplier or tie it to an element such as `:Fe`.

```julia
model = Bvapec(db; kT = 0.8, K = 1e-3, Fe = FitParam(0.5),
               velocity = FitParam(200.0), abundance_table = :wilm)
flux = invokemodel(edges, model)
```

Element and velocity parameters start frozen when supplied as numbers. Pass a
`FitParam` to thaw them or set their bounds. `Vvapec` and `Bvvapec` use
`K_abundance` for potassium because `K` is the additive normalization.
The direct `vvapec` and `bvvapec` functions accept `K` for potassium and
`norm` for normalization.

## Multi-temperature models

| Family | SpectralFitting constructors | Standalone evaluators |
| --- | --- | --- |
| Wdem | `Wdem`, `Vwdem`, `Vvwdem`, `Bwdem`, `Bvwdem`, `Bvvwdem` | `wdem`, `vwdem`, `vvwdem`, `bwdem`, `bvwdem`, `bvvwdem` |
| Cempow | `Cempow`, `Vcempow`, `Bcempow`, `Bvcempow` | `cempow`, `vcempow`, `bcempow`, `bvcempow` |

`Wdem` takes `Tmax`, `beta = Tmin/Tmax`, and `inv_slope`, which default to
1.0 keV, 0.1, and 0.25, respectively. The XSPEC
sampling integrates `T^(1/inv_slope)` in 51 intervals of width
`(Tmax - Tmin)/50`, including the final interval above `Tmax`. Its weights sum
to 1. When `beta=1`, XRayPlasmaModels uses the single-temperature limit at `Tmax`.

`Cempow` takes the power-law exponent `alpha` and `Tmax`, which default to
1.0 and 1.0 keV. It steps down from `Tmax` by 0.1 dex and keeps samples
at or above 0.02725 keV. It retains the absolute `0.1*(T/Tmax)^alpha`
weights, whose sum varies with `alpha`.

The standalone `norm` and SpectralFitting `K` scale the resulting spectrum.
The `V` models fit He and 13 metals, including Na. The `Vv` models fit H
through Zn, using `K_abundance` for potassium in SpectralFitting. The `B`
models enable thermal broadening by default and accept a `velocity` sigma
in km/s. The abundance and trace settings follow the APEC interface.
These models use the AtomDB CIE backend (`switch=2`). `nH` is accepted as a
compatibility keyword and does not enter the AtomDB calculation.

```julia
source = Bvwdem(db; Tmax=1.5, beta=FitParam(0.15), inv_slope=0.25,
                Fe=FitParam(0.5), velocity=FitParam(200.0), K=1e-3)
flux = invokemodel(edges, source)

other_flux = cempow(edges, db; Tmax=1.5, alpha=0.8, norm=1e-3)
```

## Custom differential emission measures

Use a [custom line profile](line-profiles.md) to fit a non-Gaussian line shape
with either CIE synthesis method.

`cie_dem` evaluates a user-defined distribution using the loaded AtomDB CIE
line and continuum files. `CIEDEM` uses the same distribution as an additive
SpectralFitting model. A Julia callable receives the temperature `kT` in keV
and a named tuple of parameters. It returns a finite, nonnegative shape
proportional to dEM/d(kT). The package normalizes the distribution to unit
integral, so `norm` or `K` controls the total plasma normalization.

### Power-law DEM

```julia
import XRayPlasmaModels as pl
using SpectralFitting

db = pl.load("/path/to/apec_v3.1.3")
edges = range(0.3, 8.0; length = 2001)

powerlaw_dem(kT, p) = (kT / 1.0)^p.alpha

flux = pl.cie_dem(edges, db, powerlaw_dem;
    Tmin = 0.15, Tmax = 2.0, parameters = (alpha = -2.0,), norm = 1e-3)

model = pl.CIEDEM(db, powerlaw_dem;
    Tmin = 0.15, Tmax = 2.0,
    parameters = (alpha = FitParam(-2.0; lower_limit = -8.0, upper_limit = 8.0),),
    K = 1e-3)
fit_flux = invokemodel(edges, model)
```

This convention is per keV. At `alpha = -1`, each decade in temperature
contains equal emission measure. If your source gives dEM/dlog₁₀(kT), divide
it by `kT * log(10)` inside the callable.

Numeric shape parameters and temperature limits are frozen in `CIEDEM`.
Pass a `FitParam` to fit them, with bounds that keep the limits ordered and
inside the AtomDB temperature grid. The default limits span the loaded grid.
`K` starts free. Use `abundance` for a shared APEC metal multiplier, or use
`abundances = (Fe = FitParam(0.6),)` for named elements. Other elements in named
mode use their reference-table values. Use `K_abundance` for potassium. The
model shares its abundances, redshift, and velocity across all temperatures.
Enable thermal broadening with `thermal_broadening = true` and supply a velocity
in km/s for additional Gaussian broadening.

### Breaks and numerical distributions

```julia
function broken_dem(kT, p)
    slope = kT < p.Tbreak ? p.alpha_low : p.alpha_high
    return (kT / p.Tbreak)^slope
end

broken = pl.CIEDEM(db, broken_dem;
    Tmin = 0.15, Tmax = 2.0,
    parameters = (Tbreak = FitParam(0.6; lower_limit = 0.2, upper_limit = 1.8),
                  alpha_low = 1.5, alpha_high = -2.0),
    breakpoints = p -> (p.Tbreak,),
    K = 1e-3)
```

Supply breakpoints as a sorted tuple or vector of distinct temperatures
strictly inside the integration limits. A breakpoint callback can compute
them from the current fit parameters. The integrator splits at these points
and at the native AtomDB temperature nodes. This preserves the moving-boundary
contribution when differentiating a resolved break. For smooth functions,
such as `exp(-kT / p.Tscale)`, the AtomDB intervals alone are usually sufficient.
Add breakpoints around sharp features to resolve them within an interval.
The temperature resolution of the emissivity still comes from the AtomDB grid.

For tabulated differential values, pass a Julia interpolant as the callable
and supply its interior knots as breakpoints. For integrated emission
measures in temperature bins, use `DEMBins`. Each bin is uniform per keV and
the relative integrated weights are preserved. A fit-ready model computes
its AtomDB node weights when constructed.

```julia
dem_bins = pl.DEMBins([0.15, 0.4, 1.0, 2.0], [0.2, 0.5, 0.3])
tabulated = pl.CIEDEM(db, dem_bins; K = 1e-3)
```

If a numerical solution changes with the fit parameters, supply
`prepare = p -> solve_dem(p)`. It runs once per model evaluation. Your
DEM callable then receives the returned solution in place of the parameter
tuple. A breakpoint callable still receives the original parameter tuple.
ForwardDiff can differentiate through Julia callbacks and numerical routines
that accept dual numbers. For fitted redshift with unbroadened lines, the
spectrum can jump when a line crosses an energy-bin edge.

### Choosing how to synthesize the spectrum

Both `cie_dem` and `CIEDEM` accept the following options.

| Options | Temperature treatment | Continuum |
| --- | --- | --- |
| `method=:table` | Projects emission measure onto the native AtomDB temperatures and can cache complete node spectra. | Samples the energy midpoint, the default used by APEC. |
| `method=:table, continuum=:integrated` | Uses the same temperature projection and cache. | Integrates the piecewise-linear continuum in energy, including any partial coverage at the ends of the table. The continuum flux adds consistently when subdividing bins. |
| `method=:component_temperature` | Interpolates line emissivities and calculates the thermal width at each requested component temperature. | Converts the continuum to photons per angstrom and integrates in wavelength, following the APED convention. |

The continuous power-law example above works with either method. Add
`method=:component_temperature` to evaluate its quadrature points as separate
components. This path reuses cached continuum spectra on a fixed fit grid and
calculates line profiles at each requested temperature. The extra line evaluation
can increase fit time, especially with many temperature samples.

Use `DEMComponents` to compare the two methods at identical discrete
temperatures. `DEMBins` describes a distribution that is continuous within
each temperature bin. For an existing ISIS model with component normalizations,
pass their sum as `K`.

```julia
temperatures = [0.25, 0.65, 1.35]  # keV
component_norms = [2e-4, 5e-4, 3e-4]
components = pl.DEMComponents(temperatures, component_norms)

table_model = pl.CIEDEM(db, components; K = sum(component_norms),
    continuum = :integrated, thermal_broadening = true)
profile_model = pl.CIEDEM(db, components; K = sum(component_norms),
    method = :component_temperature, thermal_broadening = true)
```

`velocity` is the turbulent Gaussian sigma in km/s in both methods. For the
built-in ISIS thermal profile, convert `vturb` to `velocity = vturb / sqrt(2)`.
The component-temperature method uses APED's inverse Lorentz factor for the
photon rate at nonzero redshift. It uses AtomDB FITS wavelengths and the
package's eight-sigma Gaussian wing cutoff. The wavelength-continuum routine
uses APED's complete-bin rule at the ends of each tabulated continuum.

## Cooling-flow models

| Family | SpectralFitting constructors | Standalone evaluators |
| --- | --- | --- |
| Isobaric cooling flow | `Coolflow`, `Vcoolflow`, `Bcoolflow`, `Bvcoolflow` | `coolflow`, `vcoolflow`, `bcoolflow`, `bvcoolflow` |
| Legacy aliases | `Mkcflow`, `Vmcflow` | `mkcflow`, `vmcflow` |
| Cooling plus heating | `Cph`, `Vcph`, `Bcph`, `Bvcph` | `cph`, `vcph`, `bcph`, `bvcph` |
| Local cooling flow | `LocalCoolflow`, `LocalVcoolflow`, `LocalBcoolflow`, `LocalBvcoolflow` | `localcoolflow`, `localvcoolflow`, `localbcoolflow`, `localbvcoolflow` |
| Local cooling plus heating | `LocalCph`, `LocalVcph`, `LocalBcph`, `LocalBvcph` | `localcph`, `localvcph`, `localbcph`, `localbvcph` |

The cooling-flow models use the AtomDB CIE backend (`switch=2`).
`Mkcflow` and `Vmcflow` are aliases for `Coolflow` and `Vcoolflow`.
The isobaric models integrate from `lowT` to `highT` (default 0.1 to 4.0 keV),
weighting the emission measure by the inverse bolometric emissivity. The
cooling-plus-heating models take `peakT` (default 2.2 keV) and integrate from
0.01 to 50 keV. The temperature integral uses 10 logarithmic samples by default.
Set `ntemps` to change the sample count, analogous to XSPEC's `CFLOW_NTEMPS`.

All `Coolflow` and `LocalCoolflow` variants accept a dimensionless `slope`.
It multiplies each temperature's emission measure by `(T / highT)^slope`.
The factor is one at the upper temperature. Positive slopes suppress the
cooler contributions. The default `slope=0.0` gives ordinary isobaric cooling flow.
Numeric slopes are frozen in SpectralFitting. Use `slope=FitParam(0.5)` to
fit the slope.

XRayPlasmaModels.jl uses AtomDB for both the spectra and the bolometric emissivity.
XSPEC's legacy `cflow` model uses a fixed 10⁷ K pivot and a Raymond–Smith
emissivity table. [XSPEC `cflow` manual](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/XSmodelCflow.html)

The cooling-plus-heating models follow the effective XSPEC 12.15 heating
prescription. At `peakT ≥ 1` keV the heating term uses a 1 keV emissivity
reference and scales as `(T/peakT)^2.5`. For `peakT < 1` keV the model uses
cooling alone. By default, `bolometric=:xspec` calculates the bolometric
emissivity in Julia using XSPEC's 1,000 logarithmic AtomDB energy edges
from 0.0105 to 1,000 keV and bin-midpoint weighting. Use
`bolometric=:direct` to integrate the tabulated continuum and use the
original energies of resolved lines. The choice can have a large effect on
`cph` where heating and cooling nearly cancel.

### Cosmological and local normalization

For the cosmological families, `K` and `norm` are mass accretion rates in
solar masses per year. The default `CoolingCosmology()` uses `H0=70.0`,
`q0=0.0`, and `lambda0=0.73` to determine distance from `redshift`, which
defaults to 0.1. Set `distance_mpc` to supply an independently measured distance.
By default, `redshift` also supplies the normalization's photon arrival-rate
factor. Set `normalization_redshift` to fix both redshift-dependent parts of
the normalization while varying the spectral shift with `redshift`.
A positive `normalization_redshift` can supply the cosmological distance.
The `V` and `B` variants follow the abundance and broadening conventions of
`Cempow`.

For the local families, `K` and `norm` are the mass accretion rate divided by
the square of the source distance, in units of 10⁻¹⁴ solar masses per year per
square parsec. Use `K = (mdot / distance_pc^2) / 1e-14` when converting a
physical accretion rate `mdot` in solar masses per year. The model includes
the geometric factor of `1/(4π)`. The signed `redshift` defaults to zero and
only shifts the spectrum. A negative value blueshifts the lines.

```julia
model = Bvcoolflow(db; lowT = 0.3, highT = 4.0, redshift = 0.08,
    K = 25.0, Fe = FitParam(0.5), velocity = 200.0)
flux = invokemodel(edges, model)

local_model = LocalCoolflow(db; lowT = 0.2, highT = 1.2,
    redshift = FitParam(-0.0002; lower_limit = -0.01, upper_limit = 0.01),
    K = 0.025)  # 1e-9 solar masses per year at 2,000 pc
local_flux = invokemodel(edges, local_model)
```
