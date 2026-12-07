# Collisional ionization equilibrium (CIE) models

Use APEC for a single-temperature plasma in equilibrium. Use Wdem, Cempow,
or a cooling-flow model for a built-in temperature distribution. All of
these models use the same AtomDB CIE line and continuum files.
[Loading AtomDB](../loading.md#cie-tables)

The examples use a CIE-loaded `db` and observed energy bin edges `edges` in
keV. Standalone functions return the integrated photon flux per bin and take
`norm`. SpectralFitting constructors take `K`. Temperatures are in keV.
[Quick start](../../README.md#quick-start)

## APEC variants and abundance tables

| Standalone evaluator | SpectralFitting model | Abundance parameters | Thermal broadening by default |
| --- | --- | --- | --- |
| `apec` | `Apec` | One multiplier for 12 metals | No |
| `bapec` | `Bapec` | One multiplier for 12 metals | Yes |
| `vapec` | `Vapec` | He plus 12 metals | No |
| `bvapec` | `Bvapec` | He plus 12 metals | Yes |
| `vvapec` | `Vvapec` | All 30 elements, H through Zn | No |
| `bvvapec` | `Bvvapec` | All 30 elements, H through Zn | Yes |

For `Apec` and `Bapec`, `abundance` scales C, N, O, Ne, Mg, Al, Si, S, Ar,
Ca, Fe, and Ni together. H, He, and trace elements keep their reference values
by default. APEC uses the nearest tabulated spectrum when `kT` falls outside
the AtomDB temperature range. Use `apec!(output, edges, db; ...)` to overwrite
a preallocated vector with one entry per bin.

Abundance parameters are multipliers of the selected reference composition.
The default is `:angr`. Choose `:aspl`, `:feld`, `:aneb`, `:grsa`, `:wilm`,
`:lodd`, `:lpgp`, `:lpgs`, or `:felc` with `abundance_table`, or pass the
path to a text file of 30 whitespace-separated element-to-hydrogen number
ratios in atomic-number order. For example, `pl.solar_abundances(:wilm).Fe`
returns Fe/H by number. For tied and selected-element models,
`trace_abundance` accepts a multiplier or an element symbol such as `:Fe`.

In the broadened variants, `velocity` is an additional Gaussian standard
deviation in km/s. It adds in quadrature to the thermal width, which depends
on temperature and element mass. Use `thermal_broadening=false` to keep only
velocity broadening. The Gaussian redistributes resolved line flux over
energy bins out to eight standard deviations. The continuum and
pseudo-continuum use their usual interpolation.

```julia
import XRayPlasmaModels as pl
using SpectralFitting: FitParam, invokemodel

model = pl.Bvapec(db; kT=0.8, K=1e-3, abundance_table=:wilm,
                  Fe=FitParam(0.5), velocity=FitParam(200.0))
flux = invokemodel(edges, model)
```

Element abundances and velocity start frozen when supplied as numbers. Pass
`FitParam` to vary them or set bounds. In `Vvapec` and `Bvvapec`,
`K_abundance` is the potassium abundance and `K` is the model normalization.
In direct calls to `vvapec` and `bvvapec`, use `K` for potassium and `norm`
for normalization.

## Multi-temperature models

| Family | SpectralFitting constructors | Standalone evaluators |
| --- | --- | --- |
| Wdem | `Wdem`, `Vwdem`, `Vvwdem`, `Bwdem`, `Bvwdem`, `Bvvwdem` | `wdem`, `vwdem`, `vvwdem`, `bwdem`, `bvwdem`, `bvvwdem` |
| Cempow | `Cempow`, `Vcempow`, `Bcempow`, `Bvcempow` | `cempow`, `vcempow`, `bcempow`, `bvcempow` |

`Wdem` uses an emission measure proportional to `T^(1/inv_slope)` with upper
temperature `Tmax` and lower temperature `beta * Tmax`. The defaults are
`Tmax=1.0` keV, `beta=0.1`, and `inv_slope=0.25`. It normalizes the sampled
weights to one. Set `beta=1` for the single-temperature limit at `Tmax`.

`Cempow` uses a positive power-law exponent `alpha` and upper temperature
`Tmax`, both defaulting to 1.0. It steps downward in 0.1 dex from `Tmax` and
keeps samples at or above 0.02725 keV. The weights `0.1 * (T/Tmax)^alpha`
are used as given, so changing `alpha` also changes their sum.

The `V` variants expose He and 13 metals, including Na. The `Vv` variants
expose H through Zn. As in APEC, the `B` variants enable thermal broadening
and accept a velocity standard deviation in km/s. These models use the
AtomDB CIE backend (`switch=2`). A positive, finite `nH` is accepted for
compatibility with XSPEC.

```julia
model = pl.Bvwdem(db; Tmax=1.5, beta=FitParam(0.15), inv_slope=0.25,
                  Fe=FitParam(0.5), velocity=FitParam(200.0), K=1e-3)
flux = invokemodel(edges, model)

other_flux = pl.cempow(edges, db; Tmax=1.5, alpha=0.8, norm=1e-3)
```

For XSPEC comparisons, Wdem follows the 51-interval sampling with width
`(Tmax - Tmin) / 50`, including the final interval above `Tmax`.

## Custom differential emission measures

Use `cie_dem` or `CIEDEM` for a user-defined differential emission measure
(DEM). Supply a smooth or broken function, integrated weights in temperature
bins, or discrete components. You can also supply your own line profile.
[Custom CIE models](custom-cie.md) · [Custom line profiles](line-profiles.md)

## Cooling-flow models

| Family | SpectralFitting constructors | Standalone evaluators |
| --- | --- | --- |
| Isobaric cooling flow | `Coolflow`, `Vcoolflow`, `Bcoolflow`, `Bvcoolflow` | `coolflow`, `vcoolflow`, `bcoolflow`, `bvcoolflow` |
| Legacy aliases | `Mkcflow`, `Vmcflow` | `mkcflow`, `vmcflow` |
| Cooling plus heating | `Cph`, `Vcph`, `Bcph`, `Bvcph` | `cph`, `vcph`, `bcph`, `bvcph` |
| Local cooling flow | `LocalCoolflow`, `LocalVcoolflow`, `LocalBcoolflow`, `LocalBvcoolflow` | `localcoolflow`, `localvcoolflow`, `localbcoolflow`, `localbvcoolflow` |
| Local cooling plus heating | `LocalCph`, `LocalVcph`, `LocalBcph`, `LocalBvcph` | `localcph`, `localvcph`, `localbcph`, `localbvcph` |

`Coolflow` and `LocalCoolflow` integrate between `lowT` and `highT`
(defaults 0.1 and 4.0 keV), weighting the emission measure by the inverse
bolometric emissivity. Set `slope` to multiply the weights by
`(T / highT)^slope`. The default zero gives the ordinary isobaric flow.
A positive slope suppresses cooler emission. Use `slope=FitParam(0.5)`
to fit it.

The cooling-plus-heating models take `peakT` (default 2.2 keV) and integrate
from 0.01 to 50 keV. At `peakT ≥ 1` keV, the heating term uses the
emissivity at 1 keV and scales as `(T/peakT)^2.5`, following the effective
XSPEC 12.15 prescription. Below 1 keV the model uses cooling alone.

All cooling-flow families use the AtomDB CIE backend (`switch=2`) and
10 logarithmic temperature samples by default. Increase `ntemps` to refine
the temperature integral. The `V` and `B` variants follow the abundance
and broadening conventions of Cempow.

The default `bolometric=:xspec` uses the XSPEC grid of 1,000 logarithmic
energy edges from 0.0105 to 1,000 keV with midpoint weighting.
`bolometric=:direct` integrates the tabulated continuum and uses the
original resolved-line energies. Check this choice when heating and cooling
nearly cancel in `Cph`. These models use AtomDB emissivities. XSPEC's legacy
`cflow` uses a Raymond–Smith emissivity table and a fixed 10⁷ K pivot.
[XSPEC cflow manual](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/XSmodelCflow.html)

### Cosmological and local normalization

| Models | Meaning of `K` or `norm` |
| --- | --- |
| `Coolflow`, `Cph`, and their cosmological variants | Mass accretion rate in solar masses per year |
| `LocalCoolflow`, `LocalCph`, and their variants | Mass accretion rate divided by distance squared, in units of 10⁻¹⁴ solar masses per year per square parsec |

The cosmological models derive distance from `redshift` (default 0.1) with
`CoolingCosmology(H0=70.0, q0=0.0, lambda0=0.73)`. You can supply an
independent `distance_mpc`. Use `normalization_redshift` to keep the
redshift-dependent distance and photon arrival-rate factor fixed while
varying the spectral shift. If distance is derived from redshift, the
normalization redshift must be positive.

For the local models, use `K = (mdot / distance_pc^2) / 1e-14` with
`mdot` in solar masses per year. The model includes the geometric factor
`1/(4π)`. The signed `redshift` (default zero) controls the spectral shift
independently. A negative value blueshifts the lines.

```julia
model = pl.Bvcoolflow(db; lowT=0.3, highT=4.0, redshift=0.08,
                      K=25.0, Fe=FitParam(0.5), velocity=200.0)
flux = invokemodel(edges, model)

local_model = pl.LocalCoolflow(db; lowT=0.2, highT=1.2,
    redshift=FitParam(-0.0002; lower_limit=-0.01, upper_limit=0.01),
    K=0.025)  # 1e-9 solar masses per year at 2,000 pc
local_flux = invokemodel(edges, local_model)
```
