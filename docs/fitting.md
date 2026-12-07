# Fitting with SpectralFitting.jl

Load SpectralFitting alongside XRayPlasmaModels to use fit-ready additive
models. This branch supports SpectralFitting 0.7.3 and 0.7.4.

## Install SpectralFitting

In the Julia package prompt (press `]`), add AstroRegistry once if it is
absent, then install a compatible SpectralFitting version in the same
environment as XRayPlasmaModels. [SpectralFitting 0.7 documentation](https://juliaastro.org/SpectralFitting.jl/v0.7/)

```text
registry add https://github.com/astro-group-bristol/AstroRegistry
add SpectralFitting@0.7.4
```

## Set and evaluate fit parameters

Construct the model with a loaded AtomDB object. The example below evaluates
the starting spectrum on observed energy bin edges in keV. Use the model
in a SpectralFitting fit problem to compare it with data through the
instrument response. [SpectralFitting walkthrough](https://juliaastro.org/SpectralFitting.jl/v0.7/walkthrough/)

```julia
import XRayPlasmaModels as pl
using SpectralFitting: FitParam, invokemodel

db = pl.load("/path/to/apec_v3.1.3")
edges = range(0.3, 8.0; length=2001)
model = pl.Apec(db;
    kT=FitParam(0.8; lower_limit=0.2, upper_limit=3.0),
    abundance=FitParam(0.5; lower_limit=0.0, upper_limit=5.0),
    redshift=0.01, K=1e-3)
flux = invokemodel(edges, model)
```

With `Apec`, numeric `kT` and `K` are free, while numeric `abundance` and
`redshift` are frozen. `FitParam` lets you set explicit bounds and choose whether
a parameter is frozen. Numeric callback parameters in `CIEDEM` and `CustomNEI`
are fixed by default, including those passed through `profile_parameters`.

Use `K` for the additive model normalization and `norm` for the corresponding
standalone evaluator. APEC uses the XSPEC plasma normalization, which scales
the volume integral of the electron and hydrogen number density product by
distance and redshift. [XSPEC APEC normalization](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/XSmodelApec.html)

For cooling flows, `K` is expressed in terms of a mass accretion rate.
Its units depend on whether the model uses a cosmological or local distance.
[Cooling-flow normalization](models/cie.md#cosmological-and-local-normalization)

## Repeated evaluation

Fit-ready APEC, Wdem, Cempow, CIEDEM, and cooling-flow models can reuse CIE
spectral templates while the energy grid, redshift, and velocity stay fixed.
Temperature weights and normalization are recalculated at each trial. The
cache can store up to 64 MiB of templates per component. Evaluations with
active redshift or velocity derivatives use direct synthesis. Set
`cache_spectra=false` to evaluate directly for comparison.

For a custom profile, `CIEDEM` evaluates the lines at each trial.
`method=:component_temperature` can still cache the continuum.
[Fit-grid cache notebook](../benchmarks/fit_grid_cache.ipynb)
