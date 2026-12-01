# Fitting with SpectralFitting.jl

Pass an `AtomDB` handle from the [loader](loading.md) to an uppercase
constructor. These models are additive, and `invokemodel` evaluates them on
an observed energy grid in keV. See each [model family](README.md) for the
meaning and units of `K`.

```julia
using XRayPlasmaModels, SpectralFitting

model = Apec(db; kT = 0.8, K = 1e-3, abundance = FitParam(0.5), redshift = 0.01)
flux = invokemodel(edges, model)
```

For `Apec(db)`, abundance and redshift start frozen. Use `FitParam` for custom
bounds or to thaw a parameter. The adapter supports SpectralFitting 0.7.3 and
0.7.4. The models use FITSFiles.jl to read the tables and run without an XSPEC
runtime dependency.

Fit-ready APEC, Wdem, Cempow, CIEDEM, and cooling-flow models cache CIE spectra on
the current energy grid when the grid, redshift, and velocity repeat. Temperature weights and normalization are still
evaluated at each trial. Free abundances use separate contributions for the
affected elements or tied abundance groups. The cache retains up to 64 MiB of
spectral templates per component, and trials with active redshift or velocity
derivatives use direct synthesis. With multiple Julia threads, direct synthesis
can split broadened models across temperature nodes.

Pass `cache_spectra=false` to compare with direct synthesis.
For `CIEDEM` with `method=:component_temperature`, the cache holds the integrated
continuum and the line profiles are evaluated at the component temperatures.
The [fit-grid cache notebook](../benchmarks/fit_grid_cache.ipynb) checks spectrum
and gradient agreement and measures warm objective and gradient times.
