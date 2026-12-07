# XRayPlasmaModels.jl

XRayPlasmaModels.jl computes optically thin X-ray spectra in Julia from local
AtomDB tables. Evaluate a spectrum on an energy grid or use the same plasma
model in SpectralFitting.jl. Use built-in models for equilibrium and
nonequilibrium plasmas, or supply your own temperature distribution, ion
populations, or intrinsic emission-line profile.

## Quick start

Use Julia 1.10 or later. Install this development branch in the Julia
environment where you analyze your spectra.

```julia
using Pkg

Pkg.add(url="https://github.com/sjgunderson/XRayPlasmaModels.jl",
        rev="custom-line-profiles")
```

If you already have a local checkout of the branch, you can use
`Pkg.develop(path="/path/to/XRayPlasmaModels.jl")`.

To evaluate APEC, unpack the matching CIE line and continuum files and pass
their shared path prefix to the loader. The example uses
`apec_v3.1.3_line.fits` and `apec_v3.1.3_coco.fits`. [Where to get the files](docs/loading.md#data-files)

```julia
import XRayPlasmaModels as pl

db = pl.load("/path/to/apec_v3.1.3")
edges = range(0.3, 8.0; length=2001)  # observed energy bin edges in keV
flux = pl.apec(edges, db; kT=0.8, abundance=0.5, redshift=0.01, norm=1e-3)
```

The 2,000 output values are photon fluxes integrated over each bin, in
photons cm⁻² s⁻¹. Divide by `diff(edges)` for the bin-averaged flux density per
keV. Reuse `db` when evaluating another model with the same tables.

For fitting, install SpectralFitting.jl and use the uppercase constructor.
`K` is the fitting equivalent of `norm`. [Installation and fitting guide](docs/fitting.md)

```julia
using SpectralFitting: FitParam, invokemodel

model = pl.Apec(db; kT=0.8, K=1e-3,
                abundance=FitParam(0.5; lower_limit=0.0, upper_limit=5.0),
                redshift=0.01)
model_flux = invokemodel(edges, model)
```

## Documentation

- [Choose a model](docs/README.md#choose-a-model) for a single temperature, a temperature distribution, a cooling flow, or an ionization history.
- [Load AtomDB](docs/loading.md) for CIE, NEI, Sedov, or resonance scattering.
- [Define a custom CIE model](docs/models/custom-cie.md) with a function, temperature bins, or discrete components.
- [Define a custom NEI model](docs/models/custom-nei.md) with ion fractions or temperature histories. This interface is experimental.
- [Set a custom line profile](docs/models/line-profiles.md) for either custom plasma model.
- [Search emission lines](docs/line-search.md) by transition, temperature, or CIE model.

[Full documentation index](docs/README.md)
