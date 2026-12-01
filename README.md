# XRayPlasmaModels.jl

XRayPlasmaModels.jl evaluates optically thin X-ray plasma spectra in Julia
from local AtomDB FITS tables. It supports collisional ionization equilibrium
(CIE), nonequilibrium ionization (NEI), and experimental resonance scattering.
Evaluate a spectrum directly or fit the same models with SpectralFitting.jl.

## Quick start

Use Julia 1.10 or later. Add the local checkout to the Julia environment
where you want to use the models.

```julia
using Pkg
Pkg.develop(path="/path/to/XRayPlasmaModels.jl")
```

Give `load` the common filename prefix of the CIE line and continuum files.

```julia
import XRayPlasmaModels as pl

# Opens apec_v3.1.3_line.fits and apec_v3.1.3_coco.fits.
db = pl.load("/path/to/apec_v3.1.3")
edges = range(0.3, 8.0; length=2001)  # observed energy bin edges in keV
flux = pl.apec(edges, db; kT=0.8, abundance=0.5, redshift=0.01, norm=1e-3)
```

The result contains one integrated photon flux in photons cm⁻² s⁻¹ per bin.
Reuse `db` across evaluations so the package can reuse the loaded temperature
slices.

With SpectralFitting installed, construct a fit-ready additive model from the
same database. Standalone evaluators use `norm`, and fit-ready models use `K`.

```julia
using SpectralFitting

model = pl.Apec(db; kT=0.8, K=1e-3, abundance=FitParam(0.5), redshift=0.01)
flux = invokemodel(edges, model)
```

## Documentation

- [Loading AtomDB](docs/loading.md) covers data downloads, explicit FITS
  paths, NEI-only and combined loading, Sedov, and storage precision.
- [CIE models](docs/models/cie.md) covers APEC, Wdem, Cempow, cooling flows,
  and [custom DEMs](docs/models/cie.md#custom-differential-emission-measures).
- [NEI models](docs/models/nei.md) covers Nei, Rnei, Gnei, Pshock, Npshock,
  Sedov, Equil, and the [experimental custom NEI interface](docs/models/nei.md#experimental-custom-nei).
- [Resonance scattering](docs/models/resonance-scattering.md) covers the
  experimental APEC and recombining NEI variants.
- [Fitting](docs/fitting.md), [line searches](docs/line-search.md), and
  [validation](docs/validation.md) cover the associated workflows.

[Documentation index](docs/README.md)
