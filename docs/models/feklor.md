# Neutral Fe Kα fluorescence

The Fe Kα models use seven components with fixed rest energies, natural widths,
and relative photon fluxes from Hölzer et al. (1997). They can be evaluated
without loading AtomDB. [Paper](https://doi.org/10.1103/PhysRevA.56.4554)

| Standalone | SpectralFitting | Profile | Shape parameters |
| --- | --- | --- | --- |
| `feklor` | `Feklor` | Lorentzians | |
| `zfeklor` | `Zfeklor` | Lorentzians | `redshift` |
| `bfeklor` | `Bfeklor` | Voigts | `velocity` |
| `zbfeklor` | `Zbfeklor` | Voigts | `velocity`, `redshift` |

`velocity` is the Gaussian velocity dispersion σ in km/s. The Gaussian energy
width of each component is `E₀ * velocity / c`. The redshifted variants evaluate
at source-frame energies `E_obs * (1 + redshift)` and scale the integrated
photon rate by `1 / (1 + redshift)`.

```julia
using XRayPlasmaModels

edges = range(6.30, 6.45; step=0.0005)
flux = zbfeklor(edges; norm=1e-4, velocity=180.0, redshift=0.003)
```

The standalone functions return integrated photon flux per observed energy bin.
Their in-place forms take `output` before `edges`. Each component is normalized
over positive energies, and the returned flux includes only the part captured
by the supplied grid.

```julia
using SpectralFitting

line = Zbfeklor(K=1e-4, redshift=0.003,
                velocity=FitParam(180.0; lower_limit=1.0, upper_limit=2000.0))
flux = invokemodel(edges, line)
```

`K` and `norm` are the total source-frame photon flux of the complex in photons
cm⁻² s⁻¹. Numeric `redshift` and `velocity` settings are frozen in the fit.
Pass a `FitParam` to let either vary.

All four variants use the integrated flux ratios from the XSPEC 12.15.0d
correction. The tabulated weights sum to 0.998, so the model divides them by
their sum to make `K` the total flux while preserving every ratio.
[XSPEC manual](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/XSmodelFeklor.html)
· [XSPEC patch notes](https://heasarc.gsfc.nasa.gov/docs/software/xspec/issues/archive/issues.12.15.0f.html)
