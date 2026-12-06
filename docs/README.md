# XRayPlasmaModels.jl documentation

The [quick start](../README.md#quick-start) shows how to load CIE files, evaluate
APEC, and construct a SpectralFitting model. The model guides use `db` for the
loaded AtomDB handle and `edges` for the observed bin edges in keV. Examples
with unqualified model names assume `using XRayPlasmaModels` and, for fitting,
`using SpectralFitting`.

| Guide | Topics |
| --- | --- |
| [Loading AtomDB](loading.md) | Data files, loader signatures, precision, and physical constants |
| [Fitting with SpectralFitting.jl](fitting.md) | Parameter setup, model evaluation, and spectrum caching |
| [CIE models](models/cie.md) | APEC, temperature distributions, cooling flows, abundances, and broadening |
| [NEI models](models/nei.md) | Ionizing and recombining plasmas, shocks, equilibrium synthesis, and experimental custom NEI models |
| [Custom line profiles](models/line-profiles.md) | Julia callbacks, fit parameters, and the ISIS square-top example |
| [Resonance scattering](models/resonance-scattering.md) | Experimental APEC and recombining NEI variants, data requirements, and validation |
| [Searching emission lines](line-search.md) | Transition IDs, emissivities, line ratios, and model-weighted rankings |
| [Validation and benchmarks](validation.md) | Synthetic FITS tests, XSPEC comparison, and notebooks |
