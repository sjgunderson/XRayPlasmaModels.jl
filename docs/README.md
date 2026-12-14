# XRayPlasmaModels.jl documentation

The quick start installs the package, loads an AtomDB database, and evaluates
an APEC spectrum. The examples below use `db` for the loaded database and
`edges` for an increasing vector of observed energy bin edges in keV.
[Quick start](../README.md#quick-start)

## Choose a model

CIE assumes the charge-state populations are in equilibrium at the local
electron temperature. NEI uses ion populations that depend on the plasma's
history or on fractions you supply.

| What you want to model | Start with | Guide |
| --- | --- | --- |
| An equilibrium plasma at one temperature | `Apec`, or `Bapec` for thermal and Gaussian velocity broadening | [CIE models](models/cie.md#apec-variants-and-abundance-tables) |
| An equilibrium temperature distribution or cooling flow | `Wdem`, `Cempow`, or a cooling-flow model | [CIE models](models/cie.md#multi-temperature-models) |
| A temperature distribution from a function, table, or simulation | `CIEDEM` | [Custom CIE models](models/custom-cie.md) |
| A plasma ionizing or recombining from a specified initial state | `Nei`, `Rnei`, or `Gnei` | [NEI models](models/nei.md) |
| A plane-parallel shock or Sedov–Taylor remnant | `Pshock`, `Npshock`, or `Sedov` | [NEI models](models/nei.md#shocks-and-remnants) |
| Ion fractions or temperature histories from your own calculation | `CustomNEI` (experimental) | [Custom NEI models](models/custom-nei.md) |
| An intrinsic line shape such as a square top or asymmetric profile | `LineProfile` or `LineProfileDensity` with `CIEDEM` or `CustomNEI` | [Custom line profiles](models/line-profiles.md) |
| Neutral iron Kα fluorescence | `Feklor` or `Zbfeklor` | [Fe Kα fluorescence](models/feklor.md) |
| Resonance scattering out of the beam | `Rsapec` or `Rsrnei` (experimental) | [Resonance scattering](models/resonance-scattering.md) |
| Compton reflection of a continuum from neutral material | `Reflect` | [Neutral reflection](models/reflect.md) |

Uppercase names construct SpectralFitting models. Each family guide
lists the lowercase functions for standalone spectrum evaluation.

## Working with spectra

- [Loading AtomDB](loading.md) lists the files for each plasma model and how to open them.
- [Fitting with SpectralFitting.jl](fitting.md) covers installation, parameter bounds, normalization, and caching.
- [Searching emission lines](line-search.md) covers transition IDs, emissivities, and line ratios.
- [Validation and benchmarks](validation.md) describes the test suite, XSPEC comparisons, and notebooks.
