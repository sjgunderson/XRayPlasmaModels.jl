# Validation and benchmarks

Run `julia --project -e 'using Pkg; Pkg.instantiate(); Pkg.test()'` to check the
FITS loader, binning, interpolation, redshift, and abundance scaling against
synthetic tables. In an environment with XRayPlasmaModels, SpectralFitting, and FITSIO installed,
run `julia test/spectralfitting.jl` to check the additive model interface.
The tests use FITSIO to write the synthetic tables.

For a direct comparison, run `julia test/xspec_parity.jl /path/to/apec_v3.0.9`
in an environment with XRayPlasmaModels and `LibXSPEC_jll` installed. The comparison pins
both evaluators to the supplied FITS pair, reports checksums and the XSPEC
library package version, and checks the bin-by-bin agreement on broad and
fine grating grids for plain APEC. The package tests also cover element
scaling, reference tables, and the broadened variants with synthetic tables.

The notebooks cover additional scenarios.

| Notebook | Checks |
| --- | --- |
| [Fit-grid cache](../benchmarks/fit_grid_cache.ipynb) | Cached and direct spectra, fit objectives, gradients, and timing |
| [Single-line resonance scattering](../benchmarks/rsapec_validation.ipynb) | APEC line attenuation with an optional XSPEC `rsgauss` comparison |
| [Resonance-scattering model families](../benchmarks/resonance_scattering_validation.ipynb) | All six APEC and recombining NEI variants, ion indexing, and fitting |
