# Validation and benchmarks

These checks are available from a local checkout of XRayPlasmaModels.jl.
The standard test suite uses synthetic FITS tables to exercise the loader,
temperature interpolation, abundance scaling, binning, and redshift. It
also checks the custom CIE and NEI evaluators and intrinsic line profiles.

```sh
julia --project -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

The package reads emissivity tables with FITSFiles.jl. The tests use
FITSIO.jl to write their synthetic fixtures.

## Fitting and XSPEC comparisons

For the standalone fitting integration test, install XRayPlasmaModels,
SpectralFitting, and FITSIO in the active environment and run
`julia test/spectralfitting.jl` from the checkout.

For a direct XSPEC comparison, install XRayPlasmaModels and
`LibXSPEC_jll` in the active environment and run
`julia test/xspec_parity.jl /path/to/apec_v3.0.9`. The comparison points
both implementations at the same CIE FITS pair, reports the file checksums
and XSPEC library version, and checks the bin-by-bin agreement for plain
APEC on broad and fine grating grids.

## Notebooks

| Notebook | What it checks |
| --- | --- |
| [Fit-grid cache](../benchmarks/fit_grid_cache.ipynb) | Cached and direct spectra, fit objectives, gradients, and timing |
| [Single-line resonance scattering](../benchmarks/rsapec_validation.ipynb) | APEC line attenuation with an optional XSPEC `rsgauss` comparison |
| [Resonance-scattering model families](../benchmarks/resonance_scattering_validation.ipynb) | All six APEC and recombining NEI variants, ion indexing, and fitting |
