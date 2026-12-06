# Loading AtomDB

Use `XRayPlasmaModels.load` to open local AtomDB FITS files. The returned
`AtomDB` object contains the tables for spectrum evaluation, fitting, and
CIE line searches. Temperature slices and ion eigensystems are read as needed.
Keep the files in place and reuse the database across models.

## Data files

| Model or task | Files to unpack |
| --- | --- |
| APEC, multi-temperature CIE, cooling flows, custom CIE, and line searches | `*_line.fits` and `*_coco.fits` from the same CIE release |
| Built-in NEI, including `Equil`, and custom NEI | `*_nei_line.fits` and `*_nei_comp.fits` from the same NEI release, plus a compatible eigenvector FITS file |
| Sedov variants | The NEI files and `sedov.fits` |
| Resonance scattering with a positive column | Emissivity files whose line table includes oscillator strengths, plus an eigenvector file for the ion fractions |

For the examples in these guides, use `atomdb_v3.1.3.tar.bz2` for CIE or
`atomdb_v3.1.3_nei.tar.bz2` for NEI. The NEI examples use
`eigen_v3.1.0.fits` from the separate `eigen_v3.1.0.fits.bz2` download.
You can also use the corresponding FITS files from an XSPEC installation.
[AtomDB release archive](https://hea-www.cfa.harvard.edu/AtomDB/releases/)

For Sedov, look for `sedov.fits` in your XSPEC model data directory or find it
through HEASARC's model data service. Pass its local path as `sedovfile`.
[XSPEC model data](https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html)

## CIE tables

Pass the shared path prefix of the line and continuum tables. For
`apec_v3.1.3_line.fits` and `apec_v3.1.3_coco.fits`, the prefix ends at
`apec_v3.1.3`. If you renamed the files or keep them in different directories,
pass both paths explicitly.

```julia
import XRayPlasmaModels as pl

prefix = "/path/to/apec_v3.1.3"
db = pl.load(prefix)

# Equivalent when the files use these names.
db = pl.load("/path/to/apec_v3.1.3_line.fits", "/path/to/apec_v3.1.3_coco.fits")
```

For a CIE-only resonance-scattering model, supply `cie_eigenfile` with the
CIE pair. [Resonance scattering](models/resonance-scattering.md)

## NEI and combined tables

Choose the form that matches where you keep your files. In every case,
`eigenfile` is the path to the unpacked eigenvector FITS file.

```julia
eigenfile = "/path/to/eigen_v3.1.0.fits"

# NEI only.
nei_db = pl.load(; nei=prefix, eigenfile)

# CIE and NEI pairs in the same directory, with the same prefix.
db = pl.load(prefix; eigenfile)

# CIE prefix and two explicit NEI emissivity paths.
db = pl.load(prefix;
    nei=("/other/path/ion_lines.fits", "/other/path/ion_continuum.fits"),
    eigenfile)

# NEI with the additional Sedov profile.
sedov_db = pl.load(; nei=prefix, eigenfile, sedovfile="/path/to/sedov.fits")
```

A positional prefix with `eigenfile` also works for NEI-only data when both
CIE files are absent. To combine pairs with different prefixes, pass the NEI
prefix as `nei`. A combined database keeps separate CIE and NEI emissivity
caches and can reuse the eigenvector file for CIE resonance scattering.

## Precision and physical constants

The default storage types for continuum data, line energies, and line
emissivities are `Float32`, `Float64`, and `Float32`, respectively. For
comparisons that need double-precision storage throughout, pass
`AtomDB{Float64,Float64,Float64}` as the first argument.

```julia
db64 = pl.load(pl.AtomDB{Float64,Float64,Float64}, prefix)
```

The default `constants=:codata2022` applies to energy conversion, thermal
broadening, and cooling-flow normalization. Use `constants=:legacy` to
reproduce the original constants used in the package's XSPEC comparisons.

The explicit forms `pl.load(pl.AtomDB, prefix)` and `pl.AtomDB(prefix)` also
work. The short form `pl.load(prefix)` selects the database type for you.
