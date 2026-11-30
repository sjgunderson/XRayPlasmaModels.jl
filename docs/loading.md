# Loading AtomDB

`XRayPlasmaModels.load` opens local AtomDB tables and returns an `AtomDB`
handle. Use the same handle for spectrum evaluation, fitting, and CIE line
queries. The loader indexes the FITS files up front and loads temperature
slices and ion eigensystems on demand. Keep the files available during use.

## Data files

| Use | Required files |
| --- | --- |
| APEC, Wdem, Cempow, cooling flows, and line searches | Matching `*_line.fits` and `*_coco.fits` CIE tables |
| NEI families, including Equil | Matching `*_nei_line.fits` and `*_nei_comp.fits` tables plus an eigenvector FITS file |
| Sedov variants | All NEI files plus `sedov.fits` |
| Resonance scattering with positive column | Line tables with oscillator strengths and ion fractions. CIE uses `cie_eigenfile` or the eigenvectors from a combined load. NEI uses its standard `eigenfile`. |

Download and unpack the CIE and NEI archives for your AtomDB release or use
the corresponding tables from an XSPEC installation. For example, AtomDB 3.1.3
emissivities can be used with `eigen_v3.1.0.fits`, distributed separately as
`eigen_v3.1.0.fits.bz2`. Pass the decompressed FITS file to the loader. The CIE
loader accepts both fixed-width and variable-length continuum columns.
[AtomDB downloads](https://www.atomdb.org/download.php) ·
[AtomDB release archive](https://hea-www.cfa.harvard.edu/AtomDB/releases/)

Find the Sedov profile in the XSPEC model data directory if the data is
already installed. You can also download the profile through HEASARC's
model data service. Pass its local path as `sedovfile`.
[XSPEC model data](https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html)

## CIE tables

A prefix is the shared part of the filenames, including the directory and
version if present. You can also pass both full filenames.

```julia
import XRayPlasmaModels as pl

prefix = "/path/to/apec_v3.1.3"
db = pl.load(prefix)
db = pl.load("/path/to/apec_v3.1.3_line.fits", "/path/to/apec_v3.1.3_coco.fits")
```

For CIE [resonance scattering](models/resonance-scattering.md), pass
`cie_eigenfile` to load the equilibrium ion fractions alongside the CIE pair.

## NEI and combined tables

Pass `eigenfile` with a prefix to look for both CIE and NEI tables under that
prefix. This also works with an NEI-only prefix when both CIE files are absent.
To explicitly load only NEI, pass the prefix as the `nei` keyword. If the
tables have different prefixes, pass the CIE prefix or the two CIE paths
positionally and supply the NEI prefix or a tuple of NEI paths as `nei`.

```julia
eigenfile = "/path/to/eigen_v3.1.0.fits"

combined = pl.load(prefix; eigenfile)
nei_only = pl.load(; nei=prefix, eigenfile)
separate = pl.load(prefix; nei=("/other/path/ion_lines.fits",
                               "/other/path/ion_continuum.fits"), eigenfile)
with_sedov = pl.load(; nei=prefix, eigenfile, sedovfile="/path/to/sedov.fits")
```

A combined load can reuse `eigenfile` for the CIE ion fractions needed by
resonance scattering. It keeps separate caches for CIE and NEI emissivities.

## Precision and physical constants

By default, `load` uses Float32 for continuum values, Float64 for line
energies, and Float32 for line emissivities. Pass `AtomDB{C,E,F}` as the first
argument to choose those three types explicitly.

```julia
db64 = pl.load(pl.AtomDB{Float64,Float64,Float64}, prefix)
```

Existing calls such as `pl.load(pl.AtomDB, prefix)` and the direct
`pl.AtomDB(prefix)` constructor also work.

Both interfaces default to CODATA 2022 for line energy conversion, thermal
broadening, and cooling-flow normalization. Pass `constants=:legacy` to
select the original constants used in XSPEC comparisons. The element masses,
parsec and year conversions, and solar mass are shared by both presets.
