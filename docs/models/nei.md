# Nonequilibrium ionization (NEI) models

The AtomDB NEI implementation supports ionization from neutral metals (`nei`),
evolution from an initial equilibrium (`rnei`), generalized ionization (`gnei`),
plane-parallel shocks (`pshock`, `npshock`), Sedov–Taylor remnants (`sedov`),
and equilibrium synthesis (`equil`).
Load the AtomDB 3.x NEI emissivity pair
(`*_nei_line.fits`, `*_nei_comp.fits`) and an uncompressed eigenvector FITS
file compatible with the emissivity release. The [loading guide](../loading.md)
lists the required files and links to their sources.

```julia
db = XRayPlasmaModels.load("/path/to/apec_v3.1.3"; eigenfile = "/path/to/eigen_v3.1.0.fits")
flux = nei(edges, db; kT = 0.8, tau = 3e10, abundance = 0.5, norm = 1e-3)
recombining = Rnei(db; kT = 0.8, kT_init = 3.0, tau = FitParam(3e10), K = 1e-3)
```

The prefix form also opens the CIE pair if it is present under the same prefix.
Use `XRayPlasmaModels.load(; nei=prefix, eigenfile=path)` to open only the NEI
data, or set `nei=(line_path, continuum_path)` for explicit NEI filenames.
The two emissivity sets have separate lazy caches.

Temperatures are in keV and `tau` is the electron-density-integrated age
in s cm⁻³. Direct evaluations take `norm`, and SpectralFitting constructors
take `K`. The base evaluators also have in-place forms such as `gnei!` and
`pshock!` that write into a supplied output vector.

| Family | Standalone evaluators | SpectralFitting constructors |
| --- | --- | --- |
| Ionizing | `nei`, `vnei`, `vvnei`, `bnei`, `bvnei`, `bvvnei` | `Nei`, `Vnei`, `Vvnei`, `Bnei`, `Bvnei`, `Bvvnei` |
| Recombining | `rnei`, `vrnei`, `vvrnei`, `brnei`, `bvrnei`, `bvvrnei` | `Rnei`, `Vrnei`, `Vvrnei`, `Brnei`, `Bvrnei`, `Bvvrnei` |
| Generalized ionizing | `gnei`, `vgnei`, `vvgnei`, `bgnei`, `bvgnei`, `bvvgnei` | `Gnei`, `Vgnei`, `Vvgnei`, `Bgnei`, `Bvgnei`, `Bvvgnei` |
| Plane-parallel shock | `pshock`, `vpshock`, `vvpshock`, `bpshock`, `bvpshock`, `bvvpshock` | `Pshock`, `Vpshock`, `Vvpshock`, `Bpshock`, `Bvpshock`, `Bvvpshock` |
| Unequal-temperature plane-parallel shock | `npshock`, `vnpshock`, `vvnpshock`, `bnpshock`, `bvnpshock`, `bvvnpshock` | `Npshock`, `Vnpshock`, `Vvnpshock`, `Bnpshock`, `Bvnpshock`, `Bvvnpshock` |
| Sedov–Taylor remnant | `sedov`, `vsedov`, `vvsedov`, `bsedov`, `bvsedov`, `bvvsedov` | `Sedov`, `Vsedov`, `Vvsedov`, `Bsedov`, `Bvsedov`, `Bvvsedov` |
| Equilibrium | `equil`, `vequil`, `bequil`, `bvequil` | `Equil`, `Vequil`, `Bequil`, `Bvequil` |

The base variants tie C, N, O, Ne, Mg, Si, S, Ar, Ca, Fe, and Ni to
`abundance`. The `v` variants expose those elements and He independently.
The `v` variants of the ionizing, recombining, and shock models also expose
`H`. Set `H=0` to omit hydrogen emission.
The `vv` variants expose all elements from H through Zn. Use `K_abundance` for
potassium in SpectralFitting and `K` in standalone evaluations.
`abundance_table` selects the reference table, and `trace_abundance` sets the
multipliers for elements without an explicit abundance parameter.

Only the `b` variants offer `velocity`, a Gaussian sigma in km/s.
They enable thermal line broadening by default. Set `thermal_broadening=false`
for velocity-only broadening.

```julia
model = Bvrnei(db; kT=0.8, kT_init=3.0, Fe=FitParam(0.4), velocity=200.0)
```

For `Gnei`, `kT` selects the emissivities and `kT_ave` is the
ionization-age-averaged temperature used for the charge-state calculation.
The two temperatures are in keV. Setting them equal gives the same spectrum
as `Nei` at the same `tau`.

For `Pshock`, `tau_low` and `tau_high` bound the ionization ages in s cm⁻³.
The model averages ion populations over that interval with uniform emission
measure per unit age and uses a single `kT` for the emitted spectrum. Equal
bounds give the single-age `Nei` spectrum. In SpectralFitting, `tau_low`
defaults to zero and starts frozen, and `tau_high` defaults to `1e11`.

```julia
generalized = Gnei(db; kT=0.8, kT_ave=1.4, tau=3e10, K=1e-3)
shock = Bvpshock(db; kT=0.8, tau_high=3e11, Fe=FitParam(0.4), velocity=200.0, K=1e-3)
```

For `Npshock` and `Sedov`, `kT` is the mean shock temperature and `kT_e`
is the electron temperature immediately behind the shock, both in keV.
As in XSPEC, the larger input is interpreted as the mean shock temperature.
The models propagate the ion populations along the sampled electron-temperature
histories. With equal temperatures, `Npshock` reduces to `Pshock` at the same
age bounds. `Sedov` uses `tau`, the current postshock electron density times
the remnant age, and integrates spectra over the remnant's emission measure.

`Sedov` also requires XSPEC's `sedov.fits` profile. Pass its local path to
`load` as `sedovfile`. The same database handle can serve the other NEI
families. [XSPEC model data](https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html)

```julia
db = XRayPlasmaModels.load("/path/to/apec_v3.1.3";
    eigenfile="/path/to/eigen_v3.1.0.fits", sedovfile="/path/to/sedov.fits")
plane = Npshock(db; kT=1.0, kT_e=0.5, tau_high=3e11, K=1e-3)
remnant = Bvsedov(db; kT=1.0, kT_e=0.5, tau=3e11, Fe=FitParam(0.4), velocity=200.0, K=1e-3)
```
