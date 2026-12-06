# Nonequilibrium ionization (NEI) models

Use an NEI model when the charge-state populations depend on the plasma's
history. Load the AtomDB NEI line and continuum tables and a compatible
eigenvector FITS file. [NEI data and loading](../loading.md#nei-and-combined-tables)

```julia
import XRayPlasmaModels as pl
using SpectralFitting: FitParam, invokemodel

prefix = "/path/to/apec_v3.1.3"
eigenfile = "/path/to/eigen_v3.1.0.fits"
db = pl.load(; nei=prefix, eigenfile)
edges = range(0.3, 8.0; length=2001)

flux = pl.nei(edges, db; kT=0.8, tau=3e10, abundance=0.5, norm=1e-3)
recombining = pl.Rnei(db; kT=0.8, kT_init=3.0, tau=FitParam(3e10), K=1e-3)
fit_flux = invokemodel(edges, recombining)
```

Temperatures are in keV. The ionization age `tau` is the time integral of
electron density, in s cm⁻³. Standalone evaluators take `norm` and return
integrated photon flux per bin. SpectralFitting constructors take `K`.
For base evaluators with an in-place form, such as
`nei!(output, edges, db; ...)`, supply a vector with one entry per bin.

## Model families

| Model | When to use it | Standalone evaluator |
| --- | --- | --- |
| `Nei` | The metals start neutral and evolve at the emitting temperature `kT`. | `nei` |
| `Rnei` | The plasma starts in equilibrium at `kT_init` and evolves at `kT`. | `rnei` |
| `Gnei` | The temperature that sets the ion populations differs from the emitting temperature. | `gnei` |
| `Pshock` | A plane-parallel shock emits at a constant temperature over a range of ionization ages. | `pshock` |
| `Npshock` | A plane-parallel shock starts with a different electron and mean shock temperature. | `npshock` |
| `Sedov` | A Sedov–Taylor remnant needs temperature and ionization histories across its flow. | `sedov` |
| `Equil` | The equilibrium spectrum should use the ion-resolved NEI emissivities. | `equil` |

For `Gnei`, `kT` sets the emissivities and `kT_ave` is the
ionization-age-averaged temperature used for the charge-state calculation.
Setting them equal recovers the `Nei` spectrum at the same `tau`.

## Abundances and broadening

The base variants tie C, N, O, Ne, Mg, Si, S, Ar, Ca, Fe, and Ni to
`abundance`. The `V` variants expose those elements and He independently.
They also expose H, except in `Vequil` and `Bvequil`. Set `H=0` in a
variant that exposes it to omit hydrogen emission. The `Vv` variants expose
H through Zn. Use `K_abundance` for potassium in SpectralFitting and `K`
in standalone evaluations. Use `abundance_table` to change the reference
composition and `trace_abundance` to set the multipliers for elements without
an explicit parameter.

The `B` variants enable thermal line broadening by default and expose
`velocity`, the additional Gaussian standard deviation in km/s.
Set `thermal_broadening=false` for velocity-only broadening.

| Family | Abundance variants | Broadened variants |
| --- | --- | --- |
| `Nei` | `Vnei`, `Vvnei` | `Bnei`, `Bvnei`, `Bvvnei` |
| `Rnei` | `Vrnei`, `Vvrnei` | `Brnei`, `Bvrnei`, `Bvvrnei` |
| `Gnei` | `Vgnei`, `Vvgnei` | `Bgnei`, `Bvgnei`, `Bvvgnei` |
| `Pshock` | `Vpshock`, `Vvpshock` | `Bpshock`, `Bvpshock`, `Bvvpshock` |
| `Npshock` | `Vnpshock`, `Vvnpshock` | `Bnpshock`, `Bvnpshock`, `Bvvnpshock` |
| `Sedov` | `Vsedov`, `Vvsedov` | `Bsedov`, `Bvsedov`, `Bvvsedov` |
| `Equil` | `Vequil` | `Bequil`, `Bvequil` |

The lowercase spelling of each variant evaluates the spectrum directly,
for example `pl.bvrnei(edges, db; ...)`.

## Shocks and remnants

`Pshock` averages ion populations over `tau_low` to `tau_high` with uniform
emission measure per unit ionization age. A single `kT` sets the emissivities.
Equal age bounds give the single-age `Nei` spectrum. In SpectralFitting,
`tau_low` defaults to zero and starts frozen, and `tau_high` defaults to `1e11`.

```julia
shock = pl.Bvpshock(db; kT=0.8, tau_high=3e11,
                    Fe=FitParam(0.4), velocity=200.0, K=1e-3)
```

For `Npshock` and `Sedov`, use `kT` for the mean shock temperature and
`kT_e` for the electron temperature immediately behind the shock. Both are
in keV. The larger of the two inputs is treated as the mean temperature,
as in XSPEC. The models evolve the ion populations along their sampled
electron temperature histories. At equal temperatures, `Npshock` reduces
to `Pshock` with the same age bounds.

`Sedov` integrates over the remnant's emission measure. Its `tau` is the
current postshock electron density times the remnant age. It requires
XSPEC's `sedov.fits`, supplied to `load` through `sedovfile`.
[Where to get the profile](../loading.md#data-files)

```julia
plane = pl.Npshock(db; kT=1.0, kT_e=0.5, tau_high=3e11, K=1e-3)

sedov_db = pl.load(; nei=prefix, eigenfile, sedovfile="/path/to/sedov.fits")
remnant = pl.Bvsedov(sedov_db; kT=1.0, kT_e=0.5, tau=3e11,
                     Fe=FitParam(0.4), velocity=200.0, K=1e-3)
```

## Experimental custom NEI

Use `custom_nei` or `CustomNEI` when you have charge-state fractions or
electron temperature histories from your own calculation. These models can
also use a custom intrinsic line shape. The API and history solver are
experimental. [Custom NEI models](custom-nei.md) · [Custom line profiles](line-profiles.md)
