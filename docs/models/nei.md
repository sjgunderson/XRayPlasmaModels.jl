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

## Experimental custom NEI

> **Experimental.** The custom NEI interface and the temperature-history
> solver will be further updated as they are validated on real AtomDB datasets
> and fitting problems. The API and numerical defaults may change.

`CustomNEI` accepts a Julia callback `model(p)` that returns a `NEIZone` or
a tuple or vector of zones. It also accepts fixed zones from a simulation.
Use the same NEI emissivity and eigenvector files described above. Each zone
specifies an electron temperature and ion fractions, either directly or
through a temperature history. The package weights the emissivities by the
driving ion populations and combines zone spectra by emission measure.

```julia
import XRayPlasmaModels as pl
using SpectralFitting: FitParam, invokemodel

db = pl.load(; nei="/path/to/apec_v3.1.3",
              eigenfile="/path/to/eigen_v3.1.0.fits")
edges = range(0.3, 8.0; length=2001)
```

### Supply ion fractions

This example fits the fully stripped oxygen fraction in a zone at 0.8 keV.
Supply `Z + 1` fractions per element, ordered from neutral to fully stripped
and summing to one. `other_ions=:cie` fills unspecified elements from
equilibrium at the zone temperature. The default `other_ions=:error`
requires fractions for every element contributing to the spectrum.

```julia
function custom_oxygen(p)
    oxygen = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
              1 - p.bare_O, p.bare_O)  # O VIII and O IX
    return pl.NEIZone(p.kT; ions=(O=oxygen,), other_ions=:cie)
end

model = pl.CustomNEI(db, custom_oxygen;
    parameters=(kT=0.8,
                bare_O=FitParam(0.3; lower_limit=0.0, upper_limit=1.0)),
    K=1e-3)
flux = invokemodel(edges, model)

direct_flux = pl.custom_nei(edges, db, custom_oxygen;
    parameters=(kT=0.8, bare_O=0.3), norm=1e-3)
```

Use `custom_nei!` to write into preallocated output. Zone `weight` values
give relative emission measures and are normalized to sum to one. Set the
overall normalization with `K` for fitting or `norm` for direct evaluation.
Numeric callback parameters are fixed in `CustomNEI`. Pass `FitParam` to
fit them. As with built-in NEI models, the emitting temperature is in keV.
The [custom line profile guide](line-profiles.md) shows how to add a fitted
intrinsic line shape using the same model interface.

### Evolve a temperature history

Here a parcel starts in equilibrium at 3 keV, cools to 0.8 keV, and emits
at the endpoint. The fit varies the total ionization age `tau_end`
in s cm⁻³.

```julia
function cooled_parcel(p)
    kT(tau) = p.kT_hot + (p.kT_cool - p.kT_hot) * (tau / p.tau_end)
    history = pl.NEIHistory(kT, p.tau_end; initial=pl.CIEInitial(p.kT_hot))
    return pl.NEIZone(history; at_tau=p.tau_end, weight=1.0)
end

model = pl.CustomNEI(db, cooled_parcel;
    parameters=(kT_hot=3.0, kT_cool=0.8,
                tau_end=FitParam(3e11; lower_limit=1e8, upper_limit=1e13)),
    K=1e-3)
flux = invokemodel(edges, model)
```

For emission along the trajectory, return several zones from the same
`history`. Set each zone's age with `at_tau` and specify its emission
measure through `weight`. The solver shares the evolution across samples
of the same history. Use `initial=:neutral` for neutral metals, or pass a
named tuple of initial charge-state fractions. By convention, hydrogen and
helium remain fully ionized in the built-in initial states. Explicitly
supplying H or He in the initial tuple evolves those elements as well.

The experimental solver uses 128 equal intervals in ionization age by
default. It evaluates the electron temperature at each interval midpoint
and selects the nearest AtomDB eigenvector temperature. Increase `steps`
and compare the spectra for histories with rapid temperature changes.
The ion populations can change in steps as a fitted temperature crosses a
rate-table boundary, so gradients through the history temperatures require
care. The emitting temperatures and rate evaluations must fall within
their respective AtomDB tables.
