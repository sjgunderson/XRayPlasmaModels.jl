# Custom NEI models

> **Experimental.** The custom NEI API and temperature-history solver may
> change as they are validated on AtomDB datasets and fitting problems.

Use `custom_nei` for standalone evaluation or `CustomNEI` for a
SpectralFitting model. Give either a fixed `NEIZone` or a tuple or vector of
zones from a simulation, or a callback `model(p)` that returns zones for
the current parameters.

| What you know about the plasma | How to specify a zone |
| --- | --- |
| The emitting electron temperature and the ion fractions | `NEIZone(kT; ions, weight)` |
| The electron temperature as a function of ionization age and the initial charge states | `NEIZone(history; at_tau, weight)` with an `NEIHistory` |

Zone weights are relative emission measures. Provide a positive total
weight. The model normalizes the weights to one and scales the total spectrum
by `norm` for direct evaluation or `K` for fitting. Temperatures are in keV
and ionization ages are in s cm⁻³.

The examples use the NEI line and continuum tables and an eigenvector file.
[NEI data and loading](../loading.md#nei-and-combined-tables)

```julia
import XRayPlasmaModels as pl
using SpectralFitting: FitParam, invokemodel

db = pl.load(; nei="/path/to/apec_v3.1.3",
              eigenfile="/path/to/eigen_v3.1.0.fits")
edges = range(0.3, 8.0; length=2001)
```

## Supply ion fractions

Supply a named tuple keyed by element symbol. For an element of atomic
number `Z`, pass `Z + 1` finite, nonnegative fractions in order from neutral
to fully stripped. They must sum to one. The default `other_ions=:error`
requires fractions for every element contributing to the spectrum.
`other_ions=:cie` fills in the unspecified elements using equilibrium
fractions at the zone temperature.

In this example, oxygen is split between O VIII (one bound electron) and
O IX (fully stripped). The fitted parameter sets the O IX fraction. The
other elements are in equilibrium at 0.8 keV.

```julia
function custom_oxygen(p)
    oxygen = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1 - p.bare_O, p.bare_O)
    return pl.NEIZone(p.kT; ions=(O=oxygen,), other_ions=:cie)
end

flux = pl.custom_nei(edges, db, custom_oxygen;
    parameters=(kT=0.8, bare_O=0.3), norm=1e-3)

model = pl.CustomNEI(db, custom_oxygen;
    parameters=(kT=0.8,
                bare_O=FitParam(0.3; lower_limit=0.0, upper_limit=1.0)),
    K=1e-3)
fit_flux = invokemodel(edges, model)
```

Numeric callback parameters are fixed in a fit. Use `FitParam` to vary them.
With fixed zones, pass the zones directly in place of `custom_oxygen` and
omit `parameters`. Use `custom_nei!(output, edges, db, source; ...)` to reuse a
flux vector with one entry per energy bin.

## Evolve a temperature history

A history's temperature function takes the ionization age `tau`.
Use `initial=:neutral` for neutral metals, `CIEInitial(kT)` for equilibrium
at a specified temperature, or a named tuple of starting ion fractions.
Hydrogen and helium remain fully ionized unless their initial fractions
are supplied explicitly.

This parcel starts in equilibrium at 3 keV and cools to 0.8 keV. It emits
at the endpoint of the history. The fit varies the total ionization age.

```julia
function cooled_parcel(p)
    kT(tau) = p.kT_hot + (p.kT_cool - p.kT_hot) * tau / p.tau_end
    history = pl.NEIHistory(kT, p.tau_end; initial=pl.CIEInitial(p.kT_hot))
    return pl.NEIZone(history; at_tau=p.tau_end)
end

model = pl.CustomNEI(db, cooled_parcel;
    parameters=(kT_hot=3.0, kT_cool=0.8,
                tau_end=FitParam(3e11; lower_limit=1e8, upper_limit=1e13)),
    K=1e-3)
flux = invokemodel(edges, model)
```

For emission along a trajectory, return several zones from the same
`history`, each with its own `at_tau` and `weight`. The solver reuses the
evolution for these zones. Set `at_tau` between zero and `tau_end`. The
emitting temperatures and the rate evaluations must lie within their
respective AtomDB tables.

The solver uses 128 equal age intervals by default and evaluates the
electron temperature at each midpoint. It takes the rate coefficients
from the nearest AtomDB eigenvector temperature. For rapidly changing
histories, increase `steps` in `NEIHistory` and compare the spectra.
The rates change in steps at the table boundaries, so a local gradient
with respect to a fitted history temperature may miss those changes.

## Set an intrinsic line shape

`CustomNEI` supports the same `line_profile` and `profile_parameters`
keywords as the custom CIE models. In an NEI profile callback, `line.kT`
is the AtomDB emissivity-node temperature. Contributions from multiple
zones can share that temperature. [Custom line profiles](line-profiles.md)
