# Search AtomDB emission lines

Use `find_lines` to identify transitions in a rest-frame wavelength or
energy interval. Search at one temperature or rank the lines by a CIE
model's temperature distribution and composition. Both searches use the
CIE line table from the same database as the plasma models.
[Loading AtomDB](loading.md#cie-tables)

## Search at a temperature

This example ranks O VII lines near the helium-like triplet at 0.2 keV.
`ion` is the spectroscopic stage, with 1 for a neutral atom and 7 for O VII.

```julia
import XRayPlasmaModels as pl

db = pl.load("/path/to/apec_v3.1.3")
lines = pl.find_lines(db, 21.5, 22.2; element=:O, ion=7, kT=0.2, brightest=3)
```

The interval is inclusive and defaults to angstroms. Use `unit=:nm`,
`:keV`, or `:eV` for other coordinates. Temperatures default to keV.
Use `teunit=:K` for kelvin. Give an element symbol or atomic number with
`element`. A tuple or vector can select several elements or ion stages.

Each result has an `id` with the element, ion stage, and upper and lower
level indices. It also reports `wavelength` in Å, `energy` in keV, and
`emissivity` in photons cm³ s⁻¹. Results are ordered by wavelength unless
`brightest` requests the top lines by emissivity. Use `min_emissivity`
to apply an emissivity threshold.

## Track an emissivity or line ratio

Pass a search result or its transition ID to evaluate it at other
temperatures. This example uses the two brightest transitions from the
search above.

```julia
temperatures = range(0.1, 0.5; length=50)
emissivity = pl.line_emissivity(db, lines[1], temperatures)
ratio = pl.ratio_emissivity(db, lines[1], lines[2], temperatures)
```

A transition absent from a temperature table contributes zero there. An
emissivity ratio with a zero denominator returns `NaN`. The calculations
linearly interpolate in temperature and use the nearest endpoint outside
the grid. Use the same `abundance_table` and elemental multipliers, such as
`abundances=(O=0.5, Fe=1.2)`, in searches and subsequent evaluations if you
want both to use the same composition.

Transition IDs refer to the loaded AtomDB version. Detailed level
properties and Einstein A values are available in the separate AtomDB
atomic data files.

## Rank lines for a plasma model

Pass a native APEC, Wdem, Cempow, cooling-flow, or custom CIE component
from a SpectralFitting model. In a composite source, select the individual
plasma component. Ranking uses its intrinsic rest-frame emissivities,
abundances, and relative temperature weights, independent of the
component normalization, profile width, and instrument response.

```julia
using SpectralFitting

model = pl.LocalBvcoolflow(db; lowT=0.1, highT=2.0, Fe=0.5)
strongest = pl.find_lines(model, 0.5, 2.0; unit=:keV, brightest=10)
```
