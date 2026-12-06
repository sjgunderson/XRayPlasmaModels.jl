# Experimental resonance scattering

These models account for resonance-line photons scattered out of the beam.
The attenuation and its temperature dependence are provisional pending
further XSPEC comparisons.

| Plasma | Standalone evaluators | SpectralFitting constructors |
| --- | --- | --- |
| Equilibrium | `rsapec`, `rsvapec`, `rsvvapec` | `Rsapec`, `Rsvapec`, `Rsvvapec` |
| Recombining NEI | `rsrnei`, `rsvrnei`, `rsvvrnei` | `Rsrnei`, `Rsvrnei`, `Rsvvrnei` |

Each family has tied, selected-element, and full elemental abundance variants.
All include thermal broadening. Set `velocity` for additional Gaussian
broadening, as a standard deviation in km/s, and `rs_column` for the hydrogen
column of the scattering plasma, in units of 10²² cm⁻². A column of zero
turns off scattering. For a positive column, use reprocessed AtomDB line
tables that include oscillator strengths and supply the eigenvectors for the
ion fractions. [Required files](../loading.md#data-files)

## Equilibrium and recombining examples

For CIE-only data, supply the eigenvector file as `cie_eigenfile`. For NEI,
use `eigenfile` with the ion-resolved emissivity files. A combined database can
use the same eigenvector file for both.

```julia
import XRayPlasmaModels as pl

prefix = "/path/to/apec_v3.1.3"
eigenfile = "/path/to/eigen_v3.1.0.fits"
edges = range(0.3, 8.0; length=2001)

cie_db = pl.load(prefix; cie_eigenfile=eigenfile)
cie_flux = pl.rsapec(edges, cie_db; kT=0.65, velocity=120.0,
                     rs_column=0.01, norm=1e-3)

nei_db = pl.load(; nei=prefix, eigenfile)
nei_flux = pl.rsrnei(edges, nei_db; kT=0.65, kT_init=2.5, tau=1e11,
                     velocity=120.0, rs_column=0.01, norm=1e-3)
```

Use `Rsapec` or `Rsrnei` with `K` in a SpectralFitting fit. In fully variable
fit models, `K_abundance` sets the potassium abundance. To evaluate into a
preallocated vector, use the standalone in-place forms such as `rsapec!`
or `rsrnei!`.

## Validation notebooks

- [Model families](../../benchmarks/resonance_scattering_validation.ipynb) covers the six variants, NEI ion indexing, and fitting.
- [Single-line scattering](../../benchmarks/rsapec_validation.ipynb) covers line attenuation, with an optional comparison to XSPEC `rsgauss`.
