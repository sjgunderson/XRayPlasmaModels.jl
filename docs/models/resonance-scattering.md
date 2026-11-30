# Experimental resonance scattering

| Plasma | Standalone evaluators | SpectralFitting constructors |
| --- | --- | --- |
| APEC | `rsapec`, `rsvapec`, `rsvvapec` | `Rsapec`, `Rsvapec`, `Rsvvapec` |
| Recombining NEI | `rsrnei`, `rsvrnei`, `rsvvrnei` | `Rsrnei`, `Rsvrnei`, `Rsvvrnei` |

The three variants in each family use tied, selected-element, or full
elemental abundances, respectively. All include thermal broadening and
scattering out of the beam. Set the hydrogen column of the scattering plasma with `rs_column` in units of
10²² cm⁻². Set `velocity` to the additional Gaussian sigma in km/s. Standalone evaluators
take `norm` and have in-place forms such as `rsapec!` and `rsrnei!`. Fit
constructors use `K` for normalization and `K_abundance` for potassium.

A positive column requires oscillator strengths in the reprocessed AtomDB
line tables. [AtomDB downloads](https://www.atomdb.org/download.php)

For a CIE-only load, use `cie_eigenfile` for equilibrium fractions. For NEI,
use the ion-resolved emissivity tables and their matching `eigenfile`. A
combined load can use that eigenvector file for both families. See
[Loading AtomDB](../loading.md) for the file layouts.

```julia
db = XRayPlasmaModels.load("/path/to/apec_v3.1.3";
    cie_eigenfile = "/path/to/eigen_v3.1.0.fits")
flux = rsapec(edges, db; kT = 0.65, velocity = 120.0, rs_column = 0.01, norm = 1e-3)

nei_db = XRayPlasmaModels.load(; nei = "/path/to/apec_v3.1.3",
    eigenfile = "/path/to/eigen_v3.1.0.fits")
flux = rsrnei(edges, nei_db; kT = 0.65, kT_init = 2.5, tau = 1e11,
    velocity = 120.0, rs_column = 0.01, norm = 1e-3)
```

The attenuation curve and temperature treatment are provisional pending XSPEC
comparisons. The [family validation notebook](../../benchmarks/resonance_scattering_validation.ipynb)
checks the six variants, NEI ion indexing, and the fitting interface. The
[single-line notebook](../../benchmarks/rsapec_validation.ipynb) includes an optional
comparison of the profile with XSPEC `rsgauss`.
