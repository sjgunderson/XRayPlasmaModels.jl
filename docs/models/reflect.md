# Neutral Compton reflection

`Reflect` is a convolution model for angle-dependent Compton reflection from
a neutral slab. It combines the low-energy scattering approximation and the
energy-redistributing Green’s functions used by XSPEC `reflect`. Hydrogen and
helium are treated as fully ionized. The photoelectric opacity uses Verner
cross sections. [XSPEC model](https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/XSmodelReflect.html)
· [Magdziarz & Zdziarski (1995)](https://doi.org/10.1093/mnras/273.3.837)
· [Verner cross sections](https://www.pa.uky.edu/~verner/photo.html)

| Keyword | Default | Meaning |
| --- | --- | --- |
| `rel_refl` | `0.0` | Positive adds scaled reflection to the incident spectrum. Negative returns only reflection scaled by the absolute value. Zero returns the incident spectrum. |
| `redshift` | `0.0` | Redshift used to evaluate reflection in the slab rest frame. |
| `abundance` | `1.0` | Abundance multiplier for metals other than iron. |
| `iron_abundance` | `1.0` | Independent multiplier for iron. |
| `cos_incl` | `0.45` | Cosine of the viewing angle from the slab normal. XSPEC evaluates the kernel over `0.05` to `0.95`. |

Select the reference composition with `abundance_table`, which defaults to
`:angr` and accepts the same tables and files as [`solar_abundances`](../loading.md).
`precision` sets the relative quadrature tolerance and defaults to `0.01`.
`max_energy` optionally limits the reflected output in source-frame keV while
keeping the full incident spectrum available to the integral.

Put enough high-energy continuum on the model grid to supply photons that
scatter down into the fitted band. For example, when evaluating through
100 keV with a continuum cutoff near 100 keV, extend the input to several
hundred keV and check that the reflected spectrum in band has converged.

```julia
using SpectralFitting, XRayPlasmaModels

edges = exp.(range(log(0.3), log(600.0); length=1201))  # keV
continuum = PowerLaw()
model = Reflect(rel_refl=0.8, cos_incl=0.6, iron_abundance=1.2)(continuum)
flux = invokemodel(edges, model)
```

`rel_refl` is free as a fit parameter by default. The other four model
parameters are frozen when given as numbers. To fit reflection alone, start
with a negative `rel_refl` and give its `FitParam` bounds wholly below zero.

For a precomputed incident spectrum, pass the bin-integrated photon flux to
`reflect(edges, incident; rel_refl=-1.0)`. Use
`reflect!(incident, edges; rel_refl=-1.0)` to overwrite that vector. Neither
form needs AtomDB files.
