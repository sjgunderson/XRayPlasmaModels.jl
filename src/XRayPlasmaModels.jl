module XRayPlasmaModels

import FITSFiles
using FITSFiles: Bintable, HDU, fits
using PhysicalConstants: CODATA2022
using QuadGK: quadgk
using SpecialFunctions: erf
using Unitful: @u_str, ustrip

export AtomDB, solar_abundances
export LineID, LineMatch, find_lines, line_emissivity, ratio_emissivity
export LineProfile, LineProfileDensity
export Feklor, Zfeklor, Bfeklor, Zbfeklor
export feklor, zfeklor, bfeklor, zbfeklor, feklor!, zfeklor!, bfeklor!, zbfeklor!
export Reflect, reflect, reflect!
export Apec, Bapec, Vapec, Vvapec, Bvapec, Bvvapec
export apec, apec!, bapec, vapec, vvapec, bvapec, bvvapec
export Rsapec, Rsvapec, Rsvvapec, rsapec, rsvapec, rsvvapec, rsapec!, rsvapec!, rsvvapec!
export Rsrnei, Rsvrnei, Rsvvrnei, rsrnei, rsvrnei, rsvvrnei, rsrnei!, rsvrnei!, rsvvrnei!
export Nei, Vnei, Vvnei, Bnei, Bvnei, Bvvnei
export Rnei, Vrnei, Vvrnei, Brnei, Bvrnei, Bvvrnei
export Gnei, Vgnei, Vvgnei, Bgnei, Bvgnei, Bvvgnei
export Pshock, Vpshock, Vvpshock, Bpshock, Bvpshock, Bvvpshock
export Npshock, Vnpshock, Vvnpshock, Bnpshock, Bvnpshock, Bvvnpshock
export Sedov, Vsedov, Vvsedov, Bsedov, Bvsedov, Bvvsedov
export Equil, Vequil, Bequil, Bvequil
export nei, nei!, vnei, vvnei, bnei, bvnei, bvvnei
export rnei, rnei!, vrnei, vvrnei, brnei, bvrnei, bvvrnei
export gnei, gnei!, vgnei, vvgnei, bgnei, bvgnei, bvvgnei
export pshock, pshock!, vpshock, vvpshock, bpshock, bvpshock, bvvpshock
export npshock, npshock!, vnpshock, vvnpshock, bnpshock, bvnpshock, bvvnpshock
export sedov, sedov!, vsedov, vvsedov, bsedov, bvsedov, bvvsedov
export equil, equil!, vequil, bequil, bvequil
export CustomNEI, NEIZone, NEIHistory, CIEInitial, custom_nei, custom_nei!
export Wdem, Vwdem, Vvwdem, Bwdem, Bvwdem, Bvvwdem
export Cempow, Vcempow, Bcempow, Bvcempow
export wdem, vwdem, vvwdem, bwdem, bvwdem, bvvwdem
export cempow, vcempow, bcempow, bvcempow
export CIEDEM, DEMBins, DEMComponents, cie_dem, cie_dem!
export Coolflow, Vcoolflow, Bcoolflow, Bvcoolflow, Mkcflow, Vmcflow
export Cph, Vcph, Bcph, Bvcph, CoolingCosmology
export coolflow, vcoolflow, bcoolflow, bvcoolflow, mkcflow, vmcflow
export cph, vcph, bcph, bvcph
export LocalCoolflow, LocalVcoolflow, LocalBcoolflow, LocalBvcoolflow
export LocalCph, LocalVcph, LocalBcph, LocalBvcph
export localcoolflow, localvcoolflow, localbcoolflow, localbvcoolflow
export localcph, localvcph, localbcph, localbvcph

include("constants.jl")
include("abundances.jl")
include("atomdb.jl")
include("broadening.jl")
include("line_profiles.jl")
include("apec.jl")
include("feklor.jl")
include("reflect_verner_data.jl")
include("reflect_green.jl")
include("reflect.jl")
include("continuum_binning.jl")
include("nei.jl")
include("resonance.jl")
include("nei_shocks.jl")
include("spectrum_cache.jl")
include("dem.jl")
include("custom_dem.jl")
include("cooling.jl")
include("line_search.jl")
include("component_dem.jl")
include("custom_nei.jl")

"""
    Apec(db::AtomDB; K, kT, abundance, redshift)

Construct a fit-ready additive APEC model after loading SpectralFitting.jl.
`K` is the XSPEC normalization, `kT` is in keV, and `abundance` is the
common abundance of the 12 metals fitted by plain APEC. The initial values
are `1.0`, `1.0`, `1.0`, and `0.0`, respectively. Pass a number to set a
starting value or a `SpectralFitting.FitParam` to customize the fit bounds.
"""
function Apec end

"""Fit-ready APEC model with thermal and velocity broadening. `velocity` is in km/s."""
function Bapec end

"""Fit-ready APEC model with independent He and 12 metal abundances, e.g. `Vapec(db; Fe=0.4)`."""
function Vapec end

"""Fit-ready APEC model with independent abundances for H through Zn."""
function Vvapec end

"""Fit-ready Vapec model with thermal and velocity broadening. `velocity` is in km/s."""
function Bvapec end

"""Fit-ready Vvapec model with thermal and velocity broadening. `velocity` is in km/s."""
function Bvvapec end

"""Fit-ready ionizing AtomDB plasma with an ionization age `tau` in s cm⁻³."""
function Nei end

"""Fit-ready NEI plasma with an initial equilibrium temperature `kT_init` in keV."""
function Rnei end

"""Fit-ready equilibrium plasma synthesized from the ion-resolved NEI tables."""
function Equil end

for (_, constructor, _, _, _, _) in NEI_VARIANTS
    constructor in (:Nei, :Rnei, :Equil) && continue
    @eval function $constructor end
end

# The SpectralFitting extension provides the constructors for these model types.
for variants in (WDEM_VARIANTS, CEMPOW_VARIANTS, COOLFLOW_VARIANTS, CPH_VARIANTS,
        LOCAL_COOLFLOW_VARIANTS, LOCAL_CPH_VARIANTS)
    for (_, constructor, _, _, _) in variants
        @eval function $constructor end
    end
end

@doc """
    Coolflow(db::AtomDB; lowT=0.1, highT=4.0, slope=0.0, ...)

Fit-ready AtomDB cooling flow. The dimensionless `slope` multiplies the
emission measure at each temperature by `(T / highT)^slope`.
Pass a `FitParam` to fit the slope.
""" Coolflow

@doc """
    LocalCoolflow(db::AtomDB; slope=0.0, redshift=0.0, K=1.0, ...)

Fit-ready cooling flow with `K` equal to the mass accretion rate divided by
the squared source distance, in units of 10⁻¹⁴ solar masses per year per
square parsec.
The signed spectral `redshift` can be fitted independently.
""" LocalCoolflow

const Mkcflow = Coolflow
const Vmcflow = Vcoolflow

"""
    CIEDEM(db, dem; Tmin, Tmax, parameters = (;), K = 1.0, ...)
    CIEDEM(db, dem::Union{DEMBins,DEMComponents}; K = 1.0, ...)

Construct a fit-ready additive CIE model after loading SpectralFitting.jl.
Pass a Julia function `dem(kT, p)`, integrated temperature-bin weights, or
discrete components. `K` is the total plasma normalization. See
[`cie_dem`](@ref) for the temperature and synthesis conventions.
"""
function CIEDEM end

"""
    CustomNEI(db, model; parameters = (;), K = 1.0, ...)

Construct an experimental additive SpectralFitting model from a Julia callback
`model(p)` or fixed [`NEIZone`](@ref) values. See [`custom_nei`](@ref).
The interface and history solver will be further updated as they are validated.
"""
function CustomNEI end

end
