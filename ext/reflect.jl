import XRayPlasmaModels: Reflect
using XRayPlasmaModels: ReflectOptions, reflect_options, evaluate_reflect!
using SpectralFitting: Convolutional

struct ReflectModel{T} <: AbstractSpectralModel{T,Convolutional}
    options::ReflectOptions
    rel_refl::T
    redshift::T
    abundance::T
    iron_abundance::T
    cos_incl::T
end

function Reflect(; rel_refl = 0.0, redshift = 0.0, abundance = 1.0, iron_abundance = 1.0,
        cos_incl = 0.45, abundance_table = :angr, precision = 0.01, max_energy = Inf)
    options = reflect_options(abundance_table, precision, max_energy)
    return ReflectModel(options, fit_parameter(rel_refl, -1.0, 1e6, false),
        fit_parameter(redshift, -0.999, 10.0, true), fit_parameter(abundance, 0.0, 1e6, true),
        fit_parameter(iron_abundance, 0.0, 1e6, true), fit_parameter(cos_incl, 0.05, 0.95, true))
end

function SpectralFitting.invoke!(flux, edges, model::ReflectModel)
    return evaluate_reflect!(flux, edges, model.options, model.rel_refl, model.redshift,
        model.abundance, model.iron_abundance, model.cos_incl)
end

function Base.copy(model::ReflectModel{<:FitParam})
    parameters = copy.(SpectralFitting.parameter_vector(model))
    return SpectralFitting.remake_with_parameters(model, parameters)
end

Base.copy(model::ReflectModel{<:Number}) = model
