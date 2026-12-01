using XRayPlasmaModels: DEMBins, DEMLaw, custom_dem_weights, custom_dem_abundance_parameters,
    custom_dem_abundances, dem_temperature_limits
import XRayPlasmaModels: CIEDEM

struct CustomDEMModel{T,D<:AtomDB,S,A,Shape,Abundance,N,P<:Tuple} <: AbstractCIEModel{T}
    db::D
    options::ApecOptions
    cache::Union{Nothing,SpectrumCache}
    distribution::S
    abundance_kind::A
    shape_names::Val{Shape}
    abundance_names::Val{Abundance}
    K::T
    parameters::NamedTuple{N,P}
end

function CIEDEM(db::AtomDB, dem; Tmin = nothing, Tmax = nothing, parameters::NamedTuple = (;),
        breakpoints = (), prepare = identity, kwargs...)
    lo, hi = dem_temperature_limits(db, dem_parameter_value(Tmin), dem_parameter_value(Tmax))
    limits = (first(db.temperatures), last(db.temperatures))
    temperatures = (Tmin = fit_parameter(something(Tmin, lo), limits..., true),
        Tmax = fit_parameter(something(Tmax, hi), limits..., true))
    distribution = DEMLaw(dem, breakpoints, prepare)
    return construct_custom_dem(db, distribution, temperatures, parameters; kwargs...)
end

function CIEDEM(db::AtomDB, bins::DEMBins; kwargs...)
    weights = custom_dem_weights(db, bins)
    return construct_custom_dem(db, weights, (;), (;); kwargs...)
end

dem_parameter_value(x) = x
dem_parameter_value(x::FitParam) = x.value

function construct_custom_dem(db, distribution, temperatures, shape; K = 1.0,
        abundance = nothing, abundances = nothing, abundance_table = :angr, trace_abundance = 1.0,
        redshift = 0.0, thermal_broadening::Bool = false, velocity = nothing, cache_spectra::Bool = true)
    options = apec_options(abundance_table, trace_abundance, thermal_broadening)
    kind, metals = custom_dem_abundance_parameters(abundance, abundances)
    reserved = (:db, :options, :cache, :distribution, :abundance_kind, :shape_names, :abundance_names,
        :parameters, :K, :Tmin, :Tmax, :abundance, :redshift, :velocity, keys(metals)...)
    for name in keys(shape)
        name in reserved && throw(ArgumentError("DEM parameter name $name is reserved by CIEDEM"))
    end
    cache = spectrum_cache(cache_spectra, kind, options, VAPEC_INDEX)
    shape_parameters = map(p -> fit_parameter(p, -Inf, Inf, true), shape)
    metal_parameters = map(p -> fit_parameter(p, 0.0, 1000.0, true), metals)
    geometry = (redshift = fit_parameter(redshift, -0.999, 10.0, true),)
    if !isnothing(velocity)
        geometry = merge(geometry, (velocity = fit_parameter(velocity, 0.0, 1e6, true),))
    end
    parameters = merge(temperatures, shape_parameters, metal_parameters, geometry)
    normalization = fit_parameter(K, 0.0, 1e24, false)
    return CustomDEMModel(db, options, cache, distribution, kind, Val(keys(shape)),
        Val(keys(metals)), normalization, parameters)
end

function Base.getproperty(model::CustomDEMModel, name::Symbol)
    parameters = getfield(model, :parameters)
    return haskey(parameters, name) ? getproperty(parameters, name) : getfield(model, name)
end

function Base.propertynames(model::CustomDEMModel, private::Bool = false)
    names = keys(model.parameters)
    return private ? (fieldnames(typeof(model))..., names...) : (:K, names...)
end

Base.setproperty!(model::CustomDEMModel{<:FitParam}, name::Symbol, value::Number) =
    (getproperty(model, name).value = value)

dem_fit_names(::Type{<:CustomDEMModel{T,D,S,A,Shape,Abundance,N}}) where {T,D,S,A,Shape,Abundance,N} =
    (:K, N...)
dem_fit_values(model::CustomDEMModel) = (model.K, values(model.parameters)...)

SpectralFitting.parameter_names(M::Type{<:CustomDEMModel{<:FitParam}}) = dem_fit_names(M)
SpectralFitting.parameter_names(M::Type{<:CustomDEMModel{<:Number}}) = dem_fit_names(M)
SpectralFitting.parameter_count(model::CustomDEMModel{<:FitParam}) = length(dem_fit_names(typeof(model)))
SpectralFitting.parameter_count(model::CustomDEMModel{<:Number}) = length(dem_fit_names(typeof(model)))
SpectralFitting.parameter_vector(model::CustomDEMModel{<:FitParam}) = collect(dem_fit_values(model))
SpectralFitting.parameter_vector(model::CustomDEMModel{<:Number}) = collect(dem_fit_values(model))

function SpectralFitting.remake_with_parameters(model::CustomDEMModel, values::Tuple)
    parameters = NamedTuple{keys(model.parameters)}(Base.tail(values))
    return CustomDEMModel(model.db, model.options, model.cache, model.distribution,
        model.abundance_kind, model.shape_names, model.abundance_names, first(values), parameters)
end

dem_select(parameters, ::Val{Names}) where {Names} =
    NamedTuple{Names}(map(name -> getproperty(parameters, name), Names))

model_abundances(model::CustomDEMModel) = custom_dem_abundances(model.abundance_kind,
    dem_select(model.parameters, model.abundance_names), model.options)
model_velocity(model::CustomDEMModel) = get(model.parameters, :velocity, 0.0)

fit_custom_dem_weights(_model, weights::AbstractVector) = weights
function fit_custom_dem_weights(model, law::DEMLaw)
    parameters = dem_select(model.parameters, model.shape_names)
    return custom_dem_weights(model.db, law, model.Tmin, model.Tmax, parameters)
end

line_model_weights(model::CustomDEMModel, _abundances) = fit_custom_dem_weights(model, model.distribution)

function SpectralFitting.invoke!(output, edges, model::CustomDEMModel{<:Number})
    abundances = model_abundances(model)
    weights = fit_custom_dem_weights(model, model.distribution)
    return evaluate_cie!(output, edges, model.db, abundances, model.options, weights;
        redshift = model.redshift, velocity = model_velocity(model), cache = model.cache)
end
