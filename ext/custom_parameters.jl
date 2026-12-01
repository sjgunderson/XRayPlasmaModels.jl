# Callback models carry user-named parameters in a tuple. Override the
# SpectralFitting reflection that normally discovers parameters as fields.
const CustomPlasmaModel = Union{CustomDEMModel,CustomNEIModel}
const CustomPlasmaFitModel = Union{CustomDEMModel{<:FitParam},CustomNEIModel{<:FitParam}}
const CustomPlasmaNumericModel = Union{CustomDEMModel{<:Number},CustomNEIModel{<:Number}}

function Base.getproperty(model::CustomPlasmaModel, name::Symbol)
    parameters = getfield(model, :parameters)
    return haskey(parameters, name) ? getproperty(parameters, name) : getfield(model, name)
end

function Base.propertynames(model::CustomPlasmaModel, private::Bool = false)
    names = keys(model.parameters)
    return private ? (fieldnames(typeof(model))..., names...) : (:K, names...)
end

Base.setproperty!(model::CustomPlasmaFitModel, name::Symbol, value::Number) =
    (getproperty(model, name).value = value)

custom_fit_values(model::CustomPlasmaModel) = (model.K, values(model.parameters)...)
SpectralFitting.parameter_names(M::Type{<:CustomPlasmaFitModel}) = custom_fit_names(M)
SpectralFitting.parameter_names(M::Type{<:CustomPlasmaNumericModel}) = custom_fit_names(M)
SpectralFitting.parameter_count(model::CustomPlasmaFitModel) = length(custom_fit_names(typeof(model)))
SpectralFitting.parameter_count(model::CustomPlasmaNumericModel) = length(custom_fit_names(typeof(model)))
SpectralFitting.parameter_vector(model::CustomPlasmaFitModel) = collect(custom_fit_values(model))
SpectralFitting.parameter_vector(model::CustomPlasmaNumericModel) = collect(custom_fit_values(model))

select_custom_parameters(parameters, ::Val{Names}) where {Names} =
    NamedTuple{Names}(map(name -> getproperty(parameters, name), Names))
