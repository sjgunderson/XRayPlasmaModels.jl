using XRayPlasmaModels: DEMBins, DEMComponents, DEMLaw, custom_dem_weights, custom_dem_abundance_parameters,
    custom_dem_abundances, dem_temperature_limits, custom_dem_binning, custom_dem_emission, evaluate_custom_dem!
import XRayPlasmaModels: CIEDEM

struct CustomDEMModel{T,D<:AtomDB,S,A,L,Shape,Abundance,Profile,N,P<:Tuple} <: AbstractCIEModel{T}
    db::D
    options::ApecOptions
    cache::Union{Nothing,SpectrumCache}
    distribution::S
    binning::Symbol
    abundance_kind::A
    line_profile::L
    shape_names::Val{Shape}
    abundance_names::Val{Abundance}
    profile_names::Val{Profile}
    K::T
    parameters::NamedTuple{N,P}
end

function CIEDEM(db::AtomDB, dem; Tmin = nothing, Tmax = nothing, parameters::NamedTuple = (;),
        breakpoints = (), prepare = identity, method = :table, continuum = nothing, kwargs...)
    binning = custom_dem_binning(method, continuum)
    lo, hi = dem_temperature_limits(db, dem_parameter_value(Tmin), dem_parameter_value(Tmax))
    limits = (first(db.temperatures), last(db.temperatures))
    temperatures = (Tmin = fit_parameter(something(Tmin, lo), limits..., true),
        Tmax = fit_parameter(something(Tmax, hi), limits..., true))
    distribution = DEMLaw(dem, breakpoints, prepare)
    return construct_custom_dem(db, distribution, temperatures, parameters, binning; kwargs...)
end

function CIEDEM(db::AtomDB, dem::Union{DEMBins,DEMComponents}; method = :table, continuum = nothing, kwargs...)
    binning = custom_dem_binning(method, continuum)
    emission = custom_dem_emission(db, dem, binning)
    return construct_custom_dem(db, emission, (;), (;), binning; kwargs...)
end

dem_parameter_value(x) = x
dem_parameter_value(x::FitParam) = x.value

function construct_custom_dem(db, distribution, temperatures, shape, binning; K = 1.0,
        abundance = nothing, abundances = nothing, abundance_table = :angr, trace_abundance = 1.0,
        redshift = 0.0, thermal_broadening::Bool = false, velocity = nothing, cache_spectra::Bool = true,
        line_profile = nothing, profile_parameters::NamedTuple = (;))
    options = apec_options(abundance_table, trace_abundance, thermal_broadening)
    kind, metals = custom_dem_abundance_parameters(abundance, abundances)
    reserved = (:db, :options, :cache, :distribution, :binning, :abundance_kind, :shape_names, :abundance_names,
        :parameters, :K, :Tmin, :Tmax, :abundance, :redshift, :velocity, keys(metals)...)
    for name in keys(shape)
        name in reserved && throw(ArgumentError("DEM parameter name $name is reserved by CIEDEM"))
    end
    profile, profile_values = fit_line_profile(line_profile, profile_parameters, thermal_broadening,
        velocity, (reserved..., keys(shape)...))
    cache = spectrum_cache(cache_spectra && (isnothing(profile) || binning === :wavelength),
        kind, options, VAPEC_INDEX)
    shape_parameters = map(p -> fit_parameter(p, -Inf, Inf, true), shape)
    metal_parameters = map(p -> fit_parameter(p, 0.0, 1000.0, true), metals)
    geometry = (redshift = fit_parameter(redshift, -0.999, 10.0, true),)
    if !isnothing(velocity)
        geometry = merge(geometry, (velocity = fit_parameter(velocity, 0.0, 1e6, true),))
    end
    parameters = merge(temperatures, shape_parameters, metal_parameters, geometry, profile_values)
    normalization = fit_parameter(K, 0.0, 1e24, false)
    return CustomDEMModel(db, options, cache, distribution, binning, kind, profile, Val(keys(shape)),
        Val(keys(metals)), Val(keys(profile_values)), normalization, parameters)
end

custom_fit_names(::Type{<:CustomDEMModel{T,D,S,A,L,Shape,Abundance,Profile,N}}) where
        {T,D,S,A,L,Shape,Abundance,Profile,N} =
    (:K, N...)

function SpectralFitting.remake_with_parameters(model::CustomDEMModel, values::Tuple)
    parameters = NamedTuple{keys(model.parameters)}(Base.tail(values))
    return CustomDEMModel(model.db, model.options, model.cache, model.distribution,
        model.binning, model.abundance_kind, getfield(model, :line_profile), model.shape_names,
        model.abundance_names, getfield(model, :profile_names), first(values), parameters)
end

model_abundances(model::CustomDEMModel) = custom_dem_abundances(model.abundance_kind,
    select_custom_parameters(model.parameters, model.abundance_names), model.options)
model_velocity(model::CustomDEMModel) = get(model.parameters, :velocity, 0.0)

fit_custom_dem_emission(_model, emission::Union{AbstractVector,DEMComponents}) = emission
function fit_custom_dem_emission(model, law::DEMLaw)
    parameters = select_custom_parameters(model.parameters, model.shape_names)
    return custom_dem_emission(model.db, law, model.binning, model.Tmin, model.Tmax, parameters)
end

function line_model_weights(model::CustomDEMModel, _abundances)
    emission = fit_custom_dem_emission(model, model.distribution)
    return emission isa DEMComponents ? custom_dem_weights(model.db, emission) : emission
end

function SpectralFitting.invoke!(output, edges, model::CustomDEMModel{<:Number})
    abundances = model_abundances(model)
    emission = fit_custom_dem_emission(model, model.distribution)
    return evaluate_custom_dem!(output, edges, model.db, abundances, model.options, emission;
        redshift = model.redshift, velocity = model_velocity(model), cache = model.cache, binning = model.binning,
        profile = fit_prepared_line_profile(model))
end
