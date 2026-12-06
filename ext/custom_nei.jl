using XRayPlasmaModels: FixedNEIZones, custom_nei_abundances, evaluate_custom_nei!
import XRayPlasmaModels: CustomNEI

struct CustomNEIModel{T,D<:AtomDB,F,A,L,Shape,Abundance,Profile,N,P<:Tuple} <: AbstractNEIModel{T}
    db::D
    options::ApecOptions
    source::F
    abundance_kind::A
    line_profile::L
    shape_names::Val{Shape}
    abundance_names::Val{Abundance}
    profile_names::Val{Profile}
    K::T
    parameters::NamedTuple{N,P}
end

function CustomNEI(db::AtomDB, source; parameters::NamedTuple = (;), K = 1.0,
        abundance = nothing, abundances = nothing, abundance_table = :angr, trace_abundance = nothing,
        thermal_broadening::Bool = false, velocity = nothing, redshift = 0.0,
        line_profile = nothing, profile_parameters::NamedTuple = (;))
    require_nei(db)
    if source isa FixedNEIZones && !isempty(parameters)
        throw(ArgumentError("Supply a callback to use custom NEI parameters"))
    end
    kind, metals = custom_dem_abundance_parameters(abundance, abundances)
    options = nei_options(kind, abundance_table, trace_abundance, thermal_broadening)
    reserved = (:db, :options, :source, :abundance_kind, :shape_names, :abundance_names,
        :parameters, :K, :abundance, :redshift, :velocity, keys(metals)...)
    for name in keys(parameters)
        name in reserved && throw(ArgumentError("NEI parameter name $name is reserved by CustomNEI"))
    end
    profile, profile_values = fit_line_profile(line_profile, profile_parameters, thermal_broadening,
        velocity, (reserved..., keys(parameters)...))
    shape = map(p -> fit_parameter(p, -Inf, Inf, true), parameters)
    named_abundances = map(p -> fit_parameter(p, 0.0, 1000.0, true), metals)
    geometry = (redshift = fit_parameter(redshift, -0.999, 10.0, true),)
    if !isnothing(velocity)
        geometry = merge(geometry, (velocity = fit_parameter(velocity, 0.0, 1e6, true),))
    end
    return CustomNEIModel(db, options, source, kind, profile, Val(keys(shape)), Val(keys(named_abundances)),
        Val(keys(profile_values)), fit_parameter(K, 0.0, 1e24, false),
        merge(shape, named_abundances, geometry, profile_values))
end

custom_fit_names(::Type{<:CustomNEIModel{T,D,F,A,L,Shape,Abundance,Profile,N}}) where
        {T,D,F,A,L,Shape,Abundance,Profile,N} =
    (:K, N...)

function SpectralFitting.remake_with_parameters(model::CustomNEIModel, values::Tuple)
    parameters = NamedTuple{keys(model.parameters)}(Base.tail(values))
    return CustomNEIModel(model.db, model.options, model.source, model.abundance_kind,
        getfield(model, :line_profile), model.shape_names, model.abundance_names, getfield(model, :profile_names),
        first(values), parameters)
end

model_abundances(model::CustomNEIModel) = custom_nei_abundances(model.abundance_kind,
    select_custom_parameters(model.parameters, model.abundance_names), model.options)
model_velocity(model::CustomNEIModel) = get(model.parameters, :velocity, 0.0)

function SpectralFitting.invoke!(output, edges, model::CustomNEIModel{<:Number})
    parameters = select_custom_parameters(model.parameters, model.shape_names)
    return evaluate_custom_nei!(output, edges, model.db, model.options, model_abundances(model),
        model.source, parameters; redshift = model.redshift, velocity = model_velocity(model),
        profile = fit_prepared_line_profile(model))
end
