import XRayPlasmaModels: Nei, Rnei, Equil
using XRayPlasmaModels: NEI_INDEX, evaluate_nei!, require_nei

abstract type AbstractNEIModel{T} <: AbstractSpectralModel{T,Additive} end

for (name, history_fields) in (
        (:NeiModel, (:tau,)), (:RneiModel, (:kT_init, :tau)), (:EquilModel, ()))
    fields = [:($parameter::T) for parameter in
        (:K, :kT, history_fields..., :abundance, :redshift, :velocity)]
    @eval struct $name{T,D<:AtomDB} <: AbstractNEIModel{T}
        db::D
        options::ApecOptions
        $(fields...)
    end
end

function Nei(db::AtomDB; K = 1.0, kT = 1.0, tau = 1e11, options...)
    return nei_model(NeiModel, db, K, kT, (fit_parameter(tau, 0.0, 5e13, false),); options...)
end

function Rnei(db::AtomDB; K = 1.0, kT = 1.0, kT_init = 2.0, tau = 1e11, options...)
    history = (fit_parameter(kT_init, 0.0808, 79.9, false), fit_parameter(tau, 0.0, 5e13, false))
    return nei_model(RneiModel, db, K, kT, history; options...)
end

function Equil(db::AtomDB; K = 1.0, kT = 1.0, options...)
    return nei_model(EquilModel, db, K, kT, (); options...)
end

function nei_model(model, db, K, kT, history; abundance = 1.0, redshift = 0.0, velocity = 0.0,
        abundance_table = :angr, trace_abundance = 1.0, thermal_broadening::Bool = false)
    require_nei(db)
    options = apec_options(abundance_table, trace_abundance, thermal_broadening, NEI_INDEX)
    return model(db, options, common_parameters(K, kT, (0.0808, 79.9))..., history...,
        fit_parameter(abundance, 0.0, 5.0, true), fit_parameter(redshift, -0.999, 10.0, true),
        fit_parameter(velocity, 0.0, 1e6, true))
end

nei_history(model::NeiModel) = (model.tau, nothing)
nei_history(model::RneiModel) = (model.tau, model.kT_init)
nei_history(::EquilModel) = (nothing, nothing)

function SpectralFitting.invoke!(output, edges, model::AbstractNEIModel)
    tau, kT_init = nei_history(model)
    # The additive model interface applies K to the result of invoke!.
    return evaluate_nei!(output, edges, model.db, model.options, model.kT, tau, kT_init,
        model.abundance; redshift = model.redshift, velocity = model.velocity)
end

function Base.copy(model::AbstractNEIModel{<:FitParam})
    parameters = copy.(SpectralFitting.parameter_vector(model))
    return SpectralFitting.remake_with_parameters(model, parameters)
end

Base.copy(model::AbstractNEIModel{<:Number}) = model
