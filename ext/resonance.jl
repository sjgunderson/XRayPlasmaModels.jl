import XRayPlasmaModels: Rsapec, Rsvapec, Rsvvapec, Rsrnei, Rsvrnei, Rsvvrnei
using XRayPlasmaModels: RSAPEC_VARIANTS, RSRNEI_VARIANTS, rsapec_abundance_names, rsapec_abundances,
    rsapec_default_temperature, rsapec_options, evaluate_rsapec!, evaluate_rsrnei!

abstract type AbstractRsapecModel{T} <: AbstractApecModel{T} end
abstract type AbstractRsrneiModel{T} <: AbstractNEIModel{T} end

resonance_fit_column(value) = fit_parameter(value, 0.0, 1e4, true)

for (_, _, constructor, model, mode) in RSAPEC_VARIANTS
    kind = Val(mode)
    abundance_names = mode === :full ? VVAPEC_PARAMETER_NAMES : rsapec_abundance_names(kind)
    names = (:K, :kT, abundance_names..., :redshift, :velocity, :rs_column)
    fields = [:($parameter::T) for parameter in names]
    default_temperature = rsapec_default_temperature(kind)
    limits = mode === :tied ? (0.008, 64.0) : (0.0808, 68.447)
    abundance_max = mode === :tied ? 5.0 : 1000.0

    @eval struct $model{T,D<:AtomDB} <: AbstractRsapecModel{T}
        db::D
        options::ApecOptions
        $(fields...)
    end

    @eval function $constructor(db::AtomDB; K = 1.0, kT = $default_temperature, redshift = 0.0,
            velocity = 0.0, rs_column = 0.0, abundance_table = :angr, trace_abundance = nothing, elements...)
        options = rsapec_options($kind, abundance_table, trace_abundance)
        values = element_parameters(elements, $abundance_names)
        abundances = map(value -> fit_parameter(value, 0.0, $abundance_max, true), values)
        return $model(db, options, common_parameters(K, kT, $limits)..., abundances...,
            fit_parameter(redshift, -0.999, 10.0, true), fit_parameter(velocity, 0.0, 1e6, true),
            resonance_fit_column(rs_column))
    end

    @eval function model_abundances(model::$model)
        values = map(name -> getfield(model, name), $abundance_names)
        return rsapec_abundances($kind, values, model.options)
    end
end

for (_, _, constructor, model, mode) in RSRNEI_VARIANTS
    kind = Val(mode)
    abundance_names = nei_parameter_names(kind)
    names = (:K, :kT, :kT_init, :tau, abundance_names..., :redshift, :velocity, :rs_column)
    fields = [:($parameter::T) for parameter in names]

    @eval struct $model{T,D<:AtomDB} <: AbstractRsrneiModel{T}
        db::D
        options::ApecOptions
        $(fields...)
    end

    @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0, kT_init = 2.0, tau = 1e11,
            rs_column = 0.0, options...)
        history = (fit_parameter(kT_init, 0.0808, 79.9, false), fit_parameter(tau, 0.0, 5e13, false))
        return nei_model($model, db, K, kT, history, $kind, true, (resonance_fit_column(rs_column),);
            options..., thermal_broadening = true)
    end

    @eval function model_abundances(model::$model)
        values = map(name -> getfield(model, name), $abundance_names)
        return nei_abundances($kind, values, model.options)
    end
end

function SpectralFitting.invoke!(output, edges, model::AbstractRsapecModel)
    return evaluate_rsapec!(output, edges, model.db, model_abundances(model), model.options, model.kT;
        redshift = model.redshift, velocity = model.velocity, rs_column = model.rs_column)
end

function SpectralFitting.invoke!(output, edges, model::AbstractRsrneiModel)
    return evaluate_rsrnei!(output, edges, model.db, model.options, model.kT, model.tau, model.kT_init,
        model_abundances(model); redshift = model.redshift, velocity = model.velocity, rs_column = model.rs_column)
end
