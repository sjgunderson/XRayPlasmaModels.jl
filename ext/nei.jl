import XRayPlasmaModels: Nei, Vnei, Vvnei, Bnei, Bvnei, Bvvnei,
    Rnei, Vrnei, Vvrnei, Brnei, Bvrnei, Bvvrnei,
    Gnei, Vgnei, Vvgnei, Bgnei, Bvgnei, Bvvgnei,
    Pshock, Vpshock, Vvpshock, Bpshock, Bvpshock, Bvvpshock,
    Npshock, Vnpshock, Vvnpshock, Bnpshock, Bvnpshock, Bvvnpshock,
    Sedov, Vsedov, Vvsedov, Bsedov, Bvsedov, Bvvsedov,
    Equil, Vequil, Bequil, Bvequil
using XRayPlasmaModels: NEI_VARIANTS, nei_abundance_names, nei_abundances, nei_options,
    evaluate_nei!, nei_velocity_option, pshock_ages, require_nei,
    NpshockHistory, SedovHistory, require_sedov

abstract type AbstractNEIModel{T} <: AbstractSpectralModel{T,Additive} end

nei_parameter_names(kind) = nei_abundance_names(kind)
nei_parameter_names(::Val{:full}) = VVAPEC_PARAMETER_NAMES
model_velocity(::AbstractNEIModel) = 0.0

const NEI_HISTORY_FIELDS = (
    ionizing = (:tau,),
    recombining = (:kT_init, :tau),
    generalized = (:tau, :kT_ave),
    plane_shock = (:tau_low, :tau_high),
    nonuniform_shock = (:kT_e, :tau_low, :tau_high),
    sedov = (:kT_e, :tau),
    equilibrium = (),
)

for (_, constructor, model, family, mode, broadened) in NEI_VARIANTS
    kind = Val(mode)
    abundance_names = nei_parameter_names(kind)
    history_fields = getproperty(NEI_HISTORY_FIELDS, family)
    names = (:K, :kT, history_fields..., abundance_names..., :redshift)
    broadened && (names = (names..., :velocity))
    fields = [:($parameter::T) for parameter in names]

    @eval struct $model{T,D<:AtomDB} <: AbstractNEIModel{T}
        db::D
        options::ApecOptions
        $(fields...)
    end

    if broadened
        @eval model_velocity(model::$model) = model.velocity
    end

    @eval function model_abundances(model::$model)
        values = map(name -> getfield(model, name), $abundance_names)
        return nei_abundances($kind, values, model.options)
    end

    if family === :ionizing
        @eval nei_history(model::$model) = (model.tau, nothing, model.kT)
        @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0, tau = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            history = (fit_parameter(tau, 0.0, 5e13, false),)
            return nei_model($model, db, K, kT, history, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :recombining
        @eval nei_history(model::$model) = (model.tau, model.kT_init, model.kT)
        @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0, kT_init = 2.0, tau = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            history = (fit_parameter(kT_init, 0.0808, 79.9, false), fit_parameter(tau, 0.0, 5e13, false))
            return nei_model($model, db, K, kT, history, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :generalized
        @eval nei_history(model::$model) = (model.tau, nothing, model.kT_ave)
        @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0, tau = 1e11, kT_ave = 1.0,
                thermal_broadening::Bool = $broadened, options...)
            history = (fit_parameter(tau, 0.0, 5e13, false), fit_parameter(kT_ave, 0.0808, 79.9, false))
            return nei_model($model, db, K, kT, history, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :plane_shock
        @eval function nei_history(model::$model)
            return pshock_ages(model.tau_low, model.tau_high), nothing, model.kT
        end
        @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0, tau_low = 0.0, tau_high = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            history = (fit_parameter(tau_low, 0.0, 5e13, true), fit_parameter(tau_high, 1e8, 5e13, false))
            return nei_model($model, db, K, kT, history, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :nonuniform_shock
        @eval function nei_history(model::$model)
            return NpshockHistory(model.kT_e, model.tau_low, model.tau_high), nothing, model.kT
        end
        @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0, kT_e = 0.5,
                tau_low = 0.0, tau_high = 1e11, thermal_broadening::Bool = $broadened, options...)
            history = (fit_parameter(kT_e, 0.01, 79.9, false), fit_parameter(tau_low, 0.0, 5e13, true),
                fit_parameter(tau_high, 1e8, 5e13, false))
            return nei_model($model, db, K, kT, history, $kind, $broadened; thermal_broadening, options...)
        end
    elseif family === :sedov
        @eval nei_history(model::$model) = (SedovHistory(model.kT_e, model.tau), nothing, model.kT)
        @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0, kT_e = 0.5, tau = 1e11,
                thermal_broadening::Bool = $broadened, options...)
            require_sedov(require_nei(db))
            history = (fit_parameter(kT_e, 0.01, 79.9, false), fit_parameter(tau, 1e8, 5e13, false))
            return nei_model($model, db, K, kT, history, $kind, $broadened; thermal_broadening, options...)
        end
    else
        @eval nei_history(model::$model) = (nothing, nothing, model.kT)
        @eval function $constructor(db::AtomDB; K = 1.0, kT = 1.0,
                thermal_broadening::Bool = $broadened, options...)
            return nei_model($model, db, K, kT, (), $kind, $broadened; thermal_broadening, options...)
        end
    end
end

function nei_model(model, db, K, kT, history, kind, broadened, extra_parameters = ();
        redshift = 0.0, velocity = nothing,
        abundance_table = :angr, trace_abundance = nothing, thermal_broadening::Bool = false, elements...)
    velocity = nei_velocity_option(broadened, velocity)
    require_nei(db)
    options = nei_options(kind, abundance_table, trace_abundance, thermal_broadening)
    upper_limit = kind isa Val{:tied} ? 5.0 : 1000.0
    values = element_parameters(elements, nei_parameter_names(kind))
    abundances = map(value -> fit_parameter(value, 0.0, upper_limit, true), values)
    tail = broadened ? (fit_parameter(velocity, 0.0, 1e6, true),) : ()
    return model(db, options, common_parameters(K, kT, (0.0808, 79.9))..., history..., abundances...,
        fit_parameter(redshift, -0.999, 10.0, true), tail..., extra_parameters...)
end

function SpectralFitting.invoke!(output, edges, model::AbstractNEIModel)
    tau, kT_init, kT_ion = nei_history(model)
    # The additive model interface applies K to the result of invoke!.
    return evaluate_nei!(output, edges, model.db, model.options, model.kT, tau, kT_init,
        model_abundances(model); redshift = model.redshift, velocity = model_velocity(model), kT_ion)
end

function Base.copy(model::AbstractNEIModel{<:FitParam})
    parameters = copy.(SpectralFitting.parameter_vector(model))
    return SpectralFitting.remake_with_parameters(model, parameters)
end

Base.copy(model::AbstractNEIModel{<:Number}) = model
