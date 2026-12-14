import XRayPlasmaModels: Feklor, Zfeklor, Bfeklor, Zbfeklor
using XRayPlasmaModels: zbfeklor!

abstract type AbstractFeklorModel{T} <: AbstractSpectralModel{T,Additive} end

struct FeklorModel{T} <: AbstractFeklorModel{T}
    K::T
end

struct ZfeklorModel{T} <: AbstractFeklorModel{T}
    K::T
    redshift::T
end

struct BfeklorModel{T} <: AbstractFeklorModel{T}
    K::T
    velocity::T
end

struct ZbfeklorModel{T} <: AbstractFeklorModel{T}
    K::T
    velocity::T
    redshift::T
end

Feklor(; K = 1.0) = FeklorModel(fit_parameter(K, 0.0, 1e24, false))

Zfeklor(; K = 1.0, redshift = 0.0) = ZfeklorModel(fit_parameter(K, 0.0, 1e24, false),
    fit_parameter(redshift, -0.999, 10.0, true))

Bfeklor(; K = 1.0, velocity = 0.0) = BfeklorModel(fit_parameter(K, 0.0, 1e24, false),
    fit_parameter(velocity, 0.0, 1e4, true))

Zbfeklor(; K = 1.0, velocity = 0.0, redshift = 0.0) = ZbfeklorModel(
    fit_parameter(K, 0.0, 1e24, false), fit_parameter(velocity, 0.0, 1e4, true),
    fit_parameter(redshift, -0.999, 10.0, true))

feklor_redshift(::AbstractFeklorModel) = 0.0
feklor_redshift(model::Union{ZfeklorModel,ZbfeklorModel}) = model.redshift
model_velocity(::AbstractFeklorModel) = 0.0
model_velocity(model::Union{BfeklorModel,ZbfeklorModel}) = model.velocity

function SpectralFitting.invoke!(output, edges, model::AbstractFeklorModel)
    # SpectralFitting applies K when invoking an additive model.
    return zbfeklor!(output, edges; redshift = feklor_redshift(model), velocity = model_velocity(model))
end
