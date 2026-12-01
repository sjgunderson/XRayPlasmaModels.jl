module XRayPlasmaModelsForwardDiffExt

using ForwardDiff: Dual, value
import XRayPlasmaModels: dem_primal

dem_primal(x::Dual) = dem_primal(value(x))

end
