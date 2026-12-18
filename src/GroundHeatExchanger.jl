module GroundHeatExchanger

using DSP
using PCHIPInterpolation
using BoreholeResistance
using GroundResponse: AbstractGroundModel, ILSModel, ICSModel, FLSModel, MILSModel, MFLSModel,
    gmatrix, ils, ics, fls, mils, mfls, borefield_geometry, borefield, borefield_rectangle,
    borefield_line, borefield_circle, borefield_L, borefield_U, borefield_open_rectangle
using GroundHeatExchangerANN: AbstractANN, PublishedANN, DeepANN, ann, ann_nodes

# Utilities (pchip_interpolation, GHE, ground_load_profile)
include("utils.jl")

# Temporal superposition (FFT-based convolution)
include("temporal_superposition.jl")

# Spatial superposition: time sub-sampling, then BC-I to BC-IV and `gfunction`
include("time_sampling.jl")
include("spatial_superposition.jl")

# Temperature simulation and outlet g-functions (short-term model joined to a long-term
# ground model; the TRCM method is in ext/GroundHeatExchangerTRCMExt.jl)
include("temperature_simulation.jl")

# Temporal superposition
export convolution, convolutionf, impulse_func, convolution_ns!,
    convolution_ns, impulse_func_ns, state_vector, state_indices

# Spatial superposition, by boundary condition
export gfunction
export bc_I, bc_II, bc_III, bc_IV

# Temperature simulation
export fluid_temperature, outlet_temperature, inlet_temperature, outlet_gfunction

# Interpolation utilities
export pchip_interpolation

# Package utilities
export GHE, ground_load_profile

# Re-exports from BoreholeResistance
export fluid_property
export Reynolds, Prandtl, Nusselt, Nusselt_annulus, convection_coefficient
export friction_factor_Colebrook_White, friction_factor_Tkachenko_Mileikovskyi
export resistance_fluid, resistance_pipe
export resistance_ULoop_borehole, resistance_ULoop_total_internal, resistance_ULoop_effective
export resistance_coaxial, resistance_coaxial_effective

# Re-exports from GroundResponse
export AbstractGroundModel
export ILSModel, ICSModel, FLSModel, MILSModel, MFLSModel
export gmatrix
export ils, ics, fls, mils, mfls
export borefield_geometry
export borefield, borefield_rectangle, borefield_line, borefield_circle,
    borefield_L, borefield_U, borefield_open_rectangle

# Re-exports from GroundHeatExchangerANN (Pasquier, Zarrella & Labib, 2018 — `PublishedANN`;
# Pasquier & Marcotte, 2020 — `DeepANN`, the default)
export AbstractANN, PublishedANN, DeepANN
export ann, ann_nodes

end
