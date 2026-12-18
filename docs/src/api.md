# API reference

This page indexes every symbol **defined in** `GroundHeatExchanger.jl`. Symbols re-exported from
`BoreholeResistance.jl`, `GroundResponse.jl` and `GroundHeatExchangerANN.jl` are documented in their
own sites (see [Re-exported APIs](@ref)).

```@index
Modules = [GroundHeatExchanger]
```

## By topic

### Spatial superposition functions

- [`gfunction`](@ref) — g-function of one borehole or of a borefield, by boundary condition
  (`bc = :I`, `:II` or `:III`, `nseg`, `interp`)
- [`bc_I`](@ref) — uniform flux (no solve)
- [`bc_II`](@ref) — uniform flux per borehole, equal mean wall temperature
- [`bc_III`](@ref) — uniform wall temperature, `nseg` segments per borehole
- [`bc_IV`](@ref) — parallel single U-tubes fed at the same inlet fluid temperature, `nseg`
  segments per borehole
- `successive_flux_legacy`, `bloc_matrix_legacy`, `segment_response_legacy`,
  `segment_response_marching_legacy` — unexported legacy solvers of BC-II and BC-III

### Temporal superposition functions

- [`convolution`](@ref), [`convolutionf`](@ref) — stationary FFT convolution
- [`impulse_func`](@ref) — incremental load function
- [`convolution_ns`](@ref), [`convolution_ns!`](@ref) — non-stationary convolution
- [`impulse_func_ns`](@ref) — per-state incremental load matrix
- [`state_indices`](@ref), [`state_vector`](@ref) — operating-state bookkeeping

### Fluid temperatures

- [`fluid_temperature`](@ref) — mean fluid temperature
- [`outlet_temperature`](@ref), [`inlet_temperature`](@ref) — ends of the loop
- [`outlet_gfunction`](@ref) — complete short-/long-term outlet (EWT) g-function,
  with a short-term ANN, or with the TRCM after `using GroundHeatExchangerTRCM`
  (package extension `GroundHeatExchangerTRCMExt`)

### Interpolation

- [`pchip_interpolation`](@ref) — shape-preserving reconstruction

### Utility functions

- [`ground_load_profile`](@ref) — synthetic annual load
- [`GHE`](@ref) — example parameter set

!!! tip "Where the docstrings live"
    Full signatures and argument lists are rendered inline on the theory pages:
    [Spatial superposition](@ref), [Temporal superposition](@ref), [Fluid temperature](@ref),
    [g-function interpolation](@ref) and [Utilities](@ref).

## Re-exported symbols cited here

The docstrings of the re-exported symbols cited on these pages are repeated below. The short-term
ANNs (`ann`, `ann_nodes`, their validity ranges and training) are documented in the
[GroundHeatExchangerANN.jl](https://GHE-jl.github.io/GroundHeatExchangerANN.jl) site, and the
ground models and borefield layouts in the
[GroundResponse.jl](https://GHE-jl.github.io/GroundResponse.jl) site.

```@docs
AbstractGroundModel
FLSModel
MILSModel
MFLSModel
gmatrix
borefield
PublishedANN
DeepANN
```
