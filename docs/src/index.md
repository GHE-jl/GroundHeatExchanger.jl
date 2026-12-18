# GroundHeatExchanger.jl

These docs follow the latest release on main.

*Full thermal simulation of ground heat exchangers, in pure Julia.*

`GroundHeatExchanger.jl` is the **assembly package** of the GHE.jl ecosystem. It takes the borehole
thermal resistance from
[`BoreholeResistance.jl`](https://github.com/GHE-jl/BoreholeResistance.jl), the borehole responses
of the ground models from
[`GroundResponse.jl`](https://github.com/GHE-jl/GroundResponse.jl) and the short-term ANNs from
[`GroundHeatExchangerANN.jl`](https://github.com/GHE-jl/GroundHeatExchangerANN.jl), and assembles
them into a time-domain simulation of the **mean fluid, inlet and outlet temperatures** of a ground
heat exchanger under a time-varying load. The thermal resistance and capacity model of
[`GroundHeatExchangerTRCM.jl`](https://github.com/GHE-jl/GroundHeatExchangerTRCM.jl)
is an optional short-term model, through a package extension.

```
 BoreholeResistance.jl        GroundResponse.jl         GroundHeatExchangerANN.jl
   fluid_property               ILSModel, FLSModel, …     PublishedANN, DeepANN
   resistance_ULoop_effective   gmatrix, borefield        ann, ann_nodes
              ↘                         ↓                         ↙
                           GroundHeatExchanger.jl
   spatial superposition (gfunction, bc_I … bc_IV) · temporal superposition (FFT)
   fluid_temperature · outlet/inlet_temperature · outlet_gfunction
                                        ↑
           GroundHeatExchangerTRCM.jl (optional, package extension)
```

A single `using GroundHeatExchanger` re-exports the whole ecosystem, so the entire pipeline — fluid
properties, resistances, ground models, superposition and temperatures — is available from one
import.

## What this package adds

On top of the upstream packages, `GroundHeatExchanger.jl` provides:

- **Spatial superposition** — [`gfunction`](@ref), the g-function of one borehole or of a
  borefield, under the boundary conditions BC-I to BC-III ([`bc_I`](@ref), [`bc_II`](@ref),
  [`bc_III`](@ref)), and [`bc_IV`](@ref), parallel single U-tubes fed at the same inlet fluid
  temperature.
- **Temporal superposition** — [`convolution`](@ref) and friends, an FFT-based ``O(n\log n)``
  convolution of the load history with the g-function, including a **non-stationary** variant
  ([`convolution_ns`](@ref)) for time-varying operating conditions.
- **Fluid temperatures** — [`fluid_temperature`](@ref), [`outlet_temperature`](@ref) and
  [`inlet_temperature`](@ref) from the load, resistance and g-function.
- **Outlet g-function** — [`outlet_gfunction`](@ref) joins a short-term model to
  any long-term ground model, from minutes to decades: a short-term ANN of
  `GroundHeatExchangerANN.jl` ([`DeepANN`](@ref), the default, or [`PublishedANN`](@ref)), or,
  after `using GroundHeatExchangerTRCM`, the TRCM.
- **g-function interpolation** — the `interp` keyword of the superposition functions, and
  [`pchip_interpolation`](@ref) for reconstructing an expensive signal from a node subset with
  shape-preserving PCHIP interpolation.
- **Utilities** — a synthetic annual [`ground_load_profile`](@ref) and a [`GHE`](@ref) parameter set
  for the examples.

## Installation

`GroundHeatExchanger.jl` is registered in the General registry, along with its dependencies
`BoreholeResistance.jl`, `GroundResponse.jl` and `GroundHeatExchangerANN.jl`, so they all resolve
automatically:

```julia
using Pkg
Pkg.add("GroundHeatExchanger")
```

## Quick start

```julia
using GroundHeatExchanger

# Geometry and ground properties
H, D, rb, s, ro, ri = 150.0, 2.0, 0.08, 0.05, 0.022, 0.017
ks, Cs, kg, kp      = 3.0, 2.11e6, 1.6, 0.4
T0, V               = 10.0, 30/6e4        # 10 °C undisturbed, 30 L/min flow

# Time vector: 1 year, hourly
t = collect(3600.0:3600:3600*24*365)

# Fluid properties (re-exported from BoreholeResistance)
kf, cf, ρf, μf = fluid_property(T0, :water)
Cf = cf * ρf                              # volumetric specific heat [J/m³·K] for Tin/Tout

# Effective borehole resistance (multipole method)
Rb = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)

# Ground model and heat load
model = FLSModel(H, D, ks, Cs)
Q     = ground_load_profile(t ./ 3600)      # [W], sinusoidal annual profile

# Full simulation — g-function computed and PCHIP-interpolated automatically
Tf   = fluid_temperature(t, Q ./ H, model, rb, T0, Rb)
Tout = outlet_temperature(Tf, Q, V, Cf)
Tin  = inlet_temperature(Tf, Q, V, Cf)
```

## Manual outline

- **[Tutorial](@ref)** — a complete one-year hourly simulation, built up step by step.
- **Modeling theory** — the equations behind the pipeline:
  - [Simulation pipeline](@ref) — how the packages fit together and the master equation.
  - [Spatial superposition](@ref) — the borefield g-function under BC-I to BC-IV.
  - [Temporal superposition](@ref) — the FFT convolution, stationary and non-stationary.
  - [Fluid temperature](@ref) — mean, outlet and inlet temperatures, and the outlet
    g-function.
  - [g-function interpolation](@ref) — the PCHIP node-subset reconstruction.
- **[Utilities](@ref)** — the load profile, head-loss and parameter helpers.
- **[API reference](@ref)** — the complete docstring reference for every symbol defined here.
- **[References](@ref)** — the bibliography underpinning the methods.

## Conventions used throughout

| Symbol | Meaning | Unit |
|---|---|---|
| ``T_f`` | Mean fluid temperature | °C |
| ``T_{in}, T_{out}`` | Inlet / outlet fluid temperature | °C |
| ``T_0`` | Undisturbed ground temperature | °C |
| ``q`` | Heat load per unit borehole length | W/m |
| ``Q`` | Total heat load | W |
| ``g`` | Ground thermal response | °C·m/W |
| ``R_b^*`` | Effective borehole resistance | m·K/W |
| ``k_s`` | Ground thermal conductivity | W/m·K |
| ``V`` | Volumetric flow rate per borehole | m³/s |
| ``C_f = c_f\,\rho_f`` | Fluid **volumetric** specific heat | J/m³·K |

!!! note "Two heat-capacity conventions"
    `resistance_ULoop_effective` takes the **mass-specific** heat ``c_f`` [J/kg·K] and
    the density ``\rho_f`` separately, while [`outlet_temperature`](@ref) and
    [`inlet_temperature`](@ref) take the **volumetric** specific heat
    ``C_f = c_f\,\rho_f`` [J/m³·K]. Compute `Cf = cf * ρf` (from `fluid_property(T, :water)`)
    explicitly.

## Re-exported APIs

`GroundHeatExchanger.jl` re-exports every public symbol of its three upstream packages. Their full
documentation lives in their own sites:

| From | Re-exported symbols | Documentation |
|---|---|---|
| **BoreholeResistance.jl** | `fluid_property`, `Reynolds`, `Prandtl`, `Nusselt`, `resistance_*` | [docs](https://GHE-jl.github.io/BoreholeResistance.jl) |
| **GroundResponse.jl** | `AbstractGroundModel`, `ILSModel` … `MFLSModel`, `gmatrix`, `ils` … `mfls`, `borefield*` | [docs](https://GHE-jl.github.io/GroundResponse.jl) |
| **GroundHeatExchangerANN.jl** | `AbstractANN`, `PublishedANN`, `DeepANN`, `ann`, `ann_nodes` | [docs](https://GHE-jl.github.io/GroundHeatExchangerANN.jl) |

The pages here document the symbols **defined in** `GroundHeatExchanger.jl`, and repeat the
docstrings of the few re-exported symbols they cite (see [API reference](@ref)).
