# GroundHeatExchanger.jl

[![CI](https://github.com/GHE-jl/GroundHeatExchanger.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/GHE-jl/GroundHeatExchanger.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-blue.svg)](https://GHE-jl.github.io/GroundHeatExchanger.jl/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPLv3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

A Julia package for the **thermal simulation of ground heat exchangers**: the g-function of one
borehole or of a borefield (spatial superposition under the boundary conditions BC-I to BC-IV), its
FFT convolution with a load history, stationary or not (temporal superposition), the mean fluid,
inlet and outlet temperatures, and the outlet g-function from minutes to decades. It is meant for
hourly simulations of ground-source heat pump systems over many years.

The package is the assembly layer of the GHE.jl ecosystem: it uses
[BoreholeResistance.jl](https://github.com/GHE-jl/BoreholeResistance.jl) for the borehole
resistances and fluid properties, [GroundResponse.jl](https://github.com/GHE-jl/GroundResponse.jl)
for the ground models and borefield layouts, and
[GroundHeatExchangerANN.jl](https://github.com/GHE-jl/GroundHeatExchangerANN.jl) for the short-term
ANNs, and re-exports them, so a single `using GroundHeatExchanger` gives the whole pipeline.
[GroundHeatExchangerTRCM.jl](https://github.com/GHE-jl/GroundHeatExchangerTRCM.jl) adds the TRCM as
a short-term model of `outlet_gfunction`, through a package extension.

## Installation

```julia
using Pkg
Pkg.add("GroundHeatExchanger")
```

## Example

```julia
using GroundHeatExchanger

H, D, rb, s, ro, ri = 150.0, 2.0, 0.08, 0.05, 0.022, 0.017      # geometry [m]
ks, Cs, kg, kp, V   = 3.0, 2.11e6, 1.6, 0.4, 30 / 6e4           # ground, grout, pipe, flow [m³/s]
kf, cf, ρf, μf = fluid_property(10.0, :water)
Rb = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)
xy = borefield(:rectangle, 3, 4, 6.0)                           # 3×4 field, 6 m spacing
t  = collect(3600.0:3600:3600 * 24 * 365)                       # 1 year, hourly [s]
Q  = ground_load_profile(t ./ 3600)                             # field load [W]
Tf = fluid_temperature(t, Q ./ (H * size(xy, 1)), FLSModel(H, D, ks, Cs), rb, xy, 10.0, Rb)
```

## Documentation

The [documentation](https://GHE-jl.github.io/GroundHeatExchanger.jl/) has a tutorial, the modeling
theory and the API reference. The `script/` folder (own environment,
`julia --project=script script/<name>.jl`) reproduces its figures and numbers.
