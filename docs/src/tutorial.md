# Tutorial

This tutorial runs a complete one-year, hourly simulation of a single borehole, from geometry to
inlet/outlet temperatures, then shows the borefield and non-stationary variants and the outlet
g-function. Every function used here is documented in the [API reference](@ref).

## 1. Geometry, ground and a time vector

```julia
using GroundHeatExchanger

H, D, rb, s, ro, ri = 150.0, 2.0, 0.08, 0.05, 0.022, 0.017   # geometry [m]
ks, Cs, kg, kp      = 3.0, 2.11e6, 1.6, 0.4                   # ground + materials
T0, V               = 10.0, 30/6e4                            # 10 °C, 30 L/min

t = collect(3600.0:3600:3600*24*365)    # 1 year, hourly [s]
```

## 2. Fluid properties and borehole resistance

`fluid_property` and the resistance functions are re-exported from `BoreholeResistance.jl`.
Note the two heat-capacity conventions: ``c_f`` (mass-specific) for the resistance, ``C_f =
c_f\,\rho_f`` (volumetric) for the inlet/outlet split.

```julia
kf, cf, ρf, μf = fluid_property(T0, :water)
Cf = cf * ρf                              # volumetric specific heat [J/m³·K]

Rb = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)
```

## 3. A ground model and a load

Pick a ground response model (here the finite line source) and generate an annual load profile with
[`ground_load_profile`](@ref) (which takes time in **hours**):

```julia
model = FLSModel(H, D, ks, Cs)            # re-exported from GroundResponse
Q     = ground_load_profile(t ./ 3600)      # [W]
```

## 4. Mean fluid temperature

[`fluid_temperature`](@ref) ties it together. Pass the per-length load `Q ./ H`, the model, the
geometry and the resistance — the g-function is computed and PCHIP-interpolated automatically:

```julia
Tf = fluid_temperature(t, Q ./ H, model, rb, T0, Rb)
```

Under the hood this evaluates ``T_f = T_0 + q\,R_b^* + (q \star g)`` — see
[Simulation pipeline](@ref).

## 5. Outlet and inlet temperatures

The two ends split symmetrically about the mean. Use the **volumetric** heat capacity `Cf` here:

```julia
Tout = outlet_temperature(Tf, Q, V, Cf)
Tin  = inlet_temperature(Tf, Q, V, Cf)
```

`Tin` and `Tout` straddle `Tf` by ``\pm Q/(2 V C_f)``. See [Fluid temperature](@ref).

## 6. A borehole field

To simulate a field instead of a single borehole, build a coordinate matrix with `borefield`
(re-exported from `GroundResponse.jl`) and pass it to the matching `fluid_temperature` overload —
spatial superposition (BC-II) is applied inside [`gfunction`](@ref):

```julia
xy = borefield(:rectangle, 3, 4, 6.0)     # 3×4 grid, 6 m spacing
Tf = fluid_temperature(t, Q ./ (H * size(xy, 1)), model, rb, xy, T0, Rb)
```

Another boundary condition gives a g-function to pass to the first overload:

```julia
g  = gfunction(t, rb, xy, model; bc = :III, nseg = 8)
Tf = fluid_temperature(t, Q ./ (H * size(xy, 1)), g, T0, Rb)
```

See [Spatial superposition](@ref).

## 7. Controlling g-function interpolation

The `interp` keyword controls PCHIP interpolation. The default (`true`) is accurate for most cases;
set `interp=false` to evaluate the g-function exactly at every step (slower, for reference):

```julia
Tf_exact = fluid_temperature(t, Q ./ H, model, rb, T0, Rb; interp=false)
```

See [g-function interpolation](@ref).

## 8. Time-varying operating conditions

If the flow rate or fluid properties change during the year, the response is no longer described by
a single g-function. Build one g-function column per operating state and use the non-stationary
convolution ([`convolution_ns`](@ref)):

```julia
ks_states = [3.0, 2.0, 1.5]
g_matrix  = hcat([fls(t, rb, H, D, ks_i, Cs) for ks_i in ks_states]...)

ind, state, _ = state_indices(operating_condition_vec)
state_vec     = state_vector(ind, state, length(t))
ΔT            = convolution_ns(Q ./ H, g_matrix, state_vec)
```

See [Temporal superposition](@ref).

## 9. Outlet g-function

[`outlet_gfunction`](@ref) joins a short-term model to the long-term ground model, from
minutes to decades, for a unit temperature step at the borehole outlet. The default short-term
model is the [`DeepANN`](@ref) of `GroundHeatExchangerANN.jl`:

```julia
Cg, Cp = 2.0e6, 1.9e6                     # grout and pipe heat capacities [J/m³·K]
tl     = exp10.(range(log10(60.0), log10(3600 * 24 * 365 * 25); length = 200))
g_out  = outlet_gfunction(tl, ks, Cs, kg, Cg, kp, Cp, Cf, ri, ro, rb, H, V, s, Rb, model;
                                  xy, bc = :II)
```

With `using GroundHeatExchangerTRCM`, the package extension adds a method with the TRCM as
the short-term model (`long = :fls`, the default, joins it to the finite line source at
`tc = 7` days; `long = :trcm` keeps the TRCM at all times):

```julia
using GroundHeatExchangerTRCM

ex    = SingleUTube(; rb, ro, ri, s, kg, Cg, kp, Cp)
fluid = FluidProperties(kf, cf, ρf, μf)
g_out = outlet_gfunction(tl, ex, ks, Cs, H, D, V, fluid; xy, bc = :IV)
```

See [Fluid temperature](@ref).

## Validation scripts

The `script/` directory contains runnable scripts. Run them from the package root (the temperature
script's filename contains a space — quote it):

```
julia --project=script/ -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=script/ "script/script_temperature simulation.jl"
```

| Script | What it shows |
|---|---|
| `script_temperature simulation.jl` | Full pipeline: FLS g → ``R_b^*`` → ``T_f`` / ``T_{in}`` / ``T_{out}``, 1-year hourly. |
| `script_temporal_superposition_stationary.jl` | FFT convolution with an FLS g-function over a 6-day load. |
| `script_temporal_superposition_nonstationary.jl` | Non-stationary convolution across three operating states. |
| `script_outlet_gfunction.jl` | Short- + long-term outlet g-function: Pasquier et al. (2018) Figs. 2a/3, plus a `PublishedANN` vs `DeepANN` borefield comparison. |
| `script_gfunction.jl` | `gfunction` across the ground models (single borehole) and borefield sizes (FLS, BC-II), with benchmarks. |
| `script_spatial_superposition.jl` | BC-I, BC-II and BC-III on a 3×3 field, BC-III convergence with `nseg`, field size scaling, `bc_II` / `bc_III` against the legacy solvers, and the time sampling. |
| `script_borefield_layouts.jl` | The borefield layouts of `borefield`, and the orientation of a field relative to the groundwater flow. |
