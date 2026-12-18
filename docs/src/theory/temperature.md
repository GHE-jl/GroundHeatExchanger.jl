# Fluid temperature

This page documents the three temperature outputs of the simulation: the **mean** fluid temperature
``T_f`` and the **outlet** and **inlet** temperatures that bracket it. Together they are what a
sizing or control calculation actually consumes.

## Mean fluid temperature

[`fluid_temperature`](@ref) evaluates the master equation (see [Simulation pipeline](@ref)):

```math
T_f(t) = T_0 + q(t)\,R_b^* + (q \star g)(t).
```

The first term is the undisturbed ground temperature, the second the instantaneous resistance drop
across the borehole, and the third the cumulative ground temperature rise from the
[Temporal superposition](@ref) of the load with the g-function.

The function comes in several overloads of increasing convenience:

```julia
# With a pre-computed g-function vector
fluid_temperature(t, q, g, T0, Rb)          # q in W/m

# With a ground model: g computed and PCHIP-interpolated automatically
fluid_temperature(t, q, m, rb, T0, Rb;        interp=true)   # single borehole
fluid_temperature(t, q, m, rb, xy, T0, Rb;    interp=true)   # borefield (xy: nb×2)
```

The load is always supplied as the heat load **per unit length** `q` [W/m]. To use a total heat
load `Q` [W], divide it yourself by the **entire** borehole length `L = H · (number of boreholes)`
before calling: `q = Q / L`. Overloads taking `Q` and `H` directly were removed because dividing
`Q` by a single borehole depth `H` instead of the full field length is an easy mistake to make.

The model overloads call [`gfunction`](@ref) for you (BC-II for a borefield), so the
g-function is evaluated on a logarithmic node subset and reconstructed by PCHIP interpolation — pass
`interp=false` to disable that and evaluate exactly. See [g-function interpolation](@ref).

## Outlet and inlet temperatures

The mean temperature ``T_f`` is the depth-average of the fluid. The fluid actually *enters* the
borehole warmer (in injection) and *leaves* it cooler, split symmetrically about the mean by the
sensible heat it exchanges:

```math
T_{out} = T_f - \frac{Q}{2\,V\,C_f}, \qquad
T_{in}  = T_f + \frac{Q}{2\,V\,C_f},
```

where ``Q`` [W] is the total load, ``V`` [m³/s] the volumetric flow rate and ``C_f`` [J/m³·K] the
**volumetric** fluid heat capacity. [`outlet_temperature`](@ref) and [`inlet_temperature`](@ref)
each accept either the total load `Q` or the per-length load `q` together with the depth `H`:

```julia
Tout = outlet_temperature(Tf, Q, V, Cf)        # total load Q [W]
Tout = outlet_temperature(Tf, q, H, V, Cf)     # per-length load q [W/m]
Tin  = inlet_temperature(Tf, Q, V, Cf)
```

!!! warning "Use the volumetric heat capacity here"
    ``C_f`` in these formulas is the **volumetric** specific heat ``C_f = c_f\,\rho_f`` [J/m³·K],
    *not* the mass-specific ``c_f`` [J/kg·K] used by `resistance_ULoop_effective`. Compute it as
    `Cf = cf * ρf`, with `cf, ρf` from `fluid_property(T, :water)`.

## Outlet g-function

The models above describe the long-term (Eskilson-type) response. For the first hours to days the
borehole geometry, thermal capacity and vertical fluid advection dominate, and a dedicated
short-term g-function is required. [`outlet_gfunction`](@ref) builds the complete
dimensionless g-function of the borehole **outlet** temperature (``T_{out}``, i.e. the
source-side entering water temperature) from minutes to decades by joining a short-term model to a
long-term ground model. Its impulse is 1 °C (add 1 for the inlet g-function), as opposed
to the 1 W/m of the g-functions. Two short-term models are available.

### Short-term ANN

The default method joins a trained short-term ANN of
[GroundHeatExchangerANN.jl](https://GHE-jl.github.io/GroundHeatExchangerANN.jl) (`ann_nodes`,
re-exported), either the wider-range [`DeepANN`](@ref) (Pasquier & Marcotte, 2020; the **default**,
21-day horizon) or the original [`PublishedANN`](@ref) (Pasquier, Zarrella & Labib, 2018; 7-day
horizon), to any long-term `AbstractGroundModel`. The long-term borehole-wall response ``\tilde g``
[°C·m/W] is converted to an outlet g-function through the effective borehole resistance
``R_b^*`` and shifted to meet the short-term curve at the model's contact time (7 or 21 days):

```math
\bar g = \left(\tilde g + R_b^*\right)\frac{\dot V\,C_f}{H},
```

where ``\tilde g`` is, for a borefield, the field-average response of [`gfunction`](@ref)
under the boundary condition `bc` (`:I`, `:II` or `:III`, with `nseg` segments for BC-III),
normalised to 1 W/m on every borehole, the per-borehole basis the ANN uses.

```julia
Rbₑ   = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)
m     = FLSModel(H, D_buried, ks, Cs)
g_out = outlet_gfunction(t, ks, Cs, kg, Cg, kp, Cp, Cf, ri, ro, rb, H, V̇, s, Rbₑ, m)
```

### Short-term TRCM

A second method takes the thermal resistance and capacity model (TRCM) of
[GroundHeatExchangerTRCM.jl](https://github.com/GHE-jl/GroundHeatExchangerTRCM.jl)
as the short-term model: fluid transit, borehole capacities and thermal short-circuit, for any
exchanger of the TRCM (single and double U-tubes, coaxial, standing column well). It is a **package
extension**, loaded with `using GroundHeatExchangerTRCM`, so that `GroundHeatExchanger.jl`
does not load the ODE solvers of the TRCM:

```julia
using GroundHeatExchanger, GroundHeatExchangerTRCM

g_out = outlet_gfunction(t, ex, ks, Cs, H, D, V̇, fluid; tc = 7 * 86400.0,
    xy = [0.0 0.0], bc = :II, nseg = 8, long = :fls)
```

where `ex` is an exchanger of the TRCM (e.g. `SingleUTube`) and `fluid` its `FluidProperties`. The
keyword `long` selects the long-term model:

- `long = :fls` (default): the TRCM up to the contact time `tc` (7 days by default, the horizon of
  the published ANN), then the increase of the long-term ground model `m` (`FLSModel(H, D, ks, Cs)`
  by default) on the outlet basis,

  ```math
  \bar g(t) = \begin{cases} g_{TRCM}(t) & t \le t_c \\
  g_{TRCM}(t_c) + \dfrac{\dot V\,C_f}{H}\bigl(\tilde g(t) - \tilde g(t_c)\bigr) & t > t_c, \end{cases}
  ```

  where ``\tilde g`` is the response of [`gfunction`](@ref) under `bc = :I`, `:II` or `:III`,
  or of [`bc_IV`](@ref) for `bc = :IV` (single U-tube, with the ``R_b`` and ``R_a`` of the TRCM).
  Once the borehole capacities are saturated, the outlet temperature follows the wall temperature
  shifted by the effective borehole resistance, which cancels out of the junction. The contact time
  must precede the thermal interactions between the boreholes.
- `long = :trcm`: the TRCM with vertical conduction in the ground at all times, for one borehole.
  For a borefield of single U-tubes, the single-borehole and borehole-to-borehole responses of the
  TRCM are combined on the outlet by the BC-II solver, as in Rose et al. (2026): the inlet
  temperature takes the role of the common wall temperature and the temperature drop of each
  borehole the role of its heat rate, so the result is a BC-IV response. It is slower, but it keeps
  the progressive build-up of the flux along each borehole that the finite line source neglects.

## Functions on this page

```@docs
fluid_temperature
outlet_temperature
inlet_temperature
outlet_gfunction
```
