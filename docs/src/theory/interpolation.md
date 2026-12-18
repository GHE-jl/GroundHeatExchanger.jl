# g-function interpolation

Evaluating the analytical g-function (an integral or series, possibly with spatial superposition
over a field) at *every* time step is the dominant cost of a long hourly simulation. Because the
g-function is **smooth and slowly varying on a logarithmic time axis**, it can be evaluated at a
small subset of nodes and reconstructed almost exactly by interpolation. This page documents where
that interpolation happens and the interpolation helpers `GroundHeatExchanger.jl` exposes for reuse.

## Where interpolation happens

Interpolation is performed in the function [`gfunction`](@ref) and the spatial superposition functions
([`bc_I`](@ref) to [`bc_IV`](@ref)). It is toggled by the `interp` keyword: with `interp=true` the
g-function is evaluated on an internal constant-step sub-sampling grid and PCHIP-interpolated to
`t`; with `interp=false` it is evaluated exactly at every `t`.

```julia
g = gfunction(t, rb, xy, model)                # interp=true (default): sub-sampled
g = gfunction(t, rb, xy, model; interp=false)  # exact — no interpolation
```

For the BC-II to BC-IV solvers on a non-uniform `t`, `interp=true` is a *correctness* requirement
(their load history assumes a constant step) as well as a performance win; `interp=false` is valid
only for `t = Δt, 2Δt, …, nΔt`. The sub-sampling blocks are described in
[Spatial superposition](@ref). The same `interp` keyword flows through the
[`fluid_temperature`](@ref) overloads that take a ground model, so interpolation is applied
transparently in a full simulation.

## Why PCHIP

The reconstruction uses a **Piecewise Cubic Hermite Interpolating Polynomial**
([`PCHIPInterpolation.jl`](https://github.com/gerlero/PCHIPInterpolation.jl)). PCHIP is
**shape-preserving**: it does not overshoot or introduce spurious oscillations between nodes, which
matters because a g-function is monotone and an overshoot would inject unphysical wiggles into the
temperature response. On a logarithmic time grid a few hundred nodes reproduce the full g-function to
well within other modelling errors, at a fraction of the evaluation cost.

## Custom interpolation

[`pchip_interpolation`](@ref) is exposed directly as a reusable `GroundHeatExchanger.jl` helper —
for example, to reconstruct any other slowly-varying signal from a node subset:

```julia
id = round.(Int, exp10.(range(0, log10(length(t)); length=150)))  # log-spaced node indices
gᵢ = expensive_function(t[id])         # evaluate only at the nodes
g  = pchip_interpolation(t[id], gᵢ, t) # reconstruct the full vector
```

## Functions on this page

```@docs
pchip_interpolation
```
