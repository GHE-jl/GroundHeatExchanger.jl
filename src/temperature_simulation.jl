"""
    fluid_temperature(t, q, g, T0, Rbₑ)
    fluid_temperature(t, q, m, rb, T0, Rbₑ; interp=true)
    fluid_temperature(t, q, m, rb, xy, T0, Rbₑ; interp=true)

Compute the mean fluid temperature at the borehole mid-depth:
`Tf(t) = T0 + q(t)·Rbₑ + (q*g)(t)`
where q*g is the temporal superposition (FFT convolution) of the incremental heat load with the
g-function (`g` already carries the conductivity normalisation, see [`gfunction`](@ref)).
When called with a ground model, [`gfunction`](@ref) is invoked internally
with `interp`, pass `interp=false` to evaluate the g-function exactly at every `t` (valid only for
a uniformly spaced `t` with the temporal solvers).
The load is always supplied as a heat load per unit length `q` [W/m]. If you have a total heat
load `Q` [W], divide it by the **entire** borehole length (`L = H · nb. boreholes`) beforehand:
`q = Q / L`.
# Arguments
    - `t`: Time vector [s]
    - `q`: Heat load per unit length q = Q/L [W/m] (`L` is the total borehole length)
    - `g`: Pre-computed g-function [°C·m/W] — from `gfunction`
    - `T0`: Undisturbed ground temperature [°C]
    - `Rbₑ`: Effective borehole thermal resistance [m·K/W]
    - `m`: Ground model (`FLSModel`, `ILSModel`, `MFLSModel`, etc.)
    - `rb`: Borehole radius [m]
    - `xy`: Borehole coordinates (nb × 2) [m] — omit for a single borehole
    - `interp`: enable GroundResponse's constant-step sub-sampling + PCHIP interpolation (default
      `true`); `false` evaluates exactly at every `t` (valid only for a uniformly spaced `t`)
# Output
    - `Tf`: Mean fluid temperature vector [°C]
# Reference
    - Pasquier, P., Zarrella, A., & Labib, R. (2018). Application of artificial neural networks to
        near-instant construction of short-term g-functions. Applied Thermal Engineering, 143,
        910–921.
"""
function fluid_temperature(t::AbstractVector{<:Real}, q::AbstractVector{<:Real},
    g::AbstractVector{<:Real}, T0::Real, Rbₑ::Real)
    length(q) == length(t) && length(g) == length(t) ||
        throw(ArgumentError("Length of q and g must match length of t"))
    return T0 .+ q .* Rbₑ .+ convolution(q, g)
end
function fluid_temperature(t::AbstractVector{<:Real}, q::AbstractVector{<:Real},
    m::AbstractGroundModel, rb::Real, T0::Real, Rbₑ::Real; interp::Bool=true)
    xy = reshape([0.0, 0.0], 1, 2)
    g = gfunction(collect(Float64, t), rb, xy, m; interp=interp)
    return fluid_temperature(t, q, g, T0, Rbₑ)
end
function fluid_temperature(t::AbstractVector{<:Real}, q::AbstractVector{<:Real},
    m::AbstractGroundModel, rb::Real, xy::AbstractMatrix{<:Real},
    T0::Real, Rbₑ::Real; interp::Bool=true)
    g = gfunction(collect(Float64, t), rb, xy, m; interp=interp)
    return fluid_temperature(t, q, g, T0, Rbₑ)
end

"""
    outlet_temperature(Tf, Q, V, C)
    outlet_temperature(Tf, q, H, V, C)

Borehole outlet temperature from the mean fluid temperature: `Tout = Tf − Q/(2·V·C)`.
# Arguments
    - `Tf`: Mean fluid temperature [°C]
    - `Q`: Total heat load [W]
    - `q`: Heat load per unit length [W/m]
    - `H`: Borehole depth [m]
    - `V`: Volumetric flow rate [m³/s]
    - `C`: Fluid volumetric specific heat [J/m³·K] (`cp * ρ` from `fluid_property(T, :water)`)
# Output
    - `Tout`: Outlet fluid temperature [°C]
"""
function outlet_temperature(Tf::AbstractVector{<:Real}, Q::AbstractVector{<:Real},
    V::Real, C::Real)
    length(Q) == length(Tf) || throw(ArgumentError("Length of Q and Tf must match"))
    return Tf .- Q ./ (2 * V * C)
end
function outlet_temperature(Tf::AbstractVector{<:Real}, q::AbstractVector{<:Real}, H::Real,
    V::Real, C::Real)
    length(q) == length(Tf) || throw(ArgumentError("Length of q and Tf must match"))
    return Tf .- (q .* H) ./ (2 * V * C)
end

"""
    inlet_temperature(Tf, Q, V, C)
    inlet_temperature(Tf, q, H, V, C)

Borehole inlet temperature from the mean fluid temperature: `Tin = Tf + Q/(2·V·C)`.
# Arguments
    - `Tf`: Mean fluid temperature [°C]
    - `Q`: Total heat load [W]
    - `q`: Heat load per unit length [W/m]
    - `H`: Borehole depth [m]
    - `V`: Volumetric flow rate [m³/s]
    - `C`: Fluid volumetric specific heat [J/m³·K] (`cp * ρ` from `fluid_property(T, :water)`)
# Output
    - `Tin`: Inlet fluid temperature [°C]
"""
function inlet_temperature(Tf::AbstractVector{<:Real}, Q::AbstractVector{<:Real},
    V::Real, C::Real)
    length(Q) == length(Tf) || throw(ArgumentError("Length of Q and Tf must match"))
    return Tf .+ Q ./ (2 * V * C)
end
function inlet_temperature(Tf::AbstractVector{<:Real}, q::AbstractVector{<:Real}, H::Real,
    V::Real, C::Real)
    length(q) == length(Tf) || throw(ArgumentError("Length of q and Tf must match"))
    return Tf .+ (q .* H) ./ (2 * V * C)
end

"""
    outlet_gfunction(t, ks, Cs, kg, Cg, kp, Cp, Cf, ri, ro, rb, H, V̇, s, Rbₑ, m;
                     xy=[0.0 0.0], clamp=true, bc=:II, nseg=8,
                     interp=size(xy, 1) > 1 || bc === :III, model=DeepANN())

Complete dimensionless g-function of the borehole-**outlet** fluid temperature (`T_out`,
i.e. the entering water temperature on the source (ground) side), spanning minutes to decades.
It joins a short-term ANN g-function to a long-term ground model `m`:
  1. the short-term is `ann(model, ...)` of GroundHeatExchangerANN.jl on its native validity
     horizon (21 days / 95 nodes for the default `DeepANN`; 7 days / 85 nodes for `PublishedANN`);
  2. the long-term is the borehole-wall temperature response of `m` [°C·m/W];
  3. the long-term curve is shifted vertically to meet the short-term curve at the contact
     time, then the two halves are spliced.
`m` may be any `AbstractGroundModel`; when `xy` describes more than one borehole, the spatial
superposition of [`gfunction`](@ref) is applied under the boundary condition `bc` (BC-I, II
or III; BC-IV needs the borehole resistances, see the TRCM method of `outlet_gfunction`).
For a borefield, `gfunction` returns the field-average wall response normalised to 1 W/m on
every borehole, the same per-borehole basis as the short-term ANN g-function, so both halves
join with a matching slope.
The impulse of the outlet g-function is of 1 °C (as opposed to 1 W/m for the models in
GroundResponse.jl).
# Arguments
    - `t`: Time vector [s] (minutes to decades)
    - `ks, Cs, kg, Cg, kp, Cp, Cf, ri, ro, rb, H, V̇, s`: physical inputs of the short-term ANN
        (see `ann`; `s` is the shank spacing)
    - `Rbₑ`: Effective borehole thermal resistance `Rb*` [m·K/W]. The paper's *equivalent*
        borehole resistance, e.g. `resistance_ULoop_effective(...)`.
    - `m`: Long-term ground model (typically `FLSModel(H, D, ks, Cs)`; note its buried
        depth `D` is a distinct quantity from the ANN shank spacing `s`)
    - `xy`: Borehole coordinates (nb × 2) [m] — `[0.0 0.0]` for a single borehole
    - `clamp`: out-of-range handling for the ANN inputs (see `ann`)
    - `bc`: Boundary condition of the long-term superposition, `:I`, `:II` (default) or `:III`
        (see [`gfunction`](@ref))
    - `nseg`: Number of segments per borehole under BC-III (default 8)
    - `interp`: enable the sub-sampling + PCHIP interpolation for the long-term evaluation;
        `false` evaluates exactly at every `t` (default `false` for a single borehole, `true` for a
        borefield or BC-III, whose solvers need a uniform time step)
    - `model`: short-term ANN to join, [`DeepANN`](@ref) (default) or [`PublishedANN`](@ref)
# Output
    - `g`: Dimensionless outlet g-function at `t` [-] (add `1` for the inlet g-function)
# Reference
    - Pasquier, P., Zarrella, A., & Labib, R. (2018). Application of artificial neural networks
        to near-instant construction of short-term g-functions. Applied Thermal Engineering,
        143, 910–921.
    - Pasquier, P., & Marcotte, D. (2020). Robust identification of volumetric heat capacity and
        analysis of thermal response tests by Bayesian inference with correlated residuals.
        Applied Energy, 261, 114394. https://doi.org/10.1016/j.apenergy.2019.114394
"""
function outlet_gfunction(t::AbstractVector{<:Real}, ks, Cs, kg, Cg, kp, Cp, Cf, ri, ro, rb,
    H, V̇, s, Rbₑ, m::AbstractGroundModel;
    xy::AbstractMatrix{<:Real} = reshape([0.0, 0.0], 1, 2), clamp::Bool = true,
    bc::Symbol = :II, nseg::Integer = 8, interp::Bool = size(xy, 1) > 1 || bc === :III,
    model::AbstractANN = DeepANN())

    tv = collect(Float64, t)

    ts_nodes, g_nodes = ann_nodes(model, ks, Cs, kg, Cg, kp, Cp, Cf, ri, ro, rb, H, V̇, s;
        clamp = clamp)
    ts_nodes = Float64.(ts_nodes)
    tc = ts_nodes[end]                            # short-/long-term contact time (model-dependent)
    short = tv .<= tc
    g_short = any(short) ? pchip_interpolation(ts_nodes, g_nodes, tv[short]) : Float64[]
    g_st_contact = g_nodes[end]                   # short-term value at tc (== last node)

    to_outlet(gw) = (gw .+ Rbₑ) .* (V̇ * Cf / H)
    # Prepend tc so the first evaluated value provides the continuity shift.
    tq = vcat(tc, tv[.!short])
    g_long_full = to_outlet(gfunction(tq, rb, xy, m; bc, nseg, interp))
    shift = g_long_full[1] - g_st_contact
    g_long = g_long_full[2:end] .- shift

    return vcat(g_short, g_long)
end
