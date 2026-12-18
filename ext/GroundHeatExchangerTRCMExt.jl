# Outlet g-function with the thermal resistance and capacity model (TRCM) of
# GroundHeatExchangerTRCM.jl as the short-term model. Loaded with
# `using GroundHeatExchangerTRCM`, so that GroundHeatExchanger.jl does not carry the ODE
# solvers of the TRCM.
module GroundHeatExchangerTRCMExt

using GroundHeatExchanger
using GroundHeatExchanger: _interp_gfunction
using GroundHeatExchangerTRCM: AbstractExchanger, SingleUTube, Casing, FluidProperties,
    TRCMSettings, trcm, trcm_pairs, delta_circuit

"""
    outlet_gfunction(t, ex, ks, Cs, H, D, V̇, fluid; tc = 7 days, m = FLSModel(H, D, ks, Cs),
        xy = [0.0 0.0], bc = :II, nseg = 8, long = :fls, casing = nothing, settings = TRCMSettings())

Outlet g-function from seconds to decades with the TRCM (`trcm` of
GroundHeatExchangerTRCM.jl) as the short-term model: fluid transit, borehole capacities
and thermal short-circuit, for any exchanger of the TRCM. Available after
`using GroundHeatExchangerTRCM`. Two long-term models:
- `long = :fls` (default): the TRCM up to the contact time `tc`, then the increase of the long-term
    ground model `m` (the finite line source by default) under the boundary condition `bc`:

        g(t) = g_TRCM(t)                                  for t ≤ tc
        g(t) = g_TRCM(tc) + (V̇·Cf/H)·(g_m(t) - g_m(tc))   for t > tc

    where `g_m` is the response of [`gfunction`](@ref) to 1 W/m (BC-I, II or III), or of
    [`bc_IV`](@ref) for `bc = :IV` (single U-tube, with the `Rb` and `Ra` of the TRCM). Once the
    borehole capacities are saturated, the outlet temperature follows the wall temperature shifted by
    the effective borehole resistance, which cancels out of the junction. The contact time must
    precede the thermal interactions between the boreholes (7 days by default, the horizon of the
    published short-term ANN).
- `long = :trcm`: TRCM columns with vertical conduction in the ground at all times, `trcm(...; D)`
    for a single borehole. For a borefield of single U-tubes, the single-borehole and
    borehole-to-borehole responses of `trcm_pairs` are combined on the outlet by the BC-II solver,
    as in Rose et al. (2026): the inlet temperature takes the role of the common wall temperature
    and the temperature drop of each borehole the role of its heat rate, so the result is a BC-IV
    response (`bc`, `m`, `tc` and `casing` are not used). Slower, but it keeps the progressive
    build-up of the flux along each borehole that the finite line source neglects.
# Arguments
    - `t`: Time vector, strictly positive and increasing [s]
    - `ex`: Ground heat exchanger of GroundHeatExchangerTRCM.jl (`SingleUTube`,
        `DoubleUTube`, `Coaxial` or `StandingColumn`)
    - `ks`: Ground thermal conductivity [W/mK]
    - `Cs`: Ground volumetric heat capacity [J/m³K]
    - `H`: Borehole length [m]
    - `D`: Buried depth of the borehole heads [m]
    - `V̇`: Volumetric flow rate in each borehole [m³/s]
    - `fluid`: Heat carrier fluid (`FluidProperties`)
# Keywords
    - `tc`: Contact time between the TRCM and the ground model [s] (default 7 days)
    - `m`: Long-term ground model (default `FLSModel(H, D, ks, Cs)`)
    - `xy`: Borehole coordinates (nb × 2) [m] (default a single borehole)
    - `bc`: Boundary condition of the long-term superposition, `:I`, `:II` (default), `:III` or
        `:IV`
    - `nseg`: Number of segments per borehole under BC-III and BC-IV (default 8)
    - `long`: Long-term model, `:fls` (default) or `:trcm`
    - `casing`: `Casing` of the top of the borehole, or `nothing` (default; `long = :fls` only)
    - `settings`: Discretization of the TRCM (`TRCMSettings`)
# Output
    - `g`: Outlet g-function at `t` [-] (add 1 for the inlet g-function)
# Reference
    - Pasquier, P., & Marcotte, D. (2014). Joint use of quasi-3D response model and spectral method
        to simulate borehole heat exchanger. Geothermics, 51, 281–299.
        https://doi.org/10.1016/j.geothermics.2014.02.001
    - Rose, C., Pasquier, P., Nguyen, A., & Labib, R. (2026). A unified framework for the
        construction of short- and long-term g-functions for parallel-connected ground heat
        exchangers. International Journal of Heat and Mass Transfer, 261, 128565.
        https://doi.org/10.1016/j.ijheatmasstransfer.2026.128565
"""
function GroundHeatExchanger.outlet_gfunction(t::AbstractVector{<:Real},
    ex::AbstractExchanger, ks, Cs, H, D, V̇, fluid::FluidProperties; tc::Real = 7 * 86400.0,
    m::AbstractGroundModel = FLSModel(H, D, ks, Cs), xy::AbstractMatrix{<:Real} = [0.0 0.0],
    bc::Symbol = :II, nseg::Integer = 8, long::Symbol = :fls,
    casing::Union{Nothing,Casing} = nothing, settings::TRCMSettings = TRCMSettings())

    tv = collect(Float64, t)
    long === :trcm && return _trcm_long(tv, ex, ks, Cs, H, D, V̇, fluid, xy, settings)
    long === :fls || throw(ArgumentError("long must be :fls or :trcm, got :$long"))
    tc > 0 || throw(ArgumentError("the contact time tc must be strictly positive"))

    # Short term: TRCM on the requested times up to tc, and at tc itself
    short = tv .<= tc
    g_trcm = trcm(unique(vcat(tv[short], tc)), ex, ks, Cs, H, V̇, fluid; casing, settings)
    g_short = g_trcm[1:count(short)]
    all(short) && return g_short

    # Long term: wall response since tc, on the outlet basis (1 W/m → V̇·Cf/H per K)
    Cf = fluid.ρf * fluid.cf
    tl = vcat(tc, tv[.!short])
    gl = if bc === :IV
        ex isa SingleUTube && m isa FLSModel || throw(ArgumentError(
            "bc = :IV is available for a single U-tube and an FLSModel"))
        δ = delta_circuit(ex, ks, V̇, fluid)
        bc_IV(tl, ex.rb, xy, m, δ.Rb, δ.Ra, V̇, Cf; nseg)
    else
        gfunction(tl, ex.rb, xy, m; bc, nseg, interp = size(xy, 1) > 1 || bc === :III)
    end
    return vcat(g_short, g_trcm[end] .+ V̇ * Cf / H .* (gl[2:end] .- gl[1]))
end

"""
    _trcm_long(t, ex, ks, Cs, H, D, V̇, fluid, xy, settings)

TRCM with vertical conduction at all times: `trcm(...; D)` for a single borehole; for a borefield,
the responses of `trcm_pairs` for every distinct distance between the boreholes, computed in one
solve on the time blocks of the superposition and combined by `bc_II` (Rose et al., 2026). The
response array holds the inlet response `1 + g_self` on its diagonal and the outlet of a receiver
in recirculation elsewhere; the common inlet temperature returned by `bc_II` is 1 above the mixed
outlet.
"""
function _trcm_long(t, ex, ks, Cs, H, D, V̇, fluid, xy, settings)
    nb = size(xy, 1)
    nb == 1 && return trcm(t, ex, ks, Cs, H, V̇, fluid; D, settings)
    ex isa SingleUTube || throw(ArgumentError(
        "long = :trcm for a borefield needs single U-tubes (receivers of trcm_pairs)"))
    r = [round(hypot(xy[i, 1] - xy[j, 1], xy[i, 2] - xy[j, 2]); digits = 6)
         for i in 1:nb, j in 1:nb]
    d = sort(unique(r[r .> 0]))                              # one receiver per distinct distance
    pair = indexin(r, d)                                     # receiver of each pair of boreholes

    # Time blocks of the superposition (recorded by a first, empty pass), and one solve of the pair
    # system on all their times
    blocks = Vector{Float64}[]
    _interp_gfunction(t, tb -> (push!(blocks, tb); zero(tb)))
    tu = sort(unique(reduce(vcat, blocks)))
    g_self, g_pair = trcm_pairs(tu, ex, ks, Cs, H, D, V̇, fluid, d; settings)
    k = Dict(tu[n] => n for n in eachindex(tu))

    response(tb) = [i == j ? 1 + g_self[k[tb[n]]] : g_pair[k[tb[n]], pair[i, j]]
                    for n in eachindex(tb), i in 1:nb, j in 1:nb]
    return _interp_gfunction(t, tb -> bc_II(response(tb)) .- 1)
end

end
