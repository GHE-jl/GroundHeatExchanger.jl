# Spatial superposition

A single-borehole g-function describes one isolated source. In a **borehole field** the boreholes
interact thermally: each one warms (or cools) the ground around its neighbours, so the field
response is larger than that of an isolated borehole. **Spatial superposition** combines the
single-borehole responses at every pairwise distance into one effective field g-function.

The output is always normalised to 1 W/m on every borehole and returned in °C·m/W, whatever the
boundary condition. The internal space–time solve produces the borefield g-function `ḡ(t)` for a
unit step in time. **Load-side temporal superposition** (the convolution of `ḡ` with an actual
time-varying load) is applied separately, see [Temporal superposition](@ref).

## The four boundary conditions

How the heat load is allowed to distribute among, and along, the boreholes defines the *boundary
condition* of the superposition. The package provides four choices, in order of increasing detail,
each with its own function:

| | Boundary condition | Physical assumption | Function |
|---|---|---|---|
| **BC-I**  | Uniform heat flux | Every borehole emits the **same** flux; no coupling constraint | [`bc_I`](@ref) |
| **BC-II** | Uniform flux per borehole, equal mean temperature | Flux is uniform **along** each borehole; the **mean** wall temperature is equal across boreholes (parallel connection) | [`bc_II`](@ref) |
| **BC-III**| Uniform borehole-wall temperature | Flux varies **within** each borehole so the wall temperature is uniform over the **whole field** | [`bc_III`](@ref) |
| **BC-IV** | Equal inlet fluid temperature | Flux varies **within** each borehole; parallel single U-tubes fed at the **same inlet fluid temperature** | [`bc_IV`](@ref) |

The first three bracket the true field response, with `BC-I ≥ BC-II ≥ BC-III` at any given time (a
finer boundary condition lets the field shed heat more efficiently, lowering the g-function). BC-I
and BC-II coincide for a field whose boreholes are all geometrically equivalent (e.g. a symmetric
2×2 grid), since the fluxes then stay equal. BC-IV lies between BC-III and BC-I, above or below
BC-II (Cimmino, 2015).

Under BC-II to BC-IV, the 1 W/m is the **average** over the field: the flux of each borehole (or
segment) is an unknown, different from one borehole to the next and changing in time. A corner
borehole, for instance, takes a larger share of the load than a central one once the boreholes
interact. That is why these conditions superpose the load history in time as well as in space.

## The response arrays

The raw ingredient of every method is the ``n_b \times n_b`` matrix of distances between every pair
of boreholes, with the diagonal set to the borehole radius ``r_b`` (a borehole's distance "to
itself" is its own wall). `borefield_geometry` (re-exported from `GroundResponse.jl`) builds this
matrix from the coordinate array `xy`, together with the flow-relative angle matrix ``\theta`` (in
degrees, diagonal ``0``). The isotropic models use only ``r``, and the moving models (MILS, MFLS)
also use ``\theta`` because advection makes the pairwise response asymmetric. [`gmatrix`](@ref)
evaluates a model at these matrices and returns the ``n_t \times n_b \times n_b`` response array that
the superposition methods consume:

```math
g_{ij}(t) = g\bigl(r_{ij}, \theta_{ij}, t\bigr), \qquad
r_{ij} = \begin{cases} \lVert \mathbf{x}_i - \mathbf{x}_j \rVert & i \ne j \\ r_b & i = j, \end{cases}
```

where ``\theta_{ij}`` is the angle of the source→receiver direction relative to the flow (``+x``);
for the isotropic models the ``\theta`` dependence drops out.

## BC-I — uniform flux

[`bc_I`](@ref) (the M1 model of Guo et al., 2021) is the simplest scheme: every borehole emits the
same constant flux, and the field g-function is the average over all boreholes of each borehole's
self-plus-mutual response:

```math
\bar g(t) = \frac{1}{n_b} \sum_{i=1}^{n_b} \sum_{j=1}^{n_b} g_{ij}(t).
```

It requires **no linear solve**, which makes it numerically robust even for the strongly asymmetric
response arrays produced by the advection models. It is the upper bound of the four and the scheme
Guo et al. (2021) validated against a 3-D finite-element model with groundwater flow.

## BC-II and BC-III — time marching

BC-II adds the coupling constraint that all boreholes reach the **same mean wall temperature** (as
happens when they are connected in parallel to a common header), while the flux is still uniform
*along* each borehole. BC-III (Cimmino & Bernier, 2014) divides each borehole into `nseg`
**segments** and lets the flux vary from segment to segment, so that the wall temperature is uniform
over the whole field and constant with depth. With `nseg = 1` the two are the same condition, and
they are solved by the same algorithm over ``n_S`` sources: the ``n_b`` boreholes for
[`bc_II`](@ref), or the ``n_b \cdot n_{seg}`` segments for [`bc_III`](@ref). The segment responses
come from the second method of [`gmatrix`](@ref), `gmatrix(t, rb, xy, m, nseg)`, which uses the
**segment-to-segment finite line source** (the `fls` kernel with independent emitting
``(H_1, D_1)`` and receiving ``(H_2, D_2)`` segments).

The flux of each source is constant over each time step, so the unknowns of step ``p`` are the flux
increments ``f_{j,p} = q_j(t_p) - q_j(t_{p-1})`` and the common wall temperature ``T_p``. The
temperature of source ``i`` superposes the response to every increment since ``t = 0``:

```math
T_i(t_p) = \sum_{j} \sum_{l=1}^{p} g_{ij}(t_p - t_{l-1})\, f_{j,l}
         = \sum_{j} g_{ij}(t_p - t_{p-1})\, f_{j,p} + h_{i,p},
\qquad
h_{i,p} = \sum_{l<p} \sum_{j} g_{ij}(t_p - t_{l-1})\, f_{j,l},
```

where the load history ``h_{i,p}`` only involves the increments of earlier steps, already known.
With one common temperature (``T_i(t_p) = T_p`` for every ``i``) and a constant total heat rate
(``\sum_j H_j f_{j,p} = H_{ref}`` at ``p = 1``, ``0`` afterwards), each step solves a small
``(n_S + 1) \times (n_S + 1)`` system:

```math
\begin{bmatrix} g(t_p - t_{p-1}) & -\mathbf{1} \\ \mathbf{H}^\top & 0 \end{bmatrix}
\begin{bmatrix} \mathbf{f}_p \\ T_p \end{bmatrix}
=
\begin{bmatrix} -\mathbf{h}_p \\ H_{ref}\,\delta_{p1} \end{bmatrix}.
```

The g-function is ``\bar g(t_p) = T_p`` (with ``H_{ref}`` the total length, i.e. 1 W/m per
borehole). This is a **direct** solution: no iteration and no tolerance. Stacking every step gives the
single block system of Dusseault et al. (2018), which is lower block-triangular in time; time
marching is its forward substitution, so both give the same solution, at a cost of
``n_t\, n_S^3`` (one factorisation) plus ``n_t^2 n_S^2 / 2`` for the history instead of
``(n_t\, n_S)^3``. On a uniform grid ``t_k = k\,\Delta t`` the lags are themselves grid times,
``g(t_p - t_{l-1}) = g(t_{p-l+1})``, so only ``g`` at the requested times is needed and the step
matrix ``g(\Delta t)`` is factorised once.

The forward substitution multiplies rounding errors by ``g(t_k)/g(\Delta t)`` at every step. It is
therefore unstable when the first step lies in the onset of the self response
(``\Delta t \lesssim r_b^2/\alpha``, below about one hour for usual boreholes), where ``g`` grows by
orders of magnitude from one step to the next. Heat has then not left the vicinity of the borehole
wall: the sources do not interact and their fluxes stay uniform, so the uniform-flux (BC-I) value is
returned for such a block (detected when a self response grows more than tenfold over the first
step). The legacy BC-III solvers have no such safeguard and are wrong on those blocks.

With equal segments, BC-III converges slowly with `nseg` (about as ``1/n_{seg}``).

## BC-IV — equal inlet fluid temperature

BC-IV (Cimmino, 2015) is the "mixed inlet fluid temperatures" boundary condition of pygfunction
(Cimmino & Cook, 2022): identical single U-tube boreholes connected in parallel, all fed at the
same inlet fluid temperature with the same flow rate. Each borehole is split into `nseg` equal
segments whose heat rates are free to vary, as under BC-III, but the wall temperature is no longer
uniform: the heat rate of each segment follows from the steady fluid temperatures in its U-tube.

**Steady U-tube.** The two legs are linked by the Δ-circuit of the borehole (Hellström, 1991):
``R_{1b} = R_{2b} = 2R_b`` from each pipe to the borehole wall, and ``R_{12}`` from pipe to pipe,
with ``1/R_a = 1/R_{12} + 1/(4R_b)``. With ``z`` downward, ``T_1`` the down-going and ``T_2`` the
up-going fluid:

```math
\dot V C_f \frac{dT_1}{dz} = \frac{T_b - T_1}{R_{1b}} + \frac{T_2 - T_1}{R_{12}}, \qquad
-\dot V C_f \frac{dT_2}{dz} = \frac{T_b - T_2}{R_{1b}} + \frac{T_1 - T_2}{R_{12}},
```

with ``T_1(0) = T_{in}`` and ``T_1(H) = T_2(H)``. The system is linear with a constant wall
temperature over each segment, so it is propagated exactly from segment to segment by a matrix
exponential (instead of the closed form of Hellström used in pygfunction; same solution). The heat
rate given to the ground by segment ``k`` is the heat lost by the two legs over the segment:

```math
Q_k = a_{in,k}\, T_{in} + \sum_l a_{b,kl}\, T_{b,l} \quad [\mathrm{W}].
```

A uniform wall temperature equal to ``T_{in}`` gives no heat rate (``\sum_l a_{b,kl} = -a_{in,k}``).

**Step system.** The flux of every segment is constant over each step. The unknowns of step ``p``
are the flux increments ``\mathbf{f}_p`` [W/m], the segment wall temperatures ``\mathbf{T}_b`` and
the common inlet fluid temperature ``T_{in}``:

```math
\mathbf{T}_b = g(t_p - t_{p-1})\, \mathbf{f}_p + \mathbf{h}_p, \qquad
\mathbf{H} \circ (\mathbf{q}_{p-1} + \mathbf{f}_p) = \mathbf{A}_{in}\, T_{in} + \mathbf{A}_b\, \mathbf{T}_b,
\qquad
\mathbf{H}^\top \mathbf{f}_p = H_{ref}\,\delta_{p1},
```

with ``\mathbf{h}_p`` the load history as above, ``\mathbf{q}_{p-1} = \sum_{l<p} \mathbf{f}_l`` the
segment fluxes of the previous step, and ``\mathbf{A}_b`` (block diagonal) and ``\mathbf{A}_{in}``
the U-tube coefficients repeated for every borehole. Eliminating ``\mathbf{T}_b``, each step solves
the same ``(n_S + 1) \times (n_S + 1)`` system, factorised once:

```math
\begin{bmatrix} \operatorname{diag}(\mathbf{H}) - \mathbf{A}_b\, g(t_p - t_{p-1}) & -\mathbf{A}_{in} \\
\mathbf{H}^\top & 0 \end{bmatrix}
\begin{bmatrix} \mathbf{f}_p \\ T_{in} \end{bmatrix}
=
\begin{bmatrix} \mathbf{A}_b\, \mathbf{h}_p - \mathbf{H} \circ \mathbf{q}_{p-1} \\
H_{ref}\,\delta_{p1} \end{bmatrix}.
```

**Output.** The g-function is that of the effective borehole wall temperature of pygfunction,
``T_{in} - (H_{ref}/n_b)/\sum_k a_{in,k}``: the mean fluid temperature less the effective borehole
resistance ``R_b^*`` of the steady U-tube. It therefore compares with the wall g-functions of BC-II
and BC-III, and tends to BC-III when ``R_b \to 0`` and ``\dot V \to \infty``. The fluid temperatures
for 1 W/m per borehole follow as ``T_f = \bar g + R_b^*`` and
``T_{in,out} = T_f \pm H/(2\dot V C_f)``. As for BC-III, equal segments converge about as
``1/n_{seg}``, and the onset of the self response returns the uniform-flux value.

The fluid is steady, so BC-IV holds after the borehole characteristic time. It is joined to a
short-term response at the borehole outlet by the TRCM method of
[`outlet_gfunction`](@ref) (`bc = :IV`, see [Fluid temperature](@ref)).

## Time sampling

BC-II to BC-IV therefore need a uniform grid ``t = \Delta t, 2\Delta t, \dots, n\Delta t``. With
`interp = true` (the default), the g-function is solved on internal uniform blocks — every 2 s to
one minute, every 2 min to one hour, hourly to one day, daily to one month, monthly to one year,
quarterly to ten years and yearly to fifty years (decades beyond), starting from the block of the
smallest requested time — following the geometric progression of Cimmino et al. (2013) and Nguyen &
Pasquier (2021), and the nodes are interpolated to the requested `t` by a monotone cubic (PCHIP) in
``\log t``. This keeps the cost to a few hundred solved times whatever the length of `t`. Each block
restarts from ``t = 0`` with its own step, so the flux redistribution during its first step is not
resolved; the quarterly and yearly blocks keep that error small at the time scales where the
boreholes interact. Pass `interp = false` to solve directly on a `t` that is already
``\Delta t, 2\Delta t, \dots`` (any other `t` is rejected). For BC-I and a single borehole `interp` is
a performance choice only. See also [g-function interpolation](@ref).

!!! note "Scope and cost"
    BC-III and BC-IV are implemented for the finite line source (vertical boreholes). Memory grows
    as ``n_t (n_b\, n_{seg})^2``, so it grows quickly with field size and segment count.

## Selecting the boundary condition

[`gfunction`](@ref) selects the boundary condition with its `bc` keyword (`:I`, `:II`, the
default, or `:III`) and the number of segments with `nseg` (default 8, used by BC-III only):

```julia
xy = borefield(:rectangle, 5, 5, 5.0)
m  = FLSModel(150.0, 4.0, ks, Cs)

g_bc1 = gfunction(t, rb, xy, m; bc = :I)               # BC-I
g_bc2 = gfunction(t, rb, xy, m)                        # BC-II
g_bc3 = gfunction(t, rb, xy, m; bc = :III, nseg = 8)   # BC-III, 8 segments
```

For a single borehole, `gfunction` returns the model at the borehole wall, except under BC-III,
where the flux varies along the borehole. BC-IV needs the borehole resistances and the flow rate,
so it is not available in `gfunction`: call [`bc_IV`](@ref) directly, or the TRCM method of
[`outlet_gfunction`](@ref).

```julia
Rb = resistance_ULoop_borehole(V̇, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)
Ra = resistance_ULoop_total_internal(V̇, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)
g_bc4 = bc_IV(t, rb, xy, m, Rb, Ra, V̇, cf * ρf; nseg = 8)
```

## Two ways to call each method

Every method accepts either a **precomputed response array** (low-level) or **borefield parameters
with a model** (high-level):

```julia
# High-level: pass coordinates and a model — the response array is built internally
g = bc_I(t, rb, xy, MILSModel(rb, ks, Cs, Cf, vD))
g = bc_II(t, rb, xy, FLSModel(150.0, 4.0, ks, Cs))
g = bc_III(t, rb, xy, FLSModel(150.0, 4.0, ks, Cs); nseg = 8)

# Low-level: pass a precomputed response array (any model, or a custom one) on t = Δt, 2Δt, …
tu  = 2_592_000.0 .* (1:12)                          # monthly steps
g3D = gmatrix(tu, rb, xy, FLSModel(150.0, 4.0, ks, Cs))   # nt × nb × nb
g   = bc_II(g3D)
```

The low-level methods of BC-III and BC-IV also take the segment lengths and the reference length of
the energy balance, `bc_III(g, Hseg, Href)` and `bc_IV(g, Hseg, Href, a_in, a_b)`.

A single method is the extension point for custom models: a new `AbstractGroundModel` becomes usable
across `bc_I`, `bc_II` and `gfunction` by defining a [`gmatrix`](@ref) method for it, which
returns the pairwise `nt × nb × nb` response array.

## Legacy solvers

The previous solvers of BC-II and BC-III are kept, unexported, under a `_legacy` suffix. They are used
in `script/script_spatial_superposition.jl` to verify [`bc_II`](@ref) and [`bc_III`](@ref): the
script prints their computing time and their difference to the current solvers. All of them need the
same uniform time grid (provided by `interp = true`).

- `successive_flux_legacy` (BC-II, Nguyen & Pasquier, 2021) iterates on the fluxes of every borehole
  at every time until the wall temperatures agree within 0.1 %, with one convolution per pair of
  boreholes. It converges towards the [`bc_II`](@ref) solution.
- `bloc_matrix_legacy` (BC-II, Dusseault et al., 2018) and `segment_response_legacy` (BC-III) solve
  the whole space–time block system at once. They give the same solution as [`bc_II`](@ref) and
  [`bc_III`](@ref), at a cost growing as ``(n_t\, n_S)^3``.
- `segment_response_marching_legacy` (BC-III) is the marching algorithm reading each lag of the load
  history as a strided slice of `g`, which is slower on large problems.

## Functions on this page

```@docs
gfunction
bc_I
bc_II
bc_III
bc_IV
GroundHeatExchanger.successive_flux_legacy
GroundHeatExchanger.bloc_matrix_legacy
GroundHeatExchanger.segment_response_legacy
GroundHeatExchanger.segment_response_marching_legacy
```
