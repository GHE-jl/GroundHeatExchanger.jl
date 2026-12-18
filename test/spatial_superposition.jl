# Spatial superposition (BC-I to BC-III, legacy solvers, gfunction), moved from
# GroundResponse.jl 2.x with its own physical parameters.
using GroundHeatExchanger: successive_flux_legacy, bloc_matrix_legacy, segment_response_legacy,
    segment_response_marching_legacy, _segments

let rb = 0.076, H = 150.0, D = 4.0, ks = 3.0, Cs = 2.0e6, Cf = 4.2e6, vD = 1e-6, B = 5.0

@testset "Spatial superposition" begin

    m_fls = FLSModel(H, D, ks, Cs)
    t     = 3600.0 .* exp10.(range(0, log10(8760 * 10), length=20))   # log-spaced (interp = true)
    tu    = 2_592_000.0 .* (1:12)                                      # Δt, 2Δt, … (interp = false)
    xy22  = borefield(:rectangle, 2, 2, B)
    xy33  = borefield(:rectangle, 3, 3, B)
    xy23  = borefield(:rectangle, 2, 3, B)
    resp(tt, xy, m) = gmatrix(tt, rb, xy, m)

    # BC-II: one marching solver, checked against the block matrix (same system, solved at once)
    @testset "bc_II has the block-matrix solution (bloc_matrix_legacy)" begin
        for (xy, m) in ((xy33, m_fls), (borefield(:L, 4, 3, B), m_fls),
                        (xy33, MILSModel(rb, ks, Cs, Cf, vD)),
                        (borefield(:rectangle, 3, 2, B; angle = 30), MFLSModel(H, rb, D, ks, Cs, Cf, vD)))
            g = resp(tu, xy, m)
            @test isapprox(bc_II(g), bloc_matrix_legacy(g), rtol=1e-10)
        end
    end

    @testset "successive_flux_legacy converges to bc_II" begin
        for xy in (xy22, xy33)
            g = resp(tu, xy, m_fls)
            @test isapprox(successive_flux_legacy(g), bc_II(g), rtol=1e-3)
        end
    end

    @testset "bc_II on a symmetric field equals bc_I (fluxes stay equal)" begin
        @test isapprox(bc_II(tu, rb, xy22, m_fls; interp=false),
                       bc_I(tu, rb, xy22, m_fls; interp=false), rtol=1e-10)
    end

    @testset "Low-level arrays match the high-level methods" begin
        @test isapprox(bc_I(resp(t, xy22, m_fls)), bc_I(t, rb, xy22, m_fls; interp=false), rtol=1e-12)
        @test isapprox(bc_II(resp(tu, xy22, m_fls)), bc_II(tu, rb, xy22, m_fls; interp=false),
                       rtol=1e-12)
        @test isapprox(bc_III(_segments(tu, rb, xy22, m_fls, 6)...),
                       bc_III(tu, rb, xy22, m_fls; nseg = 6, interp=false), rtol=1e-12)
    end

    @testset "Onset of the self response (t < 1 h): no interaction, uniform flux" begin
        # The marching recursion is unstable there; the sources do not interact yet
        tb = collect(range(120.0, 3600.0; length = 30))
        g = resp(tb, borefield(:rectangle, 5, 5, 6.0), m_fls)
        @test isapprox(bc_II(g), bloc_matrix_legacy(g), rtol=1e-8)
        @test isapprox(bc_II(g), bc_I(g), rtol=1e-12)
        # g-functions requested from 36 s stay finite, positive and monotonic
        te = 3600.0 .* exp10.(range(-2, log10(8760 * 25), length = 100))
        for (m, bc) in ((m_fls, :II), (MFLSModel(H, rb, D, ks, Cs, Cf, vD), :II), (m_fls, :III))
            ge = gfunction(te, rb, xy33, m; bc)
            # (the moving model reaches a steady state: quadrature noise ~1e-8 on its plateau)
            @test all(isfinite, ge) && all(ge .> 0) && all(diff(ge) .>= -1e-6 * maximum(ge))
        end
    end

    @testset "interp = false requires t = Δt, 2Δt, …" begin
        @test_throws ArgumentError bc_II(t, rb, xy22, m_fls; interp=false)
        @test_throws ArgumentError bc_III(t, rb, xy22, m_fls; nseg = 2, interp=false)
        @test_throws ArgumentError bc_II(tu .+ 60.0, rb, xy22, m_fls; interp=false)
    end

    @testset "Sub-sampling (interp = true) ≈ direct solve on a dense uniform grid" begin
        # The default path solves on the internal uniform blocks and interpolates back. On a
        # log-spaced request it must track the direct solve on an hourly grid to within the
        # sub-sampling tolerance.
        function _li(x, y, xq)
            i = searchsortedlast(x, xq)
            i < 1 && return y[1]; i >= length(x) && return y[end]
            f = (xq - x[i]) / (x[i+1] - x[i]); y[i] * (1 - f) + y[i+1] * f
        end
        tl     = 3600.0 .* exp10.(range(0, log10(8760), length = 15))    # 1 h … 1 yr, log-spaced
        tref   = collect(3600.0:3600.0:3600.0*8760)                      # hourly → resolves early time
        gref   = bc_II(tref, rb, xy22, m_fls; interp = false)
        gsub   = bc_II(tl, rb, xy22, m_fls)                               # interp = true
        gref_at = [_li(tref, gref, q) for q in tl]
        @test isapprox(gsub, gref_at, rtol = 2e-2)
        @test all(diff(gsub) .> 0)                                       # stays monotonic
    end

    @testset "Borefield g-function larger than single-borehole response due to thermal interaction" begin
        g_1 = ils(t, rb, ks, Cs)
        g_4 = bc_II(t, rb, xy22, ILSModel(ks, Cs))
        @test all(g_4 .>= g_1 .* (1 - 1e-4)) && g_4[end] > g_1[end]   # 1e-4: PCHIP sub-sampling
    end

    @testset "Larger borefield gives larger g-function, monotonic in time" begin
        g22 = bc_II(t, rb, xy22, m_fls)
        g33 = bc_II(t, rb, xy33, m_fls)
        @test all(g33 .>= g22 .* (1 - 1e-6)) && g33[end] > g22[end]
        @test all(diff(g22) .> 0) && all(diff(g33) .> 0)
    end

    @testset "BC-I ≥ BC-II, same normalisation" begin
        g1 = bc_I(t, rb, xy33, m_fls)
        g2 = bc_II(t, rb, xy33, m_fls)
        @test all(diff(g1) .> 0)
        @test all(g1 .>= g2 .* (1 - 1e-6))
        @test isapprox(g1, g2, rtol=0.05)
    end

    @testset "BC-I and BC-II stable for MILS & MFLS on a 3×3 field (advection)" begin
        for m in (MILSModel(rb, ks, Cs, Cf, vD), MFLSModel(H, rb, D, ks, Cs, Cf, vD))
            g1 = bc_I(t, rb, xy33, m)
            g2 = bc_II(t, rb, xy33, m)
            @test all(isfinite, g1) && all(g1 .> 0) && all(diff(g1) .>= -1e-12)
            @test all(isfinite, g2) && all(g2 .> 0)
        end
    end
    # BC-III — segment (uniform borehole-wall temperature) spatial superposition
    @testset "bc_III has the solution of both legacy BC-III solvers, nseg = 1…12" begin
        for ns in 1:12
            a = _segments(tu, rb, xy23, m_fls, ns)
            g = bc_III(a...)
            @test isapprox(g, segment_response_marching_legacy(a...), rtol=1e-10)
            @test isapprox(g, segment_response_legacy(a...), rtol=1e-10)
        end
    end

    @testset "bc_III with nseg = 1 is bc_II" begin
        @test isapprox(bc_III(tu, rb, xy33, m_fls; nseg = 1, interp=false),
                       bc_II(tu, rb, xy33, m_fls; interp=false), rtol=1e-10)
    end

    @testset "BC-III is positive, monotonic, and does not exceed BC-II" begin
        g2 = bc_II(t, rb, xy33, m_fls)
        g3 = bc_III(t, rb, xy33, m_fls; nseg = 6)
        @test all(isfinite, g3) && all(g3 .> 0)
        @test all(diff(g3) .> 0)
        @test all(g3 .<= g2 .* (1 + 1e-6) .+ 1e-9)
    end

    @testset "BC-III converges (non-increasing) with more segments" begin
        gA = bc_III(t, rb, xy33, m_fls; nseg = 2)
        gB = bc_III(t, rb, xy33, m_fls; nseg = 8)
        @test all(gB .<= gA .* (1 + 1e-6) .+ 1e-9)
    end

    @testset "BC-III single borehole (nseg > 1) is valid and below conventional FLS" begin
        g_conv = fls(t, rb, H, D, ks, Cs)
        g_bc3  = bc_III(t, rb, [0.0 0.0], m_fls; nseg = 8)
        @test all(isfinite, g_bc3) && all(g_bc3 .> 0) && all(diff(g_bc3) .> 0)
        @test g_bc3[end] <= g_conv[end] * (1 + 1e-6) + 1e-9
    end

    @testset "bc_III on the segment array of GroundResponse.jl matches the high-level method" begin
        nb, nseg = size(xy22, 1), 6
        g3D = gmatrix(tu, rb, xy22, m_fls, nseg)
        @test isapprox(bc_III(g3D, fill(H / nseg, nb * nseg), nb * H),
                       bc_III(tu, rb, xy22, m_fls; nseg, interp=false), rtol=1e-10)
    end
end

# Isotropic model: same g-function after a rotation; moving model: same g-function for a 180°
# rotation of a symmetric field, different for 90° in a non-square field
@testset "Borefield rotation (angle keyword)" begin
    t = 2_592_000.0 .* (1:12)                 # monthly steps, solved directly (interp = false)
    m = FLSModel(H, D, ks, Cs)
    @test gfunction(t, rb, borefield_rectangle(3, 2, B; angle = 30), m; interp = false) ≈
        gfunction(t, rb, borefield_rectangle(3, 2, B), m; interp = false)
    mm = MILSModel(rb, ks, Cs, Cf, vD)
    g0 = gfunction(t, rb, borefield_rectangle(3, 2, B), mm; interp = false)
    @test gfunction(t, rb, borefield_rectangle(3, 2, B; angle = 180), mm;
        interp = false) ≈ g0
    @test !(gfunction(t, rb, borefield_rectangle(3, 2, B; angle = 90), mm;
        interp = false) ≈ g0)
    # A square mirrored about the flow axis (±20°) and its 90° complement (70°) give the same
    # moving-model g-function
    g20 = gfunction(t, rb, borefield_rectangle(3, 3, B; angle = 20), mm; interp = false)
    @test gfunction(t, rb, borefield_rectangle(3, 3, B; angle = -20), mm;
        interp = false) ≈ g20
    @test gfunction(t, rb, borefield_rectangle(3, 3, B; angle = 70), mm;
        interp = false) ≈ g20
end

@testset "gfunction — high-level interface" begin

    t    = 3600.0 .* exp10.(range(0, log10(8760 * 5), length=30))
    xy1  = [0.0 0.0]   # single borehole (1×2 matrix)
    xy22 = borefield(:rectangle, 2, 2, B)
    m    = FLSModel(H, D, ks, Cs)

    @testset "Single borehole — the model at the wall (gmatrix)" begin
        @test isapprox(gfunction(t, rb, xy1, ILSModel(ks, Cs); interp=false),
                       ils(t, rb, ks, Cs), rtol=1e-12)
        @test isapprox(gfunction(t, rb, xy1, m; interp=false), fls(t, rb, H, D, ks, Cs),
                       rtol=1e-12)
        @test isapprox(gfunction(t, rb, xy1, MILSModel(rb, ks, Cs, Cf, vD); interp=false),
                       mils(t, rb, 0.0, rb, ks, Cs, Cf, vD), rtol=1e-12)
    end

    @testset "Single borehole — interp=true (default) approximates the exact model" begin
        @test isapprox(gfunction(t, rb, xy1, m), fls(t, rb, H, D, ks, Cs), rtol=3e-2)
    end

    @testset "Borefield dispatch matches bc_II directly (default)" begin
        @test isapprox(gfunction(t, rb, xy22, m), bc_II(t, rb, xy22, m), rtol=1e-12)
        g1  = gfunction(t, rb, xy1,  m)
        g22 = gfunction(t, rb, xy22, m)
        @test all(diff(g22) .> 0)
        @test all(g22 .>= g1 .* (1 - 1e-6)) && g22[end] > g1[end]
    end

    @testset "bc selector" begin
        tu = 2_592_000.0 .* (1:12)
        @test isapprox(gfunction(t, rb, xy22, m; bc=:I, interp=false),
                       bc_I(t, rb, xy22, m; interp=false), rtol=1e-12)
        @test isapprox(gfunction(tu, rb, xy22, m; bc=:II, interp=false),
                       bc_II(tu, rb, xy22, m; interp=false), rtol=1e-12)
        @test isapprox(gfunction(tu, rb, xy22, m; bc=:III, nseg=6, interp=false),
                       bc_III(tu, rb, xy22, m; nseg=6, interp=false), rtol=1e-12)
        # a single borehole is split into segments under BC-III
        @test isapprox(gfunction(t, rb, xy1, m; bc=:III, nseg=4),
                       bc_III(t, rb, xy1, m; nseg=4), rtol=1e-12)
        # invalid selectors throw
        @test_throws ArgumentError gfunction(t, rb, xy22, m; bc=:IV)
        @test_throws ArgumentError gfunction(t, rb, xy22, ILSModel(ks, Cs); bc=:III)
        @test_throws ArgumentError gfunction(t, rb, xy22, m; interp=false)   # non-uniform t
    end
end

end
