# Outlet g-function with the TRCM (package extension GroundHeatExchangerTRCMExt), moved from
# the hybrid and borefield tests of GroundHeatExchangerTRCM.jl.
using GroundHeatExchangerTRCM

let ks = 2.5, Cs = 2.2e6, H = 100.0, D = 4.0, V̇ = 0.4e-3, yr = 365.25 * 86400
    fluid = FluidProperties(0.6, 4180.0, 1000.0, 1.0e-3)
    Cf = fluid.ρf * fluid.cf
    K = V̇ * Cf / H
    single = SingleUTube(rb = 0.075, ro = 0.0167, ri = 0.0137, s = 0.06, kg = 1.5, Cg = 2.0e6,
        kp = 0.4, Cp = 1.8e6)
    small = TRCMSettings(nz = 10, np = 3, ng = 3, ngg = 3, ns = 12)
    set = TRCMSettings(nz = 10, np = 3, ng = 3, ngg = 3, ns = 40, rs = 100.0, nbelow = 8)

    @testset "TRCM + finite line source (long = :fls)" begin
        t = 10.0 .^ range(2, 9; length = 15)
        tc = 2e6                                            # not one of the requested times
        g = outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; tc, settings = small)
        g_tc = trcm(vcat(t[t .<= tc], tc), single, ks, Cs, H, V̇, fluid; settings = small)
        @test g[t .<= tc] ≈ g_tc[1:end-1]
        long = t .> tc
        expected = g_tc[end] .+ K .* (fls(t[long], single.rb, H, D, ks, Cs) .-
                                      fls(tc, single.rb, H, D, ks, Cs))
        @test g[long] ≈ expected
        @test all(diff(g) .> 0)
        # Default contact time: 7 days
        @test outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; settings = small) ≈
              outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; tc = 7 * 86400.0,
                  settings = small)
        # Contact time after the last time: pure TRCM
        @test outlet_gfunction(t[1:5], single, ks, Cs, H, D, V̇, fluid; tc = 1e9,
                  settings = small) ≈ trcm(t[1:5], single, ks, Cs, H, V̇, fluid; settings = small) rtol = 1e-4
        @test_throws ArgumentError outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid;
            long = :ann)
    end

    @testset "Boundary conditions of the long-term part" begin
        xy = borefield(:rectangle, 2, 2, 6.0)
        t = [86400.0, 30 * 86400.0, yr, 10yr]
        tc = 7 * 86400.0
        g2 = outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; xy, settings = small)
        g3 = outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; xy, bc = :III, nseg = 4,
            settings = small)
        g4 = outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; xy, bc = :IV, nseg = 4,
            settings = small)
        @test g2[1] ≈ g3[1] ≈ g4[1]                       # TRCM before the contact time
        @test all(g3[3:4] .< g2[3:4])                     # BC-III below BC-II in the long term
        @test all(isfinite, g4) && all(diff(g4) .> 0)
        # BC-IV: bc_IV with the Δ-circuit of the TRCM, joined at tc
        δ = GroundHeatExchangerTRCM.delta_circuit(single, ks, V̇, fluid)
        gl = bc_IV(vcat(tc, t[2:end]), single.rb, xy, FLSModel(H, D, ks, Cs), δ.Rb, δ.Ra, V̇, Cf;
            nseg = 4)
        @test diff(g4[2:end]) ≈ K .* diff(gl[2:end])
    end

    @testset "TRCM with vertical conduction (long = :trcm)" begin
        t = [3600.0, 86400.0, 30 * 86400.0, yr, 10yr]
        # Single borehole: the TRCM columns of trcm(...; D)
        @test outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; long = :trcm,
                  settings = set) ≈ trcm(t, single, ks, Cs, H, V̇, fluid; D, settings = set)
        # Long term: the borehole-to-borehole responses are close to the finite line source driven
        # by the same mean heat rate
        g_self, g_pair = trcm_pairs(t, single, ks, Cs, H, D, V̇, fluid, [3.0, 6.0, 12.0];
            settings = set)
        @test g_pair[end, :] ≈ K .* fls(10yr, [3.0, 6.0, 12.0], H, D, ks, Cs) rtol = 0.1
        # Borefield (Rose et al., 2026): interaction in the long term only, and on a symmetric field
        # (same heat rate in every borehole) the sum of the responses, up to the interpolation in
        # time of the superposition
        xy = [0.0 0.0; 6.0 0.0; 0.0 6.0; 6.0 6.0]             # distances 6 and √72
        g = outlet_gfunction(t, single, ks, Cs, H, D, V̇, fluid; xy, long = :trcm,
            settings = set)
        gs, gp = trcm_pairs(t, single, ks, Cs, H, D, V̇, fluid, [6.0, sqrt(72)]; settings = set)
        @test length(g) == length(t) && all(diff(g) .> 0)
        @test g[1:2] ≈ gs[1:2] rtol = 1e-3
        @test all(g[4:5] .> gs[4:5])
        @test g ≈ gs .+ 2gp[:, 1] .+ gp[:, 2] rtol = 1e-4
    end
end
