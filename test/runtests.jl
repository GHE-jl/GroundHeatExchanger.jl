using Test
using GroundHeatExchanger

@testset "GroundHeatExchanger.jl" begin

    # Shared fixture — GHE() provides realistic parameters; Rb is used as a scalar fixture.
    _, H, D, s, rb, ro, ri, T0, ks, kg, kp, kf, Cs, Cg, Cp, Cf, ρs, ρg, ρp, ρf, μf, vD, V = GHE()
    _, cf, _, _ = fluid_property(T0, :water)
    Rb = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)

    @testset "pchip_interpolation" begin
        tᵢ  = [1.0, 2.0, 4.0, 8.0, 10.0]
        vᵢ  = 3.0 .* tᵢ .- 1.0
        t_q = collect(1.0:0.25:10.0)
        @test isapprox(pchip_interpolation(tᵢ, vᵢ, t_q), 3.0 .* t_q .- 1.0, atol=1)
        @test isapprox(pchip_interpolation(tᵢ, vᵢ, tᵢ), vᵢ, atol=1)
    end

    @testset "GHE" begin
        @test H > 0 && D > 0 && rb > 0 && ks > 0
        @test rb > ro > ri > 0
        @test V > 0 && Cf > 0
    end

    @testset "ground_load_profile" begin
        t_h = collect(0.0:1.0:8760.0)
        Q_h = ground_load_profile(t_h)
        @test length(Q_h) == length(t_h)
        @test !all(iszero, Q_h)
        @test ground_load_profile(0.0) isa Real    # scalar input
    end

    @testset "impulse_func" begin
        q_ramp  = cumsum(rand(Float64, 30))
        f_ramp  = impulse_func(q_ramp)
        @test length(f_ramp) == 30
        @test cumsum(f_ramp) ≈ q_ramp       # cumulative sum of increments = load

        q_const = fill(5.0, 20)
        f_const = impulse_func(q_const)
        @test f_const[1]        == 5.0
        @test all(iszero, f_const[2:end])    # constant load: only first increment is non-zero
    end

    @testset "convolution" begin
        n = 30
        q = cumsum(rand(Float64, n))
        g = collect(Float64, 1:n) ./ n

        # Convolution with ones returns the original load
        @test convolution(q, ones(Float64, n)) ≈ q

        # Constant load: f = [q₀, 0, …], so convolution reduces to q₀·g
        q_c = fill(3.0, n)
        @test convolution(q_c, g) ≈ q_c[1] .* g

        # Agreement with the time-domain definition for small n
        function time_domain_conv(q, g)
            f = impulse_func(q)
            n = length(q); y = zeros(n)
            for i in 1:n, j in 1:i
                y[i] += f[j] * g[i - j + 1]
            end
            return y
        end
        n_s = 12
        q_s = cumsum(rand(Float64, n_s))
        g_s = collect(Float64, 1:n_s)
        @test convolution(q_s, g_s) ≈ time_domain_conv(q_s, g_s)
    end

    @testset "convolutionf" begin
        n = 25
        q = cumsum(rand(Float64, n))
        g = collect(Float64, 1:n) ./ n
        @test convolutionf(impulse_func(q), g) ≈ convolution(q, g)
        @test length(convolutionf(impulse_func(q), g)) == n
    end

    @testset "impulse_func_ns" begin
        n_ns = 20; n_h = n_ns ÷ 2
        q_ns = cumsum(rand(Float64, n_ns))

        # Single state: matches stationary impulse_func
        f_ns1 = impulse_func_ns(q_ns, ones(Int, n_ns))
        @test size(f_ns1) == (n_ns, 1)
        @test vec(f_ns1) ≈ impulse_func(q_ns)

        # Two states: masking and transition impulses
        sv2 = vcat(fill(1, n_h), fill(2, n_ns - n_h))
        f2  = impulse_func_ns(q_ns, sv2)
        @test size(f2) == (n_ns, 2)
        @test all(iszero, f2[1:n_h, 2])            # state 2 inactive in first half
        @test f2[n_h + 1, 2] ≈  q_ns[n_h + 1]     # startup impulse for state 2
        @test f2[n_h + 1, 1] ≈ -q_ns[n_h]          # shutoff impulse for state 1
    end

    @testset "state_vector and state_indices" begin
        # state_vector: docstring example
        @test state_vector([1, 4, 6], [1, 2, 3], 6) == [1, 1, 1, 2, 2, 3]

        # state_indices → state_vector round-trip
        v = [1.0, 1.0, 1.0, 2.0, 2.0, 3.0]
        ind_v, state_v, _ = state_indices(v)
        @test state_vector(ind_v, state_v, length(v)) == [1, 1, 1, 2, 2, 3]

        # Re-entry of a repeated state is consistent (same value → same state index)
        v2 = [1.0, 1.0, 2.0, 2.0, 1.0, 1.0]
        ind2, state2, _ = state_indices(v2)
        sv2 = state_vector(ind2, state2, length(v2))
        @test sv2[1] == sv2[5]    # same value in v2 → same state
        @test sv2[1] != sv2[3]    # different value → different state
    end

    @testset "convolution_ns — overloads agree" begin
        n = 40; n_h = n ÷ 2
        q   = cumsum(rand(Float64, n))
        sv  = vcat(fill(1, n_h), fill(2, n - n_h))
        g1  = collect(Float64, 1:n) ./ n
        g2m = hcat(g1, reverse(g1))   # two distinct g-functions
        f2  = impulse_func_ns(q, sv)

        # Single state: NS convolution equals stationary convolution
        f_single = impulse_func_ns(q, ones(Int, n))
        @test vec(convolution_ns(f_single, reshape(g1, n, 1))) ≈ convolution(q, g1)

        # All four overloads agree
        dT_ref = similar(q); convolution_ns!(dT_ref, f2, g2m)
        @test convolution_ns(f2, g2m)  ≈ dT_ref
        @test convolution_ns(q, g2m, sv) ≈ dT_ref
        ind_ns, st_ns, _ = state_indices(Float64.(sv))
        @test convolution_ns(q, g2m, ind_ns, st_ns) ≈ dT_ref
    end

    t_sim  = collect(3600.0:3600:3600 * 24 * 30)   # 30 days, hourly
    n_sim  = length(t_sim)
    model  = FLSModel(H, D, ks, Cs)
    g_sim  = gfunction(t_sim, rb, [0.0 0.0], model)
    Q_sim  = ground_load_profile(t_sim ./ 3600)
    q_sim  = Q_sim ./ H

    @testset "gfunction" begin
        g_full  = gfunction(t_sim, rb, [0.0 0.0], model; interp=false)
        g_pchip = gfunction(t_sim, rb, [0.0 0.0], model; interp=true)
        @test length(g_full)  == n_sim
        @test length(g_pchip) == n_sim
        @test issorted(g_full)   # FLS g-function is monotone increasing
        rmse = sqrt(sum((g_full .- g_pchip).^2) / n_sim)
        @test rmse < 1e-2        # PCHIP interpolation error is small
    end

    @testset "fluid_temperature" begin
        # Zero load → Tf = T0 everywhere
        @test fluid_temperature(t_sim, zeros(n_sim), g_sim, T0, Rb) ≈ fill(T0, n_sim)

        # Zero g → Tf = T0 + q·Rb (no ground conduction)
        @test fluid_temperature(t_sim, q_sim, zeros(n_sim), T0, Rb) ≈ T0 .+ q_sim .* Rb

        # h-formulation equivalence: T0 + conv(q, Rb + g) == fluid_temperature
        # (g already carries the conductivity normalisation, see gfunction)
        h_nom = Rb .+ g_sim
        @test T0 .+ convolution(q_sim, h_nom) ≈ fluid_temperature(t_sim, q_sim, g_sim, T0, Rb)

        # All overloads agree
        Tf_g = fluid_temperature(t_sim, q_sim, g_sim, T0, Rb)
        Tf_m = fluid_temperature(t_sim, q_sim, model, rb, T0, Rb)
        @test Tf_g ≈ Tf_m
    end

    @testset "outlet and inlet temperature" begin
        Tf_sim = fluid_temperature(t_sim, q_sim, g_sim, T0, Rb)
        Tout   = outlet_temperature(Tf_sim, Q_sim, V, Cf)
        Tin    = inlet_temperature(Tf_sim, Q_sim, V, Cf)

        # Mean of Tin and Tout equals Tf
        @test (Tin .+ Tout) ./ 2 ≈ Tf_sim

        # Energy balance: Q = V·C·(Tin − Tout)
        @test Tin .- Tout ≈ Q_sim ./ (V * Cf)

        # q/H overloads agree with Q overloads
        @test outlet_temperature(Tf_sim, q_sim, H, V, Cf) ≈ Tout
        @test inlet_temperature(Tf_sim, q_sim, H, V, Cf)  ≈ Tin
    end

    @testset "bc_IV" begin
        Hb, Db, rbb, ksb, Csb = 150.0, 2.0, 0.076, 2.5, 2.2e6
        Rbb, Rab, V̇b, Cfb = 0.14, 0.54, 5e-4, 3.9e6

        @testset "steady U-tube coefficients" begin
            for nseg in (1, 8)
                a_in, a_b = GroundHeatExchanger._uloop_coefficients(Hb, nseg, Rbb, Rab, V̇b, Cfb)
                # A uniform wall temperature equal to the inlet temperature gives no heat rate
                @test isapprox(vec(sum(a_b; dims = 2)), -a_in; rtol = 1e-10)
                # Uniform wall temperature: effective resistance of Hellström (1991)
                Rbₑ = Hb / sum(a_in) - Hb / (2 * V̇b * Cfb)
                @test isapprox(Rbₑ, resistance_ULoop_effective(V̇b, Hb, 3900.0, 1000.0, Rbb, Rab;
                    model = "UBW"); rtol = 1e-10)
            end
        end

        t = [86400.0, 30 * 86400.0, 365 * 86400.0]
        @testset "single borehole, one segment: the finite line source" begin
            m1 = FLSModel(Hb, Db, ksb, Csb)
            @test isapprox(bc_IV(t, rbb, [0.0 0.0], m1, Rbb, Rab, V̇b, Cfb; nseg = 1),
                gfunction(t, rbb, [0.0 0.0], m1; interp = true); rtol = 1e-8)
        end

        @testset "between BC-III and BC-I (Cimmino, 2015), BC-III without resistance" begin
            xy = borefield(:rectangle, 2, 2, 6.0)
            t10 = [365 * 86400.0, 10 * 365 * 86400.0]
            m = FLSModel(Hb, Db, ksb, Csb)
            g1 = bc_I(t10, rbb, xy, m)
            g3 = bc_III(t10, rbb, xy, m; nseg = 4)
            g4 = bc_IV(t10, rbb, xy, m, Rbb, Rab, V̇b, Cfb; nseg = 4)
            @test all(g3 .< g4 .< g1)
            @test isapprox(bc_IV(t10, rbb, xy, m, 1e-5, 3e-5, 1.0, Cfb; nseg = 4), g3; rtol = 1e-3)
        end
    end

    # Spatial superposition (BC-I to BC-III, legacy solvers, gfunction)
    include("spatial_superposition.jl")

    # Outlet g-function with the TRCM (package extension)
    include("trcm_extension.jl")

    # Added validation from the book of Lamarche (2023)
    include("validation_Lamarche2023.jl")

end
