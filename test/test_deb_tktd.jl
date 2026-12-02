@testset "Standard DEB and GUTS-RED TKTD" begin
    # Kooijman (2010) Standard DEB
    deb_hi = StandardDEB(; f = 1.0)
    deb_lo = StandardDEB(; f = 0.6)
    cp_hi = deb_compound_parameters(deb_hi)
    cp_lo = deb_compound_parameters(deb_lo)
    @test cp_hi.L_inf ≈ cp_hi.L_m atol = 1.0e-12
    @test cp_lo.L_inf ≈ 0.6 * cp_lo.L_m atol = 1.0e-12

    # Exact von Bertalanffy trajectory when e(0) = f (starting at constant reserve density)
    sim_hi = simulate_deb(deb_hi; tspan = (0.0, 5000.0), dt = 0.5)
    sim_lo = simulate_deb(deb_lo; tspan = (0.0, 5000.0), dt = 0.5)
    L0 = deb_hi.initial_state[2]
    L_vb_hi = cp_hi.L_inf .- (cp_hi.L_inf - L0) .* exp.(-cp_hi.r_B .* sim_hi.times)
    @test maximum(abs, sim_hi.L .- L_vb_hi) < 1.0e-7
    @test sim_hi.L[end] ≈ cp_hi.L_inf atol = 1.0e-3
    @test sim_lo.L[end] ≈ cp_lo.L_inf atol = 2.0e-3
    @test sim_hi.puberty_time !== nothing
    @test sim_hi.E_R[end] > sim_lo.E_R[end]

    # Exact kappa-rule flux conservation p_C == (p_S + p_G) + (p_J + p_R)
    u_mid = [sim_hi.E[200], sim_hi.L[200], sim_hi.E_H[200], sim_hi.E_R[200]]
    fl = deb_fluxes(deb_hi, u_mid)
    @test fl.p_S + fl.p_G ≈ deb_hi.kappa * fl.p_C atol = 1.0e-12
    @test fl.p_J + fl.p_R ≈ (1.0 - deb_hi.kappa) * fl.p_C atol = 1.0e-12
    @test (fl.p_S + fl.p_G) + (fl.p_J + fl.p_R) ≈ fl.p_C atol = 1.0e-12

    # Time-varying food forcing reduces final length relative to constant f = 1
    sim_pulse_food = simulate_deb(
        deb_hi; tspan = (0.0, 200.0), dt = 0.2,
        food_forcing = t -> t < 100.0 ? 1.0 : 0.4
    )
    sim_const_food = simulate_deb(deb_hi; tspan = (0.0, 200.0), dt = 0.2)
    @test sim_pulse_food.L[end] < sim_const_food.L[end]
    @test_throws ThermodynamicError StandardDEB(; kappa = 1.0)
    @test Tables.istable(typeof(sim_hi))
    @test occursin("StandardDEB", sprint(show, deb_hi))

    # GUTS-RED-SD vs exact closed-form analytical solution under constant exposure
    gsd = GUTSModel(;
        variant = :sd, kd = 0.5, hb = 0.01, bw = 0.4, zw = 1.0,
        default_concentration = 3.0
    )
    sim_sd = simulate_guts(gsd, 3.0; tspan = (0.0, 10.0), dt = 0.005)
    for k in (1, 201, 401, 801, 1201, 2001)
        t = sim_sd.times[k]
        @test sim_sd.survival[k] ≈ guts_survival_analytical(gsd, 3.0, t) atol = 1.0e-5
    end
    # Below threshold zw, only background mortality acts
    @test guts_survival_analytical(gsd, 0.8, 10.0) ≈ exp(-gsd.hb * 10.0) atol = 1.0e-12

    # GUTS-RED-IT vs exact closed-form analytical solution under constant exposure
    git = GUTSModel(;
        variant = :it, kd = 0.5, hb = 0.01, mw = 2.0, beta = 3.0,
        default_concentration = 3.0
    )
    sim_it = simulate_guts(git, 3.0; tspan = (0.0, 10.0), dt = 0.005)
    for k in (1, 201, 401, 801, 1201, 2001)
        t = sim_it.times[k]
        @test sim_it.survival[k] ≈ guts_survival_analytical(git, 3.0, t) atol = 1.0e-7
    end

    # Pulsed time-varying exposure: SD continues dying only while Dw > zw; IT freezes when Dw drops
    pulse_c(t) = (t <= 2.0 || (5.0 <= t <= 7.0)) ? 4.0 : 0.0
    sim_sd_p = simulate_guts(gsd, pulse_c; tspan = (0.0, 10.0), dt = 0.01)
    sim_it_p = simulate_guts(git, pulse_c; tspan = (0.0, 10.0), dt = 0.01)
    @test all(diff(sim_sd_p.survival) .<= 1.0e-14)
    @test all(diff(sim_it_p.survival) .<= 1.0e-14)
    @test sim_it_p.max_damage[end] >= sim_it_p.damage[end]

    # Exact LC50(t) verification: S(t) / S_0(t) == 0.5 for both :sd and :it!
    for t in (1.0, 4.0, 10.0, 20.0)
        lc_sd = guts_lc50(gsd, t)
        s0_sd = exp(-gsd.hb * t)
        @test guts_survival_analytical(gsd, lc_sd, t) / s0_sd ≈ 0.5 atol = 1.0e-11

        lc_it = guts_lc50(git, t)
        s0_it = exp(-git.hb * t)
        @test guts_survival_analytical(git, lc_it, t) / s0_it ≈ 0.5 atol = 1.0e-12
    end
    # LC50(t) is strictly decreasing in exposure duration t
    @test guts_lc50(gsd, 10.0) < guts_lc50(gsd, 4.0) < guts_lc50(gsd, 1.0)
    @test guts_lc50(git, 10.0) < guts_lc50(git, 4.0) < guts_lc50(git, 1.0)

    # EcologicalInterfaces & Tables on GUTS
    g_red = apply_action(
        gsd,
        EnergeticsParameterAction(
            :remediate,
            (; default_concentration = 0.5)
        )
    )
    o_red = outcome(simulate(g_red; rng = Xoshiro(1), tspan = (0.0, 10.0), dt = 0.02))
    o_hi = outcome(simulate(gsd; rng = Xoshiro(1), tspan = (0.0, 10.0), dt = 0.02))
    @test o_red.final_survival > o_hi.final_survival
    @test Tables.istable(typeof(sim_sd))
    @test haskey(parameter_draws(gsd), :kd)
    @test draw_weights(gsd) == [1.0]
end
