using Test
using AGNI

ROOT_DIR = abspath(joinpath(dirname(abspath(@__FILE__)),"../"))
RES_DIR         = joinpath(ROOT_DIR,"res/")
OUT_DIR         = joinpath(ROOT_DIR,"out/")
TEST_DIR        = joinpath(ROOT_DIR,"test/")
const lookup_mmw = AGNI.formulae._lookup_mmw
const lookup_count_atoms = AGNI.formulae._lookup_count_atoms
const lookup_colour = AGNI.style._lookup_colour
const lookup_rho = AGNI.consts._lookup_rho

@testset "phys" begin
    # atom counting
    @test AGNI.formulae.count_atoms("H2O") == lookup_count_atoms["H2O"]
    @test AGNI.formulae.count_atoms("CO2") == lookup_count_atoms["CO2"]

    # all molecules
    for molec in AGNI.consts.vols_standard
        @test length(AGNI.formulae.count_atoms(molec)) > 0
        @test AGNI.formulae.get_mmw(molec) > 0.0
    end

    # same_atoms
    @test AGNI.formulae.same_atoms(Dict("H"=>2, "O"=>1), Dict("O"=>1, "H"=>2))

    # mean molecular weight
    @test isapprox(AGNI.formulae.get_mmw("H2O"), lookup_mmw["H2O"]; rtol=1e-12)

    # pretty name replaces digits (subscript unicode); ensure result differs
    pn = AGNI.style.pretty_name("H2O")
    @test pn != "H2O"
    @test !occursin("2", pn)

    # pretty colour for known gas
    @test AGNI.style.pretty_colour("H2O") == lookup_colour["H2O"]

    # ideal density positive
    rho = AGNI.density._rho_ideal(300.0, 1e5, lookup_mmw["CO2"])
    @test isfinite(rho) && rho > 0.0

    # planck positive
    p = AGNI.phys.evaluate_planck(500.0, 300.0)
    @test p > 0.0

    # gravity approximate
    g = AGNI.phys.grav_accel(5.972e24, 6.371e6)
    @test isapprox(g, 9.81; atol=1.0)

    # liquid density table and fallback
    @test AGNI.density.liquid_rho("H2O") == lookup_rho["H2O"]
    @test AGNI.density.liquid_rho("UNKNOWN") == AGNI.consts.BIGFLOAT

    # thermal diffusivity
    α = AGNI.phys.calc_therm_diffus(0.6, 1000.0, 1000.0)
    @test isapprox(α, 6e-7; rtol=1e-12)

    # equilibrium and skin temperatures
    Teq = AGNI.phys.calc_Teq(1361.0, 0.3)
    @test Teq > 0.0
    Tskin = AGNI.phys.calc_Tskin(1361.0, 0.3)
    @test isapprox(Tskin, Teq * (0.5^0.25); rtol=1e-12)


    # -------------
    # Test thermodynamic lookup data validity
    # -------------
    ideal_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, false)
    @test !ideal_H2O.fail


    # -------------
    # Test heat capacity lookup tables
    # -------------
    # Species whose data file gives a placeholder critical point below the saturation curve
    # take the top of the curve as their critical point, so  that they can condense.
    @testset "critpoint_fallback_to_saturation" begin
        thermo = "$RES_DIR/thermodynamics/"
        FeO = species.load_gas(thermo, "FeO", false, false)
        @test isapprox(FeO.T_crit, maximum(FeO.sat_T); rtol=1e-12)
        @test FeO.T_crit > 2000.0

        # FeO is now subcritical at 2000 K, with a finite saturation pressure far below the
        #    placeholder value used for supercritical gases
        psat = species.get_Psat(FeO, 2000.0)
        @test isfinite(psat) && (psat > 0.0)
        @test psat < 1e3
        # Discrimination guard: without the fallback, T_crit=0.5 K gives the BIGFLOAT sentinel
        @test psat < AGNI.consts.BIGFLOAT / 1e10

        # Real critical points from the data files are preserved (H2O: 647.1 K)
        H2O = species.load_gas(thermo, "H2O", false, false)
        @test isapprox(H2O.T_crit, 647.1; atol=0.1)
        @test species.get_Psat(H2O, 700.0) >= AGNI.consts.BIGFLOAT  # supercritical
    end

    # Saturation pressure [bar] of the other gases that condense, over liquid up to 0.99 of the
    # critical point (NIST Chemistry WebBook, fluid properties) and over ice: CO2 at 1 atm, H2S of
    # Giauque & Blue (1936, table I), NH3 and CH4 of Stull (1947).
    @testset "saturation_curves_match_reference_data_over_liquid_and_ice" begin
        reference = Dict(
            "CO2" => [(219.954, 5.97976), (250.033, 17.8693), (280.039, 41.6484), (300.007, 67.1423),
                      (194.686, 1.01325)],
            "NH3" => [(195.51, 0.0606), (239.711, 1.00699), (300.153, 10.6607), (400.034, 103.034),
                      (181.25, 0.01333)],
            "SO2" => [(197.71, 0.01667), (264.321, 1.06799), (349.961, 16.7064), (424.991, 71.7696)],
            "CH4" => [(94.793, 0.193418), (111.919, 1.03446), (149.921, 10.3624), (188.02, 42.4749)],
            "O2"  => [(54.37, 0.001466), (90.1574, 1.01003), (120.055, 10.2553), (150.004, 42.1933)],
            "H2S" => [(212.21, 0.980563), (299.855, 21.0286), (370.047, 85.362),
                      (164.904, 0.03206), (182.844, 0.16053)],
        )
        for (formula, points) in reference
            gas = species.load_gas("$RES_DIR/thermodynamics/", formula, false, false)
            psat(T) = species.get_Psat(gas, T) / 1e5
            for (T, p) in points
                @test isapprox(psat(T), p; rtol=0.015)
            end
            @test all(diff(gas.sat_T) .> 0)
            @test all(diff(gas.sat_P) .>= 0)
            # no step at the triple point, nor where 2 pieces of the curve over ice meet
            for T in (gas.T_trip, (first(piece) for piece in species.SAT_FITS[formula][5][2:end])...)
                @test isapprox(species._psat_two_phase(formula, T-1e-6), species._psat_two_phase(formula, T); rtol=1e-5)
            end
            @test species.get_Psat(gas, gas.T_crit + 1.0) >= AGNI.consts.BIGFLOAT
        end

        # CO2 ice is far below the last value of the data (0.0153 bar at 154.4 K)
        CO2 = species.load_gas("$RES_DIR/thermodynamics/", "CO2", false, false)
        @test 1e-5 < species.get_Psat(CO2, 120.0) / 1e5 < 5e-5

        # 1 mmHg over ice (Stull 1947); this old value for SO2 has an error of about 15 %
        SO2 = species.load_gas("$RES_DIR/thermodynamics/", "SO2", false, false)
        @test isapprox(species.get_Psat(SO2, 177.65), 133.3; rtol=0.2)
    end

    # Heat of evaporation or sublimation [kJ/mol] measured by the authors that the NIST Chemistry WebBook
    # cites. The step at the triple point is the heat of melting (CH4: Vogt & Pitzer 1976, H2S: Giauque &
    # Blue 1936, others: CRC Handbook).
    @testset "latent_heat_belongs_to_the_phase_of_the_saturation_curve" begin
        measured = Dict(
            "CO2" => [(86.0, 27.2), (195.0, 25.2)],
            "NH3" => [(186.0, 31.2), (239.0, 23.4)],
            "SO2" => [(263.0, 24.9)],
            "CH4" => [(77.0, 9.62), (112.0, 8.2), (160.0, 5.9)],
            "O2"  => [(90.19, 6.82)],
            "H2S" => [(212.77, 18.67)],
        )
        melting = Dict("CO2" => 9.02, "NH3" => 5.65, "SO2" => 7.40, "CH4" => 0.939, "O2" => 0.444, "H2S" => 2.377)
        for (formula, points) in measured
            gas = species.load_gas("$RES_DIR/thermodynamics/", formula, true, false)
            heat(T) = species.get_Lv(gas, T) * gas.mmw / 1e3
            for (T, L) in points
                @test isapprox(heat(T), L; rtol=0.03)
            end

            # Clapeyron equation. The vapour of CO2 fills 0.91 of the ideal volume at its triple point.
            for (T, z) in ((formula == "O2" ? 40.0 : 60.0, 1.0), (0.8*gas.T_trip, 1.0), (gas.T_trip - 0.5, formula == "CO2" ? 0.91 : 1.0),
                           (gas.T_trip + 0.5, formula == "CO2" ? 0.91 : 1.0))
                slope = log(species.get_Psat(gas, T+0.2) / species.get_Psat(gas, T-0.2)) / 0.4
                @test isapprox(heat(T), z * AGNI.consts.R_gas * T^2 * slope / 1e3; rtol=0.05)
            end
            # The curve of SO2 over ice is not steep enough at the triple point
            melt = heat(gas.T_trip-0.1) - heat(gas.T_trip+0.1)
            @test isapprox(melt, melting[formula]; rtol=(formula == "SO2") ? 0.2 : 0.04)

            # Ice needs almost the same heat at each temperature, also where it has no vapour pressure
            ice = heat(gas.T_trip-0.1)
            @test all(0.85*ice .< heat.(0.5:0.5:gas.T_trip-0.1) .< 1.15*ice)
            @test species.get_Lv(gas, gas.T_crit) == 0.0
        end
    end

    # S2 over liquid sulfur, from the end of the S2 data (717.15 K) to the critical point of
    # sulfur (1313 K). Pressures are in bar.
    @testset "S2_saturation_curve_continues_to_the_critical_point" begin
        S2 = species.load_gas("$RES_DIR/thermodynamics/", "S2", false, false)
        psat(T) = species.get_Psat(S2, T) / 1e5
        liquid(T) = species._psat_S2_liquid(T) / 1e5
        eq5(T) = exp(16.1 - 14000/T)     # Zahnle et al. (2016) over liquid sulfur

        # The curve for the solver is the formula. It ends at the critical point of sulfur.
        for T in (717.6, 800.0, 1000.0, 1262.0)
            @test isapprox(psat(T), liquid(T); rtol=1e-4)
        end
        @test isapprox(S2.T_crit, 1313.0; atol=0.1)
        @test species.get_Psat(S2, 1314.0) >= AGNI.consts.BIGFLOAT
        @test all(diff(S2.sat_T) .> 0)

        # NIST-JANAF table S-012: log10 Kf of S2(g), ideal gas at 1 bar. At 700 K the data
        #    hold Eq. 5, which is 2.3 % below JANAF.
        @test isapprox(psat(700.0), 10^-1.684; rtol=0.03)
        @test isapprox(liquid(800.0), 10^-0.655; rtol=5e-3)
        @test isapprox(liquid(882.117), 1.0; rtol=5e-3)
        @test eq5(882.117) > 1.2     # Eq. 5 alone is 26 % too high

        # NASA Glenn coefficients (McBride et al. 2002) of S2(g) and S(l), evaluated by hand
        for (T, p) in ((717.15, 0.03258), (800.0, 0.2202), (1000.0, 5.388),
                       (1200.0, 40.78), (1313.0, 93.98))
            @test isapprox(liquid(T), p; rtol=0.02)
        end
        @test eq5(1200.0) > 1.9 * 40.78

        # Below the measured pressure of all sulfur gases together: West & Menzies (1929) at
        #    the boiling point, then Rau et al. (1973). Eq. 5 is above it at 1313 K.
        for (T, p) in ((717.76, 1.013), (773.0, 2.08), (1023.0, 25.7),
                       (1273.0, 146.4), (1313.0, 182.1))
            @test 0.0 < liquid(T) < p
        end
        @test eq5(1313.0) > 182.1

        # The data below 717.15 K stay: solid sulfur at 300 K, liquid at 600 K
        @test isapprox(psat(300.0), exp(27.0 - 18500/300); rtol=1e-3)
        @test isapprox(psat(600.0), eq5(600.0); rtol=1e-3)

        # No step in pressure or slope where two parts of the curve meet, nor between these
        #    joints. The slope across a temperature finds a step of 0.1 % in pressure.
        slope(T, h) = (log(psat(T+h)) - log(psat(T-h))) / (1/(T+h) - 1/(T-h))
        for T in [717.15; 718.0:2.0:802.0]
            @test isapprox(slope(T, 1.0), slope(T-3, 2.0); rtol=0.02)
            @test isapprox(slope(T+3, 2.0), slope(T-3, 2.0); rtol=0.02)
        end

        # Data that end a little later than 717.15 K also continue without a step back
        S2.sat_T = [600.0, 700.0, 718.0]; S2.sat_P = [1.0, 2.0, 3.0]
        species.extend_sat_S2!(S2)
        @test S2.sat_T[4] > 718.0
        @test all(diff(S2.sat_T) .> 0)
    end

    # The condensation of S2 fades out over the last 50 K below the critical point, because an
    # abrupt end leaves a layer that cools through 1313 K without a steady state
    @testset "S2_condensation_fades_out_below_the_critical_point" begin
        S2 = species.load_gas("$RES_DIR/thermodynamics/", "S2", false, false)
        psat(T) = species.get_Psat(S2, T) / 1e5
        liquid(T) = species._psat_S2_liquid(T) / 1e5

        # The curve stays the one over liquid sulfur up to 1263 K (67 bar)
        @test isapprox(psat(1262.9), liquid(1262.9); rtol=1e-3)
        @test isapprox(psat(1263.0), 67.0; rtol=5e-3)

        # From there, ln(p) is linear in temperature up to 10000 bar at the critical point
        @test isapprox(psat(1288.0), sqrt(67.0 * 1e4); rtol=5e-3)
        @test isapprox(psat(1313.0), 1e4; rtol=1e-6)
        @test psat(1288.0) > 9 * liquid(1288.0)     # the curve alone gives 80 bar

        # Without a step: at most 11 % in pressure between two points of the curve
        @test all(diff(S2.sat_P[S2.sat_T .> 1200.0]) .< log10(1.11))
        @test all(diff(S2.sat_P[S2.sat_T .> 500.0]) .> 0)

        # A curve that ends below 1263 K does not change
        S2.sat_T = [600.0, 700.0, 717.15]; S2.sat_P = [1.0, 2.0, 3.0]
        species.fade_sat_S2!(S2)
        @test isapprox(S2.sat_P, [1.0, 2.0, 3.0]; rtol=1e-12)
    end

    # The data files of all gases must be as new as the record that `get_data.sh` downloads,
    # because older files have other saturation curves
    @testset "data_files_older_than_the_downloaded_record_are_refused" begin
        thermo = "$RES_DIR/thermodynamics/"
        for formula in ("H2O", "S2", "CO2")
            created = NCDataset(ds -> Int(ds["created"][1]), joinpath(thermo, "$formula.nc"))
            @test created == species.MIN_DATA_VERSION
            @test !species.load_gas(thermo, formula, false, false).fail
        end
    end

    @testset "cp" begin
        t_test  = [10.0,  500.0, 1000.0, 2000.0, 3000.0]     # Tested values of temperature
        v_expt  = [4.975, 35.22, 41.27 , 51.20 , 55.74 ]     # Expected values of cp [J mol-1 K-1]
        v_obs   = zero(t_test)
        test_pass = true
        for i in 1:5
            v_obs[i] = species.get_Cp(ideal_H2O, t_test[i]) * ideal_H2O.mmw # get value and convert units
            test_pass &= isapprox(v_expt[i], v_obs[i]; rtol=1e-3)
        end
        if !test_pass
            @error "Expected values = $(v_expt) J mol-1 K-1\n Modelled values = $(v_obs) J mol-1 K-1"
        end
        @test test_pass
    end

    # -------------
    # Test ideal gas equation of state
    # -------------
    @testset "ideal_EOS" begin
        t_test = [200.0,  300.0, 500.0,   1273.0,  3200.0] # Tested values of temperature [K]
        p_test = [1e0,    1e3,   1e5,     1e7,     1e8]    # Tested values of pressure [Pa]
        v_expt = [1.0833532e-5, 7.2223549e-3, 4.33341295e-1, 1.7020475e1, 6.7709577e1]  # Expected rho [kg m-3]
        v_obs  = zero(p_test)
        test_pass = true
        for i in 1:5
            v_obs[i] = density.calc_rho_gas(t_test[i], p_test[i], ideal_H2O)
            test_pass &= isapprox(v_expt[i], v_obs[i]; rtol=1e-3, atol=1e-12)
        end

        if !test_pass
            @error "Expected values = $(v_expt) kg m-3\n Modelled values = $(v_obs) kg m-3"
        end
        @test test_pass
    end

    # Below 100 Pa the ideal gas law applies even on the condensed side of the phase boundary.
    @testset "density_is_ideal_below_100_pa" begin
        for formula in ("H2", "H2O", "CO2", "N2")
            gas = species.load_gas("$RES_DIR/thermodynamics/", formula, true, true)
            @test !gas.fail && gas.eos != species.EOS_IDEAL
            for t in (200.0, 250.0, 1000.0, 3000.0), p in (1e-5, 1.0, 50.0, prevfloat(100.0)), m in 1:4
                rho = density.calc_rho_gas(t, p, gas; phs_method=m)
                @test isapprox(rho * AGNI.consts.R_gas * t / gas.mmw, p; rtol=1e-12)
            end
            # At 1000 K all four gases are vapours across the pressure interval.
            for p in (100.0, nextfloat(100.0), 1e3, 1e5)
                @test density.calc_rho_gas(1000.0, p, gas) === 10.0 ^ gas.eos_I(1000.0, log10(p))
            end
            # The tables are flat below 1 Pa, so a lookup at 1e-5 Pa misses the ideal density.
            @test !isapprox(10.0 ^ gas.eos_I(1000.0, -5.0),
                            density._rho_ideal(1000.0, 1e-5, gas.mmw); rtol=0.01)
        end
    end

    # Records of the tables, as quoted in the documentation. Dissociation can lower the density
    # by 50% (H2) or 66.7% (H2O) at most, so the hydrogen value at 3000 K is a table error.
    @testset "density_drop_at_100_pa_in_hot_gas" begin
        for (formula, t, drop) in (("H2", 2000.0, 0.027), ("H2", 3000.0, 0.698),
                                   ("H2O", 2000.0, 0.036), ("H2O", 3000.0, 0.657))
            gas = species.load_gas("$RES_DIR/thermodynamics/", formula, true, true)
            below = density.calc_rho_gas(t, prevfloat(100.0), gas)
            @test isapprox(1.0 - density.calc_rho_gas(t, 100.0, gas) / below, drop; atol=5e-4)
        end
    end

    @testset "phase_method_sets_density_near_saturation" begin
        water = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        # At 250 K the shifted pressure lies inside the table and below 50 Pa.
        log10prs_s = water.sat_I(250.0) - density.PHS_DLOGP_DEFAULT
        @test water.log10prs_min < log10prs_s < log10(50.0)
        log10rho_s = water.eos_I(250.0, log10prs_s)
        for p in (100.0, nextfloat(100.0))
            ideal = p * water.mmw / (250.0 * AGNI.consts.R_gas)
            scaled = 10.0 ^ (log10rho_s + log10(p) - log10prs_s)
            @test !isapprox(scaled, ideal; rtol=1e-4)
            @test density.calc_rho_gas(250.0, p, water; phs_method=1) === 10.0 ^ water.eos_I(250.0, log10(p))
            @test density.calc_rho_gas(250.0, p, water; phs_method=2) === ideal
            @test density.calc_rho_gas(250.0, p, water; phs_method=3) === 10.0 ^ log10rho_s
            @test density.calc_rho_gas(250.0, p, water) === scaled
        end
        @test_throws ErrorException density.calc_rho_gas(250.0, 100.0, water; phs_method=99)

        # The scaled density of cold, compressed CO2 exceeds that of the condensate, which caps it.
        co2 = species.load_gas("$RES_DIR/thermodynamics/", "CO2", true, true)
        log10prs_s = co2.sat_I(118.0) - density.PHS_DLOGP_DEFAULT
        condensate = 10.0 ^ co2.eos_I(118.0, 8.0)
        @test 10.0 ^ (co2.eos_I(118.0, log10prs_s) + 8.0 - log10prs_s) > 4.0 * condensate
        @test density.calc_rho_gas(118.0, 1e8, co2) === condensate
    end

    # -------------
    # Test AQUA equation of state (phs_method=2)
    # This method switches to ideal gas in the condensed region
    # -------------
    @testset "AQUA_EOS_PHSMETHOD2" begin
        aqua_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        t_test = [100.0,  200.0, 500.0,   1273.0,  4000.0] # Tested values of temperature [K]
        p_test = [1e2,    1e3,   1e5,     1e7,     1e8]    # Tested values of pressure [Pa]
        v_expt = [0.0021667064761346432, 0.010833532380673217, 0.43521435354778626, 17.02216182825162, 51.22864662875654]
        v_obs  = zero(p_test)
        test_pass = true
        for i in 1:5
            v_obs[i] = density.calc_rho_gas(t_test[i], p_test[i], aqua_H2O; phs_method=2)
            test_pass &= isapprox(v_expt[i], v_obs[i]; rtol=1e-3)
        end

        if !test_pass
            @error "Expected values = $(v_expt) kg m-3\n Modelled values = $(v_obs) kg m-3"
        end
        @test test_pass
    end


    # -------------
    # Test AQUA equation of state (phs_method=3)
    # This method uses a shifted log10pressure to evaluate the density
    # -------------
    @testset "AQUA_EOS_PHSMETHOD3" begin
        aqua_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        t_test = [200.0,  300.0, 500.0,   1273.0,  3200.0] # Tested values of temperature [K]
        p_test = [1e2,    1e3,   1e5,     1e7,     1e8]    # Tested values of pressure [Pa]
        v_expt = [926.1211619878637, 0.007227415287350509, 0.43521435354778626, 17.02216182825162, 66.82013418840567]
        v_obs  = zero(p_test)
        test_pass = true
        for i in 1:5
            v_obs[i] = density.calc_rho_gas(t_test[i], p_test[i], aqua_H2O; phs_method=3)
            test_pass &= isapprox(v_expt[i], v_obs[i]; rtol=1e-3)
        end

        if !test_pass
            @error "Expected values = $(v_expt) kg m-3\n Modelled values = $(v_obs) kg m-3"
        end
        @test test_pass
    end

    # -------------
    # Test AQUA equation of state (phs_method=4)
    # This method uses a scaled density relative to some shifted-pressure evaluation.
    # -------------
    @testset "AQUA_EOS_PHSMETHOD4" begin
        aqua_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        t_test = [200.0,  300.0, 500.0,   1273.0,  3200.0] # Tested values of temperature [K]
        p_test = [1e2,    1e3,   1e5,     1e7,     1e8]    # Tested values of pressure [Pa]

        # index 1 (200 K, 100 Pa) is below the table floor once shifted by phs_dlogp, so
        # the correct value is the analytic ideal-gas density, not a table lookup
        v_expt = [density._rho_ideal(200.0, 1e2, aqua_H2O.mmw),
                    0.007227415287350509, 0.43521435354778626, 17.02216182825162, 66.82013418840567]
        v_obs  = zero(p_test)
        test_pass = true
        for i in 1:5
            v_obs[i] = density.calc_rho_gas(t_test[i], p_test[i], aqua_H2O; phs_method=4)
            test_pass &= isapprox(v_expt[i], v_obs[i]; rtol=1e-3)
        end

        if !test_pass
            @error "Expected values = $(v_expt) kg m-3\n Modelled values = $(v_obs) kg m-3"
        end
        @test test_pass

        # test that a broken fallback returns the ice density of ~926 kg/m3
        # at this point instead of the ~1e-3 ideal-gas value
        wrong_condensed_fallback = 926.1211619878637
        @test !isapprox(v_obs[1], wrong_condensed_fallback; rtol=1e-3)
    end


    # -------------
    # Test VdW equation of state
    # -------------
    @testset "vdw_EOS" begin
        vdw_CO2::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "CO2", true, true)
        t_test = [200.0,  300.0, 500.0,   1273.0,  3200.0] # Tested values of temperature [K]
        p_test = [1e2,    1e3,   1e5,     1e7,     1e8]    # Tested values of pressure [Pa]
        v_expt = [0.0026465611105756623, 0.017644297244863345, 1.0597595155879878, 41.19090754552491, 147.5212980424141]
        v_obs  = zero(p_test)
        test_pass = true
        for i in 1:5
            v_obs[i] = density.calc_rho_gas(t_test[i], p_test[i], vdw_CO2)
            test_pass &= isapprox(v_expt[i], v_obs[i]; rtol=1e-3)
        end
        if !test_pass
            @error "Expected values = $(v_expt) kg m-3\n Modelled values = $(v_obs) kg m-3"
        end
        @test test_pass
    end


    # -------------
    # Test that the place of a value in the axis of a data table is that of a bisection
    # -------------
    @testset "axis_of_a_table_finds_the_place_of_bisection" begin
        order = Base.Order.Forward
        even = collect(100.5:0.1:5000.0); cut = [collect(0.5:0.1:647.0); 647.096]
        log_step = [0.0; exp.(range(-5.0, 9.0; length=300))]
        for knots in (even, cut, log_step, [0.0, 1e90], [1.0, 1.0 + eps()], [5.0])
            mid = (knots[1:end-1] .+ knots[2:end]) ./ 2
            axis = species.Axis_t(knots)
            values = [knots; prevfloat.(knots); nextfloat.(knots); mid; -Inf; -1e300; 1e300; Inf; NaN]
            place(a) = [searchsortedfirst(a, x, order) for x in values]
            @test place(axis) == place(knots)
            @test all(in.(species._place.(Ref(axis), values), zip(zeros(Int64, length(values)), place(knots))))
            knots in (even, cut) && @test all(species._place.(Ref(axis), [knots[2:end]; mid]) .> 1)
        end

        gas = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        for itp in (gas.eos_I, gas.sat_I, gas.lat_I, gas.cap_I)
            axes_ = parent(itp).knots
            @test all(axis isa species.Axis_t for axis in axes_)
            plain = species.extrapolate(species.interpolate(map(a -> a.knots, axes_), parent(itp).coefs,
                                                            species.Gridded(species.Linear())), species.Flat())
            points = [[a.knots[1] - 1.0; a.knots[1:97:end]; range(a.knots[1], a.knots[end]; length=61); a.knots[end] + 1.0]
                        for a in axes_]
            @test all(itp(x...) === plain(x...) for x in Iterators.product(points...))
        end
    end


    # -------------
    # Helium: the table is used only on request, and replaces the Van der Waals limit of 168 kg/m3
    # -------------
    @testset "helium_table_replaces_vdw_only_on_request" begin
        thermo = "$RES_DIR/thermodynamics/"
        load(dir; gas="He", real_gas=true, kwargs...) = species.load_gas(dir, gas, true, real_gas; check_integrity=false, kwargs...)
        vdw = load(thermo)
        @test vdw.eos == species.EOS_VDW
        @test density.calc_rho_gas(2000.0, 1e11, vdw) < vdw.mmw / 2.38e-5     # molar mass over b of He [m3 mol-1]

        # Other gases ignore the setting
        n2 = load(thermo; gas="N2", helium_table=true)
        @test !n2.fail && n2.eos == species.EOS_VDW

        mktempdir() do dir
            path = joinpath(dir, "He.nc")
            # Another density must not replace the table silently: no file, then a file without a table
            with_logger(MinLevelLogger(current_logger(), Test.Logging.Error+1)) do
                @test load(dir; helium_table=true).fail
                @test !load(dir).fail
                NCDataset(path, "c") do ds
                    defVar(ds, "created", species.MIN_DATA_VERSION, ())
                    defVar(ds, "mmw", vdw.mmw, ())
                    defVar(ds, "JANAF", "He", ())
                end
                @test load(dir; helium_table=true).fail
                @test !load(dir).fail
            end

            # 4 nodes of Chabrier et al. (2019) at 1995 and 2239 K, 1e9 and 1e10 Pa [log10 kg m-3],
            # and a Van der Waals table of 100 kg m-3
            NCDataset(path, "a") do ds
                defVar(ds, "cms19_T", 10.0 .^ [3.3, 3.35], ("cms19_T",))
                defVar(ds, "cms19_P", [9.0, 10.0], ("cms19_P",))
                defVar(ds, "cms19_rho", [2.212072 2.797977; 2.180734 2.786829], ("cms19_T", "cms19_P"))
                defVar(ds, "vdw_T", 10.0 .^ [3.3, 3.35], ("vdw_T",))
                defVar(ds, "vdw_P", [9.0, 10.0], ("vdw_P",))
                defVar(ds, "vdw_rho", fill(2.0, 2, 2), ("vdw_T", "vdw_P"))
            end
            for off in (load(dir), load(dir; helium_table=false))
                @test off.eos == species.EOS_VDW
                @test isapprox(density.calc_rho_gas(2000.0, 1e10, off), 100.0; rtol=1e-12)
            end
            ideal = load(dir; real_gas=false, helium_table=true)
            @test !ideal.fail && ideal.eos == species.EOS_IDEAL

            gas = load(dir; helium_table=true)
            @test !gas.fail && gas.eos == species.EOS_CMS19
            # Linear in T and log10 P on log10 density, worked by hand: at a node of P, and between all nodes
            rho = density.calc_rho_gas(2000.0, 1e10, gas)
            @test isapprox(rho, 627.71; rtol=1e-4)
            @test isapprox(density.calc_rho_gas(2120.0, 3e9, gas), 302.3; rtol=1e-3)
            # A table on (P, T) in place of (T, P) is refused
            NCDataset(joinpath(mkpath(joinpath(dir, "swapped")), "He.nc"), "c") do ds
                defVar(ds, "created", species.MIN_DATA_VERSION, ())
                defVar(ds, "mmw", vdw.mmw, ())
                defVar(ds, "JANAF", "He", ())
                defVar(ds, "cms19_T", [100.0, 5000.0], ("cms19_T",))
                defVar(ds, "cms19_P", [0.0, 6.0, 11.0], ("cms19_P",))
                defVar(ds, "cms19_rho", zeros(3, 2), ("cms19_P", "cms19_T"))
            end
            with_logger(MinLevelLogger(current_logger(), Test.Logging.Error+1)) do
                @test load(joinpath(dir, "swapped"); helium_table=true).fail
            end
            # Density falls with temperature, and is 4 times the Van der Waals value at 1e10 Pa
            @test density.calc_rho_gas(2200.0, 1e10, gas) < rho
            @test rho > 3.9 * density.calc_rho_gas(2000.0, 1e10, vdw)
        end
    end


    # -------------
    # Test that calc_rho_gas's vapour/condensed branch test uses the evaluation
    # pressure (total pressure, under Amagat's law) rather than a species' partial
    # pressure.
    # -------------
    @testset "calc_rho_gas_branch_test_uses_total_not_partial_pressure" begin
        aqua_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        tmp::Float64 = 540.0
        vmr_h2o::Float64 = 0.3
        phs_dlogp::Float64 = 0.3

        # column equals exactly at H2O's own saturation pressure (total pressure),
        # but H2O's partial pressure (vmr_h2o * prs) is only 30% of that
        prs_total::Float64 = 10.0 ^ aqua_H2O.sat_I(tmp)

        # branch test evaluated at the total (evaluation) pressure: correctly
        # identifies this point as needing phase-boundary handling
        @test species.is_vapour(aqua_H2O, tmp, prs_total; phs_εlogp=-phs_dlogp) == false

        # branch test evaluated at the partial pressure: misclassifies this point as
        # vapour, since the partial pressure is sub-saturated relative to phs_dlogp
        @test species.is_vapour(aqua_H2O, tmp, prs_total*vmr_h2o; phs_εlogp=-phs_dlogp) == true

        # calc_rho_gas (fixed) must use the total-pressure branch test, and so must
        # NOT reduce to the naive evaluation at this point
        rho_fixed::Float64 = density.calc_rho_gas(tmp, prs_total, aqua_H2O;
                                                    phs_method=4, phs_dlogp=phs_dlogp)
        naive_eval::Float64 = 10.0 ^ aqua_H2O.eos_I(tmp, log10(prs_total))
        @test isfinite(rho_fixed) && rho_fixed > 0.0
        @test isapprox(rho_fixed, 23.095477724934334; rtol=1e-3)

        # naive evaluation at p=psat inflates the density by roughly an order of
        # magnitude relative phase-boundary-aware evaluation
        @test naive_eval > 5.0 * rho_fixed
    end


    # -------------
    # Test that calc_rho_mix's ngas==1 fast path forwards phs_dlogp through to
    # calc_rho_gas, rather than always using PHS_DLOGP_DEFAULT regardless of the
    # caller's choice.
    # -------------
    @testset "calc_rho_mix_single_gas_forwards_phs_dlogp" begin
        aqua_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        tmp::Float64 = 270.0
        prs::Float64 = 1e5

        # calc_rho_mix with a single gas must delegate exactly to calc_rho_gas with
        # the same (non-default) phs_dlogp value
        rho_mix_dlogp01 = density.calc_rho_mix([aqua_H2O], [1.0], tmp, prs, aqua_H2O.mmw;
                                                    phs_method=4, phs_dlogp=0.1)
        rho_gas_dlogp01 = density.calc_rho_gas(tmp, prs, aqua_H2O; phs_method=4, phs_dlogp=0.1)
        @test isapprox(rho_mix_dlogp01, rho_gas_dlogp01; rtol=1e-10)

        # if phs_dlogp were silently ignored, the two values below would match instead
        rho_gas_default_dlogp = density.calc_rho_gas(tmp, prs, aqua_H2O;
                                                        phs_method=4, phs_dlogp=density.PHS_DLOGP_DEFAULT)
        @test !isapprox(rho_mix_dlogp01, rho_gas_default_dlogp; rtol=1e-6)
    end


    # -------------
    # Check Amagat's law for water and hydrogen at the total pressure of the mixture.
    # -------------
    @testset "calc_rho_mix_amagat_law_holds_across_phs_methods" begin
        aqua_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        cms19_H2::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2",  true, true)
        tmp::Float64 = 270.0
        prs::Float64 = 1e5
        vmr::Array{Float64,1} = [0.7, 0.3]
        mmw::Float64 = vmr[1]*aqua_H2O.mmw + vmr[2]*cms19_H2.mmw
        mmr_h2o::Float64 = vmr[1]*aqua_H2O.mmw/mmw
        mmr_h2::Float64  = vmr[2]*cms19_H2.mmw/mmw

        for m in 1:4
            rho_mix = density.calc_rho_mix([aqua_H2O, cms19_H2], vmr, tmp, prs, mmw;
                                                phs_method=m, phs_dlogp=0.1)
            rho_h2o = density.calc_rho_gas(tmp, prs, aqua_H2O; phs_method=m, phs_dlogp=0.1)
            rho_h2  = density.calc_rho_gas(tmp, prs, cms19_H2; phs_method=m, phs_dlogp=0.1)

            # Amagat's law: 1/rho_mix = sum(mmr_i / rho_i); check this independently
            # of the internals of calc_rho_mix, using each component's own density
            rho_amagat = 1.0 / (mmr_h2o/rho_h2o + mmr_h2/rho_h2)
            @test isfinite(rho_mix) && rho_mix > 0.0
            @test isapprox(rho_mix, rho_amagat; rtol=1e-9)
        end

        # Both partial pressures are below 100 Pa, but the total pressure is 120 Pa.
        rho_h2o = 10.0 ^ aqua_H2O.eos_I(2500.0, log10(120.0))
        rho_h2 = 10.0 ^ cms19_H2.eos_I(2500.0, log10(120.0))
        tabulated = 1.0 / (mmr_h2o/rho_h2o + mmr_h2/rho_h2)
        @test !isapprox(tabulated, 120.0 * mmw / (AGNI.consts.R_gas * 2500.0); rtol=0.1)
        @test density.calc_rho_mix([aqua_H2O, cms19_H2], vmr, 2500.0, 120.0, mmw) === tabulated

        prs_lo = 1.0
        rho_ideal_mix = prs_lo * mmw / (AGNI.consts.R_gas * tmp)
        for m in 1:4
            rho = density.calc_rho_mix([aqua_H2O, cms19_H2], vmr, tmp, prs_lo, mmw; phs_method=m)
            @test isapprox(rho, rho_ideal_mix; rtol=1e-12)
        end
    end


    # -------------
    # Test mixing ratios
    # -------------
    @testset "mixing_ratios" begin
        tmp_surf        = 200.0     # Surface temperature [kelvin]
        toa_heating     = 10000.00  # Instellation flux [W m-2]
        p_surf          = 1.0       # bar
        p_top           = 1e-8
        theta           = 65.0
        gravity         = 10.0
        nlev_centre     = 100
        radius          = 1.0e7    # metres
        mf_dict         = Dict([
                                ("H2O" , 0.5),
                                ("CO2" , 0.2),
                                ("N2"  , 0.1),
                                ("H2"  , 0.2)
                                ])
        spfile_name   ="$RES_DIR/spectral_files/Proudspire/64/Proudspire.sf"

        # Setup atmosphere
        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                                spfile_name,
                                toa_heating, 1.0, 0.0, theta,
                                tmp_surf,
                                gravity, radius,
                                nlev_centre, p_surf, p_top,
                                mf_dict, ""
                        )
        atmosphere.allocate!(atmos,"")

        dct_e::Dict{String, Float64} = mf_dict
        dct_o::Dict{String, Float64} = Dict()
        test_pass = true
        for k in keys(dct_e)
            dct_o[k] = atmos.gas_vmr[k][20]
            test_pass &= isapprox(dct_e[k], dct_o[k]; atol=1e-6)
        end

        if !test_pass
            @error "Expected values = $(dct_e)\n Modelled values = $(dct_o)"
        end
        atmosphere.deallocate!(atmos)
        @test test_pass
    end


    # -------------
    # Test saturation pressure lookup
    # At the boiling point of water (373.15 K) Psat should be ~1 atm = 101325 Pa
    # -------------
    @testset "Psat" begin
        gas_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, false)
        T_boil  = 373.15  # [K]
        Psat_e  = 101325.0  # expected ~1 atm [Pa]
        Psat_o  = species.get_Psat(gas_H2O, T_boil)
        @test isfinite(Psat_o)
        @test Psat_o > 0.0
        @test isapprox(Psat_o, Psat_e; rtol=0.05)
    end


    # -------------
    # Test latent heat lookup
    # At the boiling point of water (373.15 K) Lv ≈ 2.256e6 J/kg
    # -------------
    @testset "Lv" begin
        gas_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, false)
        T_boil  = 373.15   # [K]
        Lv_e    = 2.256e6  # expected latent heat [J/kg]
        Lv_o    = species.get_Lv(gas_H2O, T_boil)
        @test isfinite(Lv_o)
        @test Lv_o > 0.0
        @test isapprox(Lv_o, Lv_e; rtol=0.05)
    end


    # -------------
    # Test thermal conductivity (kinetic theory estimate)
    # Must be positive and in a physically reasonable range for water vapour
    # -------------
    @testset "Kc" begin
        gas_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, false)
        t_test  = [200.0, 500.0, 1000.0]  # [K]
        for t in t_test
            Kc = species.get_Kc(gas_H2O, t)
            @test isfinite(Kc) && Kc > 0.0
        end
        # conductivity must increase with temperature (∝ sqrt(T))
        @test species.get_Kc(gas_H2O, 500.0) > species.get_Kc(gas_H2O, 200.0)
    end


    # -------------
    # Test the H2O demixing-temperature fit (_Tdemix_H2O).
    # This is a pure analytic formula from Appendix A of the cited paper.
    # -------------
    @testset "Tdemix_H2O_fit_is_symmetric_about_peak_composition" begin
        d::Float64 = 0.4498  # peak molar fraction (Table A1 coefficient)
        for p in [1e7, 1e8, 5e8, 1e9]  # Pa, spanning ~0.1-10 kbar
            t_peak::Float64  = species._Tdemix_H2O(p, d)
            t_left::Float64  = species._Tdemix_H2O(p, d - 0.05)
            t_right::Float64 = species._Tdemix_H2O(p, d + 0.05)

            # exact symmetry of the Lorentzian term about x=d
            @test isapprox(t_left, t_right; rtol=1e-12)

            # the fit's Lorentzian term peaks at x=d for these (physically positive)
            # coefficients, so the demixing temperature there exceeds nearby values
            @test t_peak > t_left
        end

        # away from the peak the demixing temperature is substantially lower than peak
        t_peak_1e8::Float64 = species._Tdemix_H2O(1e8, d)
        t_far_1e8::Float64  = species._Tdemix_H2O(1e8, 0.05)
        @test !isapprox(t_peak_1e8, t_far_1e8; rtol=0.1)
        @test t_far_1e8 < t_peak_1e8

        # edge case: x at the boundaries of its physical domain (pure H2 / pure H2O)
        @test isfinite(species._Tdemix_H2O(1e8, 0.0))
        @test isfinite(species._Tdemix_H2O(1e8, 1.0))
    end


    # -------------
    # Test that the demixing temperature increases with pressure at fixed
    # composition, consistent with immiscibility being enhanced at higher pressure.
    # -------------
    @testset "Tdemix_H2O_fit_increases_with_pressure_at_fixed_composition" begin
        d::Float64 = 0.4498
        p_test::Array{Float64,1} = [1e7, 1e8, 5e8, 1e9]  # Pa
        t_test::Array{Float64,1} = [species._Tdemix_H2O(p, d) for p in p_test]
        @test all(isfinite.(t_test))
        # strictly increasing (not just non-decreasing) across this pressure range
        @test all(diff(t_test) .> 0.0)
    end


    # -------------
    # Test get_Tdemix, the gas-aware wrapper that dispatches to a species-specific
    # demixing fit (only implemented for H2O; other species have no known fit).
    # -------------
    @testset "get_Tdemix_dispatches_by_species" begin
        gas_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, false)
        gas_CO2::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "CO2", true, false)
        prs::Float64 = 1e8
        x::Float64   = 0.4

        # H2O uses the fitted demixing curve directly
        @test isapprox(species.get_Tdemix(gas_H2O, prs, x), species._Tdemix_H2O(prs, x); rtol=1e-12)

        # species without a demixing return a value far below any physical
        # temperature, so that "atmos.tmp < get_Tdemix(...)" never triggers
        tdemix_co2::Float64 = species.get_Tdemix(gas_CO2, prs, x)
        @test isapprox(tdemix_co2, -1.0 * AGNI.consts.BIGFLOAT; rtol=1e-12)
        @test tdemix_co2 < -1.0e5
    end


    # -------------
    # Test is_vapour
    # Ideal gas is always in the vapour phase (no real-gas condensation)
    # -------------
    @testset "is_vapour" begin
        gas_Ne::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "Ne", true, false)
        # ideal / no-sat stub is always vapour
        @test species.is_vapour(gas_Ne, 300.0, 1e5)
        @test species.is_vapour(gas_Ne, 100.0, 1e8)
    end


    # -------------
    # Test is_vapour()'s phs_εlogp offset against real AQUA saturation curve.
    # With phs_εlogp=-phs_dlogp, the switch away from "vapour" occurs phs_dlogp
    # below the true saturation pressure (not at psat itself).
    # -------------
    @testset "is_vapour_switch_boundary_is_offset_below_saturation_curve" begin
        gas_H2O::species.Gas_t = species.load_gas("$RES_DIR/thermodynamics/", "H2O", true, true)
        T_boil::Float64 = 373.15
        phs_dlogp::Float64 = 0.3
        psat::Float64 = 10.0 ^ gas_H2O.sat_I(T_boil)

        # default (near-zero) tolerance: switch essentially at psat itself
        @test species.is_vapour(gas_H2O, T_boil, psat*0.999)
        @test !species.is_vapour(gas_H2O, T_boil, psat*1.001)

        # with phs_dlogp=0.3, the switch is shifted to 0.3 dex below psat: still
        # vapour comfortably inside that band, no longer vapour once inside it
        @test species.is_vapour(gas_H2O, T_boil, psat*10.0^(-0.35); phs_εlogp=-phs_dlogp)
        @test !species.is_vapour(gas_H2O, T_boil, psat*10.0^(-0.25); phs_εlogp=-phs_dlogp)

        # pressures above psat are never classified as vapour, regardless of offset
        @test !species.is_vapour(gas_H2O, T_boil, psat*1.5; phs_εlogp=-phs_dlogp)
    end


    # -------------
    # Test _pretty_colour
    # Known gases return their lookup colour; unknown gases mix their element colours
    # -------------
    @testset "pretty_colour" begin
        # known lookup entry
        @test style.pretty_colour("CO2") == lookup_colour["CO2"]

        # rock-vapour oxides have their own entries, so they are not mixed from Si + O
        # (mixing gives "#b6ff7f" for SiO, a near-green shared with every other oxide)
        @test style.pretty_colour("SiO") == lookup_colour["SiO"]
        @test lookup_colour["SiO"] != "#b6ff7f"
        @test style.pretty_colour("O2") != lookup_colour["O"]

        # unknown molecule: AlO is not in the table, so mix Al (255,119,17) + O (0,204,0)
        # = (255,323,17), scaled by max=323 -> (201,255,13); hand-computed, not from the code
        col_alo = style.pretty_colour("AlO")
        @test length(col_alo) == 7
        @test col_alo[1] == '#'
        @test col_alo == "#c9ff0d"
        # discrimination: returning the first element's colour unmixed would differ
        @test col_alo != lookup_colour["Al"]

        # edge case: very bright mix (sum > 705) is darkened away from white
        # K2 = 2*(187,187,238) = (374,374,476); m = 476*255/235 -> max channel 235 = "eb"
        @test style.pretty_colour("K2") == "#b8b8eb"
    end


    # -------------
    # Test count_atoms with various formulas
    # -------------
    @testset "count_atoms_extended" begin
        # Simple molecules
        @test formulae.count_atoms("O2") == Dict("O" => 2)
        @test formulae.count_atoms("N2") == Dict("N" => 2)

        # Molecules with parentheses/brackets (should be skipped by parser)
        atoms_nh3 = formulae.count_atoms("NH3")
        @test atoms_nh3["N"] == 1
        @test atoms_nh3["H"] == 3

        # Two-letter element names
        atoms_ch4 = formulae.count_atoms("CH4")
        @test atoms_ch4["C"] == 1
        @test atoms_ch4["H"] == 4

        # Complex molecule
        atoms_h2so4 = formulae.count_atoms("H2SO4")
        @test atoms_h2so4["H"] == 2
        @test atoms_h2so4["S"] == 1
        @test atoms_h2so4["O"] == 4

        # Multi-digit stoichiometry
        atoms_glucose = formulae.count_atoms("C6H12O6")
        @test atoms_glucose == Dict("C" => 6, "H" => 12, "O" => 6)

        atoms_sucrose = formulae.count_atoms("C12H22O11")
        @test atoms_sucrose == Dict("C" => 12, "H" => 22, "O" => 11)

        atoms_c60 = formulae.count_atoms("C60")
        @test atoms_c60 == Dict("C" => 60)
    end


    # -------------
    # Test same_atoms function
    # -------------
    @testset "same_atoms" begin
        @test formulae.same_atoms(Dict("H"=>2, "O"=>1), Dict("O"=>1, "H"=>2)) == true
        @test formulae.same_atoms(Dict("C"=>1, "O"=>2), Dict("C"=>1, "O"=>2)) == true
        @test formulae.same_atoms(Dict("H"=>2, "O"=>1), Dict("H"=>2, "O"=>2)) == false
        @test formulae.same_atoms(Dict("H"=>2), Dict("H"=>2, "O"=>1)) == false
    end


    # -------------
    # Test _get_mmw for various molecules
    # -------------
    @testset "get_mmw" begin
        # Test known molecules
        @test isapprox(formulae.get_mmw("H2O"), lookup_mmw["H2O"]; rtol=1e-12)
        @test isapprox(formulae.get_mmw("CO2"), lookup_mmw["CO2"]; rtol=1e-12)
        @test isapprox(formulae.get_mmw("N2"), lookup_mmw["N2"]; rtol=1e-12)

        # Test that MMW is positive
        @test formulae.get_mmw("CH4") > 0.0
        @test formulae.get_mmw("O2") > 0.0
    end


    # -------------
    # Test _pretty_name generates subscripted text
    # -------------
    @testset "pretty_name" begin
        # Function replaces digits with unicode subscripts
        pn_h2o = style.pretty_name("H2O")
        @test pn_h2o != "H2O"  # should be different due to subscript
        @test !occursin("2", pn_h2o)  # regular '2' should be gone

        pn_co2 = style.pretty_name("CO2")
        @test pn_co2 != "CO2"
        @test !occursin("2", pn_co2)

        # Molecule without numbers stays same (except unicode conversion)
        pn_o = style.pretty_name("O")
        @test length(pn_o) >= 1
    end


    # -------------
    # Test error handling in load_gas for unsupported elements
    # -------------
    @testset "load_gas_unsupported_element" begin
        # Try to load a gas with an unsupported element (should error)
        # suppress error output for cleaner test logs
        with_logger(MinLevelLogger(current_logger(), Test.Logging.Error+1)) do
            gas = species.load_gas("$RES_DIR/thermodynamics/", "Xz2", true, false)
            @test gas.fail == true
        end
    end


    # -------------
    # Test load_gas's handling of malformed thermodynamic data files.
    # Each scenario writes a minimal synthetic NetCDF file to a scratch directory.
    # -------------
    @testset "load_gas_rejects_malformed_data_files" begin
        scratch_dir::String = mktempdir()

        # -- corrupted file: the companion .chk hash does not match the file --
        @testset "corrupt_checksum" begin
            formula = "H2O"
            fpath = joinpath(scratch_dir, "$formula.nc")
            write(fpath, "this is not a real netcdf file")
            write(fpath * ".chk", "0"^64)  # deliberately wrong hash

            species.ENABLE_CHECKSUM = true
            local gas::species.Gas_t
            with_logger(MinLevelLogger(current_logger(), Test.Logging.Error+1)) do
                gas = species.load_gas(scratch_dir, formula, true, false; check_integrity=true)
            end
            @test gas.fail == true
            @test gas.eos == species.EOS_IDEAL

            rm(fpath); rm(fpath * ".chk")
        end

        # -- missing creation date --
        @testset "missing_creation_date" begin
            formula = "H2O"
            fpath = joinpath(scratch_dir, "$formula.nc")
            NCDataset(fpath, "c") do ds
                defVar(ds, "mmw", 0.018, ())
            end

            local gas::species.Gas_t
            with_logger(MinLevelLogger(current_logger(), Test.Logging.Error+1)) do
                gas = species.load_gas(scratch_dir, formula, true, false; check_integrity=false)
            end
            @test gas.fail == true
            @test gas.eos == species.EOS_IDEAL

            rm(fpath)
        end

        # -- outdated creation date --
        @testset "outdated_creation_date" begin
            formula = "H2O"
            fpath = joinpath(scratch_dir, "$formula.nc")
            created_fixture::Int64 = species.MIN_DATA_VERSION - 1  # one too old
            NCDataset(fpath, "c") do ds
                defVar(ds, "created", created_fixture, ())
                defVar(ds, "mmw", 0.018, ())
            end

            # sanity check on the fixture itself: it must actually be outdated
            @test created_fixture < species.MIN_DATA_VERSION

            logs, gas = Test.collect_test_logs() do
                species.load_gas(scratch_dir, formula, true, false; check_integrity=false)
            end
            @test gas.fail == true
            @test gas.eos == species.EOS_IDEAL

            # The warning names the file and the command that updates it
            warning = only(l.message for l in logs if l.level == Test.Logging.Warn)
            @test occursin(fpath, warning)
            @test occursin("get_data.sh thermodynamics", warning)

            rm(fpath)
        end

        # -- EOS pressure axis not strictly ascending --
        @testset "eos_pressure_axis_not_ascending" begin
            formula = "CO2"
            fpath = joinpath(scratch_dir, "$formula.nc")
            NCDataset(fpath, "c") do ds
                defVar(ds, "created", species.MIN_DATA_VERSION, ())
                defVar(ds, "mmw", 0.044, ())
                defVar(ds, "JANAF", "CO2", ())
                defDim(ds, "vdw_T", 2)
                defDim(ds, "vdw_P", 3)
                defVar(ds, "vdw_T", [100.0, 200.0], ("vdw_T",))
                defVar(ds, "vdw_P", [10.0, 5.0, 20.0], ("vdw_P",))  # not ascending
                defVar(ds, "vdw_rho", zeros(2,3), ("vdw_T","vdw_P"))
            end

            local gas::species.Gas_t
            with_logger(MinLevelLogger(current_logger(), Test.Logging.Error+1)) do
                gas = species.load_gas(scratch_dir, formula, true, true; check_integrity=false)
            end
            @test gas.fail == true
            @test isapprox(gas.mmw, 0.044; rtol=1e-12)

            rm(fpath)
        end

        # -- EOS temperature axis not strictly ascending --
        @testset "eos_temperature_axis_not_ascending" begin
            formula = "CO2"
            fpath = joinpath(scratch_dir, "$formula.nc")
            NCDataset(fpath, "c") do ds
                defVar(ds, "created", species.MIN_DATA_VERSION, ())
                defVar(ds, "mmw", 0.044, ())
                defVar(ds, "JANAF", "CO2", ())
                defDim(ds, "vdw_T", 2)
                defDim(ds, "vdw_P", 3)
                defVar(ds, "vdw_T", [200.0, 100.0], ("vdw_T",))  # not ascending
                defVar(ds, "vdw_P", [10.0, 15.0, 20.0], ("vdw_P",))
                defVar(ds, "vdw_rho", zeros(2,3), ("vdw_T","vdw_P"))
            end

            local gas::species.Gas_t
            with_logger(MinLevelLogger(current_logger(), Test.Logging.Error+1)) do
                gas = species.load_gas(scratch_dir, formula, true, true; check_integrity=false)
            end
            @test gas.fail == true
            @test isapprox(gas.mmw, 0.044; rtol=1e-12)

            rm(fpath)
        end

        rm(scratch_dir; recursive=true, force=true)
    end

end


# Gas transport properties (src/phys/species.jl: omega22, get_Visc, get_Kc).
# Invariants: dilute-gas viscosity and conductivity against NIST reference data;
# the monatomic Chapman-Enskog identity k = (15/4)(R/M) η; the collision integral
# decreasing with reduced temperature; the thermospheric temperature exponent of
# atomic-H conductivity; constant-property and low-temperature guard behaviour.
@testset "transport" begin

    k_B   = AGNI.consts.k_B
    R_gas = AGNI.consts.R_gas
    tdir  = joinpath(RES_DIR, "thermodynamics/")

    # The kinetic estimate that get_Kc replaced: hard sphere of 2 Å for every gas,
    # Ω = 1, and c_p in place of c_v. Used only as a discrimination guard.
    function _previous_kc(gas, t)
        m = gas.mmw * 1e3 * AGNI.consts.proton_mass
        return 25.0/(32.0*pi) * sqrt(pi * m * k_B * t) * species.get_Cp(gas, t) / (2e-10)^2
    end

    # NIST Chemistry WebBook fluid data at 0.01 bar (dilute limit), 300 K and 1000 K:
    #    https://webbook.nist.gov/chemistry/fluid/
    #    (viscosity [Pa s], thermal conductivity [W m-1 K-1])
    nist = Dict(
        "N2"  => ((17.877e-6, 0.025936), (41.540e-6, 0.065354)),
        "O2"  => ((20.631e-6, 0.026441), (49.107e-6, 0.071532)),
        "CO2" => ((14.994e-6, 0.016720), (41.176e-6, 0.070753)),
        "H2"  => (( 8.9379e-6, 0.18656), (20.726e-6, 0.46032)),
        "He"  => ((19.926e-6, 0.15590),  (46.159e-6, 0.36054)),
        "Ar"  => ((22.724e-6, 0.017805), (55.682e-6, 0.043570)),
    )

    # Viscosity and conductivity of non-polar gases reproduce NIST data, and the
    # previous estimate does not. Tolerances are the documented accuracy: the Eucken
    # relation underestimates polyatomic conductivity by up to about 15 % at 1000 K.
    @testset "dilute_gas_transport_matches_nist_reference_data" begin
        for (g, ((eta300, k300), (eta1000, k1000))) in nist
            gas = species.load_gas(tdir, g, true, false)
            @test !gas.stub
            @test isapprox(species.get_Visc(gas, 300.0),  eta300;  rtol=0.05)
            @test isapprox(species.get_Visc(gas, 1000.0), eta1000; rtol=0.07)
            @test isapprox(species.get_Kc(gas, 300.0),  k300;  rtol=0.07)
            @test isapprox(species.get_Kc(gas, 1000.0), k1000; rtol=0.16)
        end

        # discrimination guard: the previous estimate is far outside the tolerance
        for g in ("H2", "CO2")
            gas = species.load_gas(tdir, g, true, false)
            @test !isapprox(_previous_kc(gas, 1000.0), nist[g][2][2]; rtol=0.5)
        end
    end

    # Polar H2O carries the documented overestimate (dipole ignored), bounded so that a
    # regression toward the previous, larger error is caught.
    @testset "water_vapour_conductivity_overestimate_is_bounded" begin
        gas = species.load_gas(tdir, "H2O", true, false)
        r300  = species.get_Kc(gas, 300.0)  / 0.018563
        r1000 = species.get_Kc(gas, 1000.0) / 0.095805
        @test 1.0 < r300  < 1.8
        @test 1.0 < r1000 < 1.4
        @test _previous_kc(gas, 1000.0) / 0.095805 > 1.4
    end

    # For monatomic gases the conductivity is (15/4)(R/M) times the viscosity, with no
    # internal-mode term; the stub atom H must not inherit its diatomic default c_p.
    @testset "monatomic_conductivity_follows_chapman_enskog_identity" begin
        for g in ("He", "Ar", "H")
            gas = species.load_gas(tdir, g, true, false)
            for t in (50.0, 1000.0, 5000.0)   # spans T* below and well above 1
                expect = 3.75 * R_gas / gas.mmw * species.get_Visc(gas, t)
                @test isapprox(species.get_Kc(gas, t), expect; rtol=1e-12)
            end
        end
        # discrimination guard: the general Eucken form with the stub c_p = (7/2) R/M
        # would be 4.75/3.75 times larger
        gas = species.load_gas(tdir, "H", true, false)
        @test gas.stub
        r_spec = R_gas / gas.mmw
        eucken_stub = species.get_Visc(gas, 1000.0) * (species.get_Cp(gas, 1000.0) - r_spec + 2.25 * r_spec)
        @test !isapprox(species.get_Kc(gas, 1000.0), eucken_stub; rtol=0.2)
    end

    # Atomic-H conductivity scales close to T^0.7 in thermospheric conditions
    # (Watson et al. 1981, Icarus 48, 150, after Banks & Kockarts 1973).
    @testset "atomic_hydrogen_conductivity_has_thermospheric_temperature_exponent" begin
        gas = species.load_gas(tdir, "H", true, false)
        s = log(species.get_Kc(gas, 2000.0) / species.get_Kc(gas, 500.0)) / log(4.0)
        @test 0.6 < s < 0.8
        # discrimination guard: the previous estimate scales as T^0.5 for a stub
        s_prev = log(_previous_kc(gas, 2000.0) / _previous_kc(gas, 500.0)) / log(4.0)
        @test !(0.6 < s_prev < 0.8)
    end

    # The Lennard-Jones collision integral falls monotonically with reduced
    # temperature across the fitted range 0.3 to 100, and stays order unity.
    @testset "collision_integral_decreases_with_reduced_temperature" begin
        ts = exp10.(range(log10(0.3), log10(100.0), length=200))
        om = species.omega22.(ts)
        @test all(diff(om) .< 0.0)
        @test all(0.5 .< om .< 3.0)
        # hard-sphere-like limit near T* of a few, where Ω(2,2)* passes through unity
        @test species.omega22(0.3) > 2.0 > 1.0 > species.omega22(100.0)
    end

    # Gases without Lennard-Jones data fall back to a 2 Å hard sphere; constant-property
    # mode evaluates at 0 °C; temperatures at or below zero are floored, not NaN.
    @testset "transport_guards_and_constant_property_mode" begin
        gas_x = species.load_gas(tdir, "SO2", true, false)     # absent from the LJ table
        @test isapprox(gas_x.particle_d, 2e-10; rtol=1e-12)
        @test isnan(gas_x.lj_eps)
        @test species.get_Visc(gas_x, 500.0) > species.get_Visc(gas_x, 300.0)

        gas_c = species.load_gas(tdir, "N2", false, false)     # tmp_dep = false
        @test isapprox(species.get_Kc(gas_c, 1000.0), species.get_Kc(gas_c, 300.0); rtol=1e-12)

        gas_t = species.load_gas(tdir, "N2", true, false)
        for t in (0.0, -10.0)
            k = species.get_Kc(gas_t, t)
            @test isfinite(k) && k > 0.0
        end
        @test species.get_Kc(gas_t, 0.0) < species.get_Kc(gas_t, 300.0)
    end
end
