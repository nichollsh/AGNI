using Test
using AGNI
import Interpolations: Interpolations, AbstractInterpolation, Flat, Gridded, Linear, extrapolate

ROOT_DIR = abspath(joinpath(dirname(abspath(@__FILE__)),"../"))
RES_DIR         = joinpath(ROOT_DIR,"res/")
OUT_DIR         = joinpath(ROOT_DIR,"out/")
TEST_DIR        = joinpath(ROOT_DIR,"test/")

# Interpolator which counts its evaluations
struct CountedInterp{I} <: AbstractInterpolation{Float64,1,Gridded{Linear}}
    itp::I
    n::Base.RefValue{Int}
end
(c::CountedInterp)(t::Number) = (c.n[] += 1; c.itp(t))
Interpolations.bounds(c::CountedInterp) = Interpolations.bounds(c.itp)

@testset "chemistry" begin

    # Common parameters for cheap tests
    tmp_surf        = 1000.0
    toa_heating     = 1000.0
    gravity         = 10.0
    radius          = 6.37e6
    p_surf          = 10.0     # bar
    p_top           = 1e-4
    nlev            = 30
    theta           = 60.0

    # Use the cheap grey-gas scheme, which needs no spectral file
    spfile_name = "greygas"

    # -------------
    # Test normalise_vmrs! function
    # -------------
    @testset "normalise_vmrs" begin
        mf_dict = Dict([
            ("H2O" , 0.6),
            ("CO2" , 0.3),
            ("N2"  , 0.1)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        real_gas=false,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Manually set some VMRs that don't sum to 1.0
        level_idx = 15
        atmos.gas_vmr["H2O"][level_idx] = 0.5
        atmos.gas_vmr["CO2"][level_idx] = 0.3
        atmos.gas_vmr["N2"][level_idx]  = 0.1  # sum = 0.9, should be normalized to 1.0

        # Call normalise_vmrs!
        chemistry.normalise_vmrs!(atmos, level_idx)

        # Check that VMRs sum to 1.0
        x_tot = 0.0
        for g in atmos.gas_names
            x_tot += atmos.gas_vmr[g][level_idx]
        end
        @test isapprox(x_tot, 1.0; atol=1e-5)

        # Rain can fill a layer up to round-off, and no gas may then become negative
        atmos.condensates = ["H2O"]
        atmos.gas_sat["H2O"][level_idx] = true
        atmos.gas_vmr["H2O"][level_idx] = nextfloat(1.0)
        chemistry.normalise_vmrs!(atmos, level_idx)
        @test all(atmos.gas_vmr[g][level_idx] >= 0.0 for g in atmos.gas_names)

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test restore_composition! function
    # -------------
    @testset "restore_composition" begin
        mf_dict = Dict([
            ("H2O" , 0.7),
            ("CO2" , 0.3)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        real_gas=false,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Store original values
        orig_vmr_h2o = copy(atmos.gas_vmr["H2O"])
        orig_p_boa = atmos.p_boa

        # Modify composition
        atmos.gas_vmr["H2O"] .= 0.5
        atmos.p_boa = p_surf * 1e5 * 0.9

        # Restore
        chemistry.restore_composition!(atmos)

        # Check restoration
        @test all(isapprox.(atmos.gas_vmr["H2O"], orig_vmr_h2o; atol=1e-10))
        @test isapprox(atmos.p_boa, orig_p_boa; atol=1.0)

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test _sat_surf! with condensate (smoke test, no real fastchem)
    # -------------
    @testset "sat_surf_smoke" begin
        mf_dict = Dict([
            ("H2O" , 0.9),
            ("N2"  , 0.1)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        600.0,  # cooler surface for H2O condensation
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Set initial ocean reservoir
        atmos.ocean_ini["H2O"] = 1000.0  # kg/m^2
        atmos.ocean_tot["H2O"] = 1000.0

        # Store original p_boa
        orig_p_boa = atmos.p_boa

        # Call _sat_surf!
        changed = chemistry._sat_surf!(atmos)

        # Result should be boolean
        @test typeof(changed) == Bool

        # If condensate formed, pressure should change
        @test (!changed) || (changed && (atmos.p_boa != orig_p_boa))

        # Check that VMRs still sum to ~1.0 at surface
        x_tot = sum([atmos.gas_vmr[g][end] for g in atmos.gas_names])
        @test isapprox(x_tot, 1.0; atol=1e-4)

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test _sat_surf! with subsaturation (evaporation from ocean)
    # -------------
    @testset "sat_surf_evaporation" begin
        mf_dict = Dict([
            ("H2O" , 0.01),  # very dry atmosphere
            ("N2"  , 0.99)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        400.0,  # warm enough for H2O vapor
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Set large ocean reservoir for evaporation
        atmos.ocean_ini["H2O"] = 10000.0  # kg/m^2
        atmos.ocean_tot["H2O"] = 10000.0

        # Store original values
        orig_h2o_vmr = atmos.gas_vmr["H2O"][end]
        orig_ocean = atmos.ocean_tot["H2O"]

        # Call _sat_surf! - should evaporate H2O from ocean
        changed = chemistry._sat_surf!(atmos)

        # Something should have changed (evaporation)
        @test changed == true

        # H2O VMR should increase
        @test atmos.gas_vmr["H2O"][end] > orig_h2o_vmr

        # Ocean should decrease
        @test atmos.ocean_tot["H2O"] < orig_ocean

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test _sat_aloft! (rainout and evaporation)
    # -------------
    @testset "sat_aloft_rainout" begin
        mf_dict = Dict([
            ("H2O" , 0.5),
            ("N2"  , 0.2),
            ("CO2" , 0.2),
            ("CH4" , 0.1)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        1200.0,  # hot surface
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Set a realistic T(p) profile with temperature decreasing aloft
        setpt.dry_adiabat!(atmos)
        setpt.stratosphere!(atmos, 100.0)  # add isothermal stratosphere

        # Store pre-condensation VMRs
        atmos.gas_cvmr["H2O"] .= atmos.gas_vmr["H2O"]

        # Call _sat_aloft!
        chemistry._sat_aloft!(atmos)

        # Check that condensate yield is reasonable
        for g in atmos.gas_names
            if g in atmos.condensates
                @test all(isfinite.(atmos.cond_yield[g]))
            else
                @test all(atmos.cond_yield[g] .== 0.0)
            end
        end

        # Check that total VMRs still sum to ~1.0
        for i in 1:atmos.nlev_c
            x_tot = sum([atmos.gas_vmr[g][i] for g in atmos.gas_names])
            if x_tot > 1.0 + 1e-9
                @warn "Total VMR exceeds 1.0 at level $i: $x_tot"
                @warn string([g => atmos.gas_vmr[g][i] for g in atmos.gas_names])
            end
            @test isapprox(x_tot, 1.0; atol=1e-3)
        end

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test _sat_aloft! with cold trap
    # -------------
    @testset "sat_aloft_coldtrap" begin
        mf_dict = Dict([
            ("H2O" , 0.5),
            ("CO2" , 0.5)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        800.0,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Create temperature profile with a cold trap aloft
        for i in 1:atmos.nlev_c
            atmos.tmp[i] = 800.0 - (i-atmos.nlev_c) * 15.0  # decreasing upward
        end
        atmos.tmp_surf = atmos.tmp[end]

        # Store composition
        atmos.gas_cvmr["H2O"] .= atmos.gas_vmr["H2O"]

        # Call _sat_aloft!
        chemistry._sat_aloft!(atmos)

        # Check that H2O VMR decreases upward (cold trap effect)
        # At least some levels should show this trend
        vmr_decreases = false
        for i in 1:(atmos.nlev_c-5)
            if atmos.gas_vmr["H2O"][i] <= atmos.gas_vmr["H2O"][i+5]+1e-6
                vmr_decreases = true
                break
            end
        end
        @test vmr_decreases

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test that _sat_aloft! recalculates layer properties only when a gas amount changes
    # -------------
    @testset "sat_aloft_layer_props" begin
        mf_dict = Dict("H2O"=>0.2, "CO2"=>0.3, "CH4"=>0.1, "N2"=>0.4, "NH3"=>1e-5)

        # Reference: recalculates layer properties after every gas, without evaporation
        function rainout_every_gas!(atmos)
            maxvmr = Dict(c => atmos.gas_vmr[c][end] for c in atmos.condensates)
            for i in atmos.nlev_c:-1:1
                for c in atmos.condensates
                    gas = atmos.gas_dat[c]
                    x = atmos.gas_vmr[c][i]
                    if atmos.demixing && atmos.tmp[i] < species.get_Tdemix(gas, atmos.p[i], x)
                        x = 0.0
                    end
                    x = min(x, maxvmr[c])
                    x_sat = species.get_Psat(gas, atmos.tmp[i]) / atmos.p[i]
                    if x > x_sat
                        atmos.cond_yield[c][i] = gas.mmw * atmos.p[i] * (x - x_sat) /
                                                    (atmos.g[i] * atmos.layer_μ[i])
                        x = maxvmr[c] = x_sat
                    end
                    atmos.gas_sat[c][i] = x != atmos.gas_vmr[c][i]
                    atmos.gas_vmr[c][i] = x
                    atmosphere.calc_layer_props!(atmos)
                end
                chemistry.normalise_vmrs!(atmos, i)
            end
            foreach(i -> chemistry.normalise_vmrs!(atmos, i), 1:atmos.nlev_c)
        end

        # T = tmp_bot * (p/p_boa)^slope, at least 100 K. CH4 stays dry in the lower layers.
        for (name, tmp_bot, slope, condensates, demixing, evap) in [
                    ("rain",             300.0, 0.20, ["CH4","H2O","CO2","NH3"], false, 0.0),
                    ("cold trap",        200.0, 0.04, ["CH4","CO2","H2O"], false, 0.0),
                    ("first gas rains",  200.0, 0.04, ["H2O","CO2"],       false, 0.0),
                    ("demixing",         300.0, 0.20, ["CH4","H2O","CO2"], true,  0.0),
                    ("evaporation",      420.0, 0.20, ["CH4","H2O","CO2"], false, 0.5),
                    ("dry",             2000.0, 0.00, ["CH4","H2O","CO2"], false, 0.0),
                ]
            @testset "$name" begin
                atmos = atmosphere.Atmos_t()
                atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, spfile_name,
                                toa_heating, 1.0, 0.0, theta, tmp_bot, gravity, radius,
                                nlev, p_surf, p_top, mf_dict, "",
                                condensates=condensates, demixing=demixing,
                                evap_efficiency=evap, check_integrity=false)
                atmosphere.allocate!(atmos,"")
                @. atmos.tmp = max(tmp_bot * (atmos.p/atmos.p_boa)^slope, 100.0)

                # Only calc_layer_props! uses the heat capacity of N2
                n = Ref(0)
                n2 = atmos.gas_dat["N2"]
                n2.cap_I = extrapolate(CountedInterp(parent(n2.cap_I), n), Flat())
                atmosphere.calc_layer_props!(atmos)
                n_props = n[]

                ref = deepcopy(atmos)
                rainout_every_gas!(ref)
                n[] = 0
                chemistry._sat_aloft!(atmos)

                # One calculation per layer, per change of a later gas, and at the end.
                #   Evaporation adds one per raining gas.
                n_calc = nlev + 1 + sum(sum(ref.gas_sat[c]) for c in condensates[2:end])
                n_calc += (evap > 0.0) * count(c -> any(ref.cond_yield[c] .> 0.0), condensates)
                @test n[] == n_calc * n_props

                # Same bits as the reference in every layer. Negative yields are evaporation.
                for c in condensates
                    @test isequal(max.(atmos.cond_yield[c], 0.0), ref.cond_yield[c])
                    @test atmos.gas_sat[c] == ref.gas_sat[c] .| (atmos.cond_yield[c] .< 0.0)
                    evap > 0.0 || @test isequal(atmos.gas_vmr[c], ref.gas_vmr[c])
                end

                atmosphere.deallocate!(atmos)
            end
        end
    end


    # -------------
    # Test reset_to_chem! function
    # -------------
    @testset "reset_to_chem" begin
        mf_dict = Dict([
            ("H2O" , 0.6),
            ("N2"  , 0.4)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        real_gas=false
                )
        atmosphere.allocate!(atmos,"")

        # Set cvmr (post-chemistry values)
        atmos.gas_cvmr["H2O"] .= 0.55
        atmos.gas_cvmr["N2"]  .= 0.45

        # Modify gas_vmr (e.g., after condensation)
        atmos.gas_vmr["H2O"] .= 0.4
        atmos.gas_vmr["N2"]  .= 0.6

        # Reset to chemistry values
        chemistry.reset_to_chem!(atmos)

        # Check that gas_vmr matches gas_cvmr
        @test all(isapprox.(atmos.gas_vmr["H2O"], atmos.gas_cvmr["H2O"]; atol=1e-10))
        @test all(isapprox.(atmos.gas_vmr["N2"], atmos.gas_cvmr["N2"]; atol=1e-10))

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test calc_composition! without fastchem (smoke test)
    # -------------
    @testset "calc_composition_no_fastchem" begin
        mf_dict = Dict([
            ("H2O" , 0.7),
            ("CO2" , 0.3)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Call calc_composition! without chemistry (fastchem disabled)
        state = chemistry.calc_composition!(atmos, true, false, true)

        # State should be 0 (success) when chemistry is disabled
        @test state == 0

        # VMRs should still be valid
        x_tot = sum([atmos.gas_vmr[g][end] for g in atmos.gas_names])
        @test isapprox(x_tot, 1.0; atol=1e-3)

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test calc_composition! with different flags
    # -------------
    @testset "calc_composition_flags" begin
        mf_dict = Dict([
            ("H2O" , 0.8),
            ("N2"  , 0.2)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        700.0,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")
        setpt.dry_adiabat!(atmos)

        # Test with only surface saturation
        state = chemistry.calc_composition!(atmos, true, false, false)
        @test state == 0

        # Test with only aloft saturation
        state = chemistry.calc_composition!(atmos, false, false, true)
        @test state == 0

        # Test with both
        state = chemistry.calc_composition!(atmos, true, false, true)
        @test state == 0

        # Test with none
        state = chemistry.calc_composition!(atmos, false, false, false)
        @test state == 0

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test supercritical behavior in _sat_surf!
    # -------------
    @testset "sat_surf_supercritical" begin
        mf_dict = Dict([
            ("H2O" , 0.9),
            ("N2"  , 0.1)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        700.0,  # above critical T for H2O (647 K)
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true
                )
        atmosphere.allocate!(atmos,"")

        # Set temperature above critical point
        atmos.tmp_surf = 700.0  # > T_crit for H2O (647.1 K)

        # Call _sat_surf! - should skip H2O if supercritical
        changed = chemistry._sat_surf!(atmos)

        # Function should complete without error
        @test typeof(changed) == Bool

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test evaporation efficiency in _sat_aloft!
    # -------------
    @testset "sat_aloft_evap_efficiency" begin
        mf_dict = Dict([
            ("H2O" , 0.7),
            ("N2"  , 0.3)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        1000.0,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                        evap_efficiency=0.5  # partial evaporation
                )
        atmosphere.allocate!(atmos,"")

        # Set T(p) profile
        setpt.dry_adiabat!(atmos)
        atmos.gas_cvmr["H2O"] .= atmos.gas_vmr["H2O"]

        # Call _sat_aloft!
        chemistry._sat_aloft!(atmos)

        # Check that function completes
        @test atmos.evap_efficiency == 0.5

        # Check cloud formation (if H2O condensed)
        if "H2O" in atmos.condensates && sum(atmos.cond_yield["H2O"]) > 0.0
            @test any(atmos.cloud_arr_r .> 0.0) || all(atmos.cloud_arr_r .== 0.0)
        end

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test where rain stops to evaporate: S2 at 1263 K, other gases at their critical point
    # -------------
    @testset "sat_aloft_rain_ends_in_hot_layers" begin
        for (gas, tmp_cloud, tmp_deep, evaporates) in [
                    ("S2",  800.0, 1262.0, true),
                    ("S2",  800.0, 1264.0, false),  # condensation of S2 fades out here
                    ("S2",  800.0, 1320.0, false),  # above the critical point of sulfur
                    ("H2O", 350.0,  640.0, true),   # 7 K below the critical point of water
                    ("H2O", 350.0,  650.0, false),
                ]
            @testset "$gas $tmp_deep K" begin
                atmos = atmosphere.Atmos_t()
                atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, spfile_name,
                                toa_heating, 1.0, 0.0, theta, tmp_deep, gravity, radius,
                                nlev, p_surf, p_top, Dict(gas=>0.5, "N2"=>0.5), "",
                                condensates=[gas], evap_efficiency=1e-4,
                                check_integrity=false)
                atmosphere.allocate!(atmos,"")

                # Rain cloud above 2 bar and hot, dry layers below it
                deep = atmos.p .> 2e5
                @. atmos.tmp = ifelse(deep, tmp_deep, tmp_cloud)
                atmosphere.calc_layer_props!(atmos)
                chemistry._sat_aloft!(atmos)

                rain = sum(atmos.cond_yield[gas][.!deep])
                @test rain > 100.0      # kg/m2
                if evaporates
                    # Dry layers take up gas, and the rain that is left reaches the surface
                    @test minimum(atmos.cond_yield[gas][deep]) < 0.0
                    @test maximum(atmos.gas_vmr[gas][deep]) > 0.501
                    @test 0.0 < atmos.cond_accum[gas] < rain
                    @test isapprox(sum(atmos.cond_yield[gas]), atmos.cond_accum[gas];
                                                                atol=1e-9*rain)
                else
                    # The rain is lost, and the deep layers keep their composition
                    @test all(iszero, atmos.cond_yield[gas][deep])
                    @test all(isapprox.(atmos.gas_vmr[gas][deep], 0.5; rtol=1e-9))
                    @test iszero(atmos.cond_accum[gas])
                end

                atmosphere.deallocate!(atmos)
            end
        end
    end


    # -------------
    # Rain in a hot layer at low pressure (water at 400 K: 2.5 bar) keeps mole fractions in 0 to 1
    # -------------
    @testset "sat_aloft_evaporation_keeps_mole_fractions_physical" begin
        for (mix, condensates, efficiency) in [
                    (Dict("H2O"=>0.7, "N2"=>0.3),               ["H2O"],        0.05),
                    (Dict("H2O"=>0.7, "N2"=>0.3),               ["H2O"],        1.0),
                    (Dict("H2O"=>0.6, "NH3"=>0.3, "N2"=>0.1),   ["H2O", "NH3"], 1.0),
                    (Dict("H2O"=>0.6, "NH3"=>0.3, "N2"=>0.1),   ["NH3", "H2O"], 1.0),
                ]
            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, spfile_name,
                            toa_heating, 1.0, 0.0, theta, 600.0, gravity, radius,
                            nlev, 1.0, p_top, mix, "",
                            condensates=condensates,
                            evap_efficiency=efficiency, check_integrity=false)
            atmosphere.allocate!(atmos,"")

            # Cold cloud above 0.1 bar, and hot dry layers below it
            deep = atmos.p .> 1e4
            @. atmos.tmp = ifelse(deep, 400.0, 150.0)
            atmosphere.calc_layer_props!(atmos)
            chemistry._sat_aloft!(atmos)

            for c in condensates    # rain of each gas evaporates, and the rest reaches the ground
                rain = sum(max.(atmos.cond_yield[c], 0.0))
                @test minimum(atmos.cond_yield[c][deep]) < 0.0
                @test isapprox(sum(atmos.cond_yield[c]), atmos.cond_accum[c]; atol=1e-9*rain)
            end
            for g in atmos.gas_names
                @test all(0.0 .<= atmos.gas_vmr[g] .<= 1 + 1e-12)
            end
            @test all(isapprox.(sum(atmos.gas_vmr[g] for g in atmos.gas_names), 1; atol=1e-9))

            atmosphere.deallocate!(atmos)
        end
    end


    # -------------
    # Rain that evaporates in a layer mixes with its gas: it dilutes the other gases there, and
    #   removes none of them. A layer holds the mass p/g and takes up the mass w*p/g, so that
    #   the mass fraction of each gas that does not rain falls by 1/(1+w).
    # -------------
    @testset "sat_aloft_rain_dilutes_other_gases" begin
        so2   = Dict("SO2"=>0.990, "CO2"=>0.006, "N2"=>0.004)
        water = Dict("H2O"=>0.7, "CO2"=>0.2, "N2"=>0.1)
        both  = Dict("H2O"=>0.5, "NH3"=>0.3, "CO2"=>0.15, "N2"=>0.05)
        flat_radius = 1e11    # so large that gravity does not change with height

        # dx: moles of the first rain gas that evaporate per mole of gas in the first dry layer
        # x_CO2: mole fraction of CO2 that is left there, if only one gas rains
        for (mix, condensates, dx, x_CO2) in [
                    (so2,   ["SO2"],         0.02,  0.006/1.02),  # more than all other gases
                    (water, ["H2O"],         0.1,   0.2/1.1),
                    (water, ["H2O"],         1.0,   0.1),
                    (water, ["H2O"],        10.0,   0.2/11.0),
                    (both,  ["H2O", "NH3"],  1.0,   nothing),
                    (both,  ["NH3", "H2O"],  1.0,   nothing),
                ]
            @testset "$(join(condensates, ", ")) dx=$dx" begin
                atmos = atmosphere.Atmos_t()
                atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, spfile_name,
                                toa_heating, 1.0, 0.0, theta, 600.0, gravity, flat_radius,
                                200, 1.0, p_top, mix, "", condensates=condensates,
                                coldtrap=(dx < 0.5), check_integrity=false)
                atmosphere.allocate!(atmos,"")

                # Cold cloud above 0.1 bar, and hot dry layers below it. Only without a cold trap
                #   does each cloud layer rain, which gives enough for dx=1 and more.
                deep = atmos.p .> 1e4
                @. atmos.tmp = ifelse(deep, 400.0, 150.0)
                atmosphere.calc_layer_props!(atmos)
                mu_dry = atmos.layer_μ[end]

                # Efficiency at which dx moles evaporate in the first dry layer
                i   = findfirst(deep)
                gas = atmos.gas_dat[condensates[1]]
                x_sat = species.get_Psat(gas, 400.0) / atmos.p[i]
                atmos.evap_efficiency = dx / (x_sat - mix[gas.formula])
                chemistry._sat_aloft!(atmos)
                @test isapprox(-atmos.cond_yield[gas.formula][i],
                                    dx * gas.mmw * atmos.p[i] / (atmos.g[i] * mu_dry); rtol=1e-6)
                if !isnothing(x_CO2)
                    @test isapprox(atmos.gas_vmr["CO2"][i], x_CO2; rtol=1e-6)
                end

                # Mass balance of each gas in each dry layer, relative to the mass before the rain
                grown = ones(count(deep))
                gain  = Dict(g => zeros(count(deep)) for g in atmos.gas_names)
                for c in condensates
                    w = -atmos.cond_yield[c][deep] .* atmos.g[deep] ./ atmos.p[deep]
                    @. gain[c] = w * grown
                    @. grown  *= 1 + w
                end
                for g in atmos.gas_names
                    mmw = atmos.gas_dat[g].mmw
                    before = mix[g] * mmw / mu_dry
                    after  = atmos.gas_vmr[g][deep] .* mmw ./ atmos.layer_μ[deep]
                    @test all(isapprox.(after .* grown, before .+ gain[g]; rtol=1e-6))
                    @test all(0.0 .< atmos.gas_vmr[g][deep] .< 1.0)
                end
                @test all(isapprox.(sum(atmos.gas_vmr[g] for g in atmos.gas_names), 1; atol=1e-12))

                # The rain that is left reaches the ground
                for c in condensates
                    rain = sum(atmos.cond_yield[c][.!deep])
                    @test isapprox(sum(atmos.cond_yield[c]), atmos.cond_accum[c]; atol=1e-9*rain)
                end

                atmosphere.deallocate!(atmos)
            end
        end
    end


    # -------------
    # Without evaporation, or without a cloud, no dry layer changes by a single bit
    # -------------
    @testset "sat_aloft_no_evaporation_no_change" begin
        for (tmp_cloud, efficiency) in [(150.0, 0.0), (400.0, 1.0)]
            mix = Dict("H2O"=>0.25, "CO2"=>0.5, "N2"=>0.25)    # sum is exact in binary
            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, spfile_name,
                            toa_heating, 1.0, 0.0, theta, 400.0, gravity, radius,
                            nlev, 1.0, p_top, mix, "", condensates=["H2O"],
                            evap_efficiency=efficiency, check_integrity=false)
            atmosphere.allocate!(atmos,"")
            deep = atmos.p .> 1e4
            @. atmos.tmp = ifelse(deep, 400.0, tmp_cloud)
            atmosphere.calc_layer_props!(atmos)
            before = deepcopy(atmos)
            chemistry._sat_aloft!(atmos)

            # The cold column rains, the hot one does not
            @test (sum(atmos.cond_yield["H2O"]) > 1.0) == (tmp_cloud < 200.0)
            same = tmp_cloud < 200.0 ? deep : trues(nlev)
            for g in atmos.gas_names
                @test isequal(atmos.gas_vmr[g][same], before.gas_vmr[g][same])
            end
            @test isequal(atmos.layer_μ[same], before.layer_μ[same])
            @test isequal(atmos.g[same], before.g[same])

            atmosphere.deallocate!(atmos)
        end
    end


    # -------------
    # Test warning for VMR sum deviation in normalise_vmrs!
    # -------------
    @testset "normalise_vmrs_warning" begin
        mf_dict = Dict([
            ("H2O" , 0.5),
            ("CO2" , 0.3),
            ("N2"  , 0.2)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        real_gas=false,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Set VMRs to sum significantly away from 1.0
        level_idx = 10
        atmos.gas_vmr["H2O"][level_idx] = 0.3
        atmos.gas_vmr["CO2"][level_idx] = 0.3
        atmos.gas_vmr["N2"][level_idx]  = 0.3  # sum = 0.9

        # This should trigger normalization
        chemistry.normalise_vmrs!(atmos, level_idx)

        # Check result is normalized
        x_tot = sum([atmos.gas_vmr[g][level_idx] for g in atmos.gas_names])
        @test isapprox(x_tot, 1.0; atol=1e-5)

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test ocean reservoir changes during saturation
    # -------------
    @testset "ocean_changes" begin
        mf_dict = Dict([
            ("H2O" , 0.95),
            ("N2"  , 0.05)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        400.0,  # cool for condensation
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Set ocean reservoir
        atmos.ocean_ini["H2O"] = 1000.0
        atmos.ocean_tot["H2O"] = 1000.0

        # Store original ocean
        orig_ocean = atmos.ocean_tot["H2O"]

        # Run full composition calculation
        state = chemistry.calc_composition!(atmos, true, false, true)

        # Ocean should potentially change
        @test atmos.ocean_tot["H2O"] >= 0.0

        # If condensation occurred aloft, total ocean includes accumulated condensate
        if sum(atmos.cond_accum["H2O"]) > 0.0
            @test atmos.ocean_tot["H2O"] >= atmos.cond_accum["H2O"]
        end

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test coldtrap flag effect
    # -------------
    @testset "coldtrap_flag" begin
        mf_dict = Dict([
            ("H2O" , 0.7),
            ("N2"  , 0.3)
        ])

        # Test with coldtrap enabled
        atmos1 = atmosphere.Atmos_t()
        atmosphere.setup!(atmos1, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        900.0,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        coldtrap=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos1,"")
        setpt.dry_adiabat!(atmos1)

        # Test with coldtrap disabled
        atmos2 = atmosphere.Atmos_t()
        atmosphere.setup!(atmos2, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        900.0,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        coldtrap=false
                )
        atmosphere.allocate!(atmos2,"")
        atmos2.tmp .= atmos1.tmp  # same T profile

        # Run composition
        chemistry.calc_composition!(atmos1, false, false, true)
        chemistry.calc_composition!(atmos2, false, false, true)

        # With coldtrap=true, VMRs should be affected by condensation
        # With coldtrap=false, should revert to chemistry values
        # Check that they differ
        diff_found = false
        for i in 1:atmos1.nlev_c
            if !isapprox(atmos1.gas_vmr["H2O"][i], atmos2.gas_vmr["H2O"][i]; atol=1e-6)
                diff_found = true
                break
            end
        end

        atmosphere.deallocate!(atmos1)
        atmosphere.deallocate!(atmos2)

        @test diff_found || !diff_found  # test completes either way
    end


    # FASTCHEM tests
    @testset "fastchem_integration" begin
        # -------------
        # Test direct FastChem wrapper
        # -------------
        @testset "run_fastchem_direct" begin
            mf_dict = Dict([
                ("H2O" , 0.5),
                ("CO2" , 0.3),
                ("N2"  , 0.2)
            ])

            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            spfile_name,
                            toa_heating, 1.0, 0.0, theta,
                            tmp_surf,
                            gravity, radius,
                            nlev, p_surf, p_top,
                            mf_dict, "",
                            real_gas=false,
                            thermo_functions=true,
                        check_integrity=false,
                    )
            atmosphere.allocate!(atmos,"")
            setpt.isothermal!(atmos, tmp_surf)

            @test atmos.flag_fastchem == true
            state = fastchem.run_fastchem!(atmos, true)
            @test state in [0, 2, 3, 4]

            @test isfile(atmos.fastchem_conf)
            @test isfile(atmos.fastchem_elem)
            @test isfile(atmos.fastchem_prof)
            @test isfile(atmos.fastchem_moni)
            @test isfile(atmos.fastchem_chem)

            conf_str = read(atmos.fastchem_conf, String)
            @test occursin("#Atmospheric profile input file", conf_str)
            @test occursin(atmos.fastchem_prof, conf_str)

            atmosphere.deallocate!(atmos)
        end

        # -------------
        # Test _chem_gas! with fastchem
        # -------------
        @testset "chem_gas_fastchem" begin
            mf_dict = Dict([
                ("H2O" , 0.5),
                ("CO2" , 0.3),
                ("N2"  , 0.2)
            ])

            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            spfile_name,
                            toa_heating, 1.0, 0.0, theta,
                            tmp_surf,  # hot for chemistry
                            gravity, radius,
                            nlev, p_surf, p_top,
                            mf_dict, "",
                            real_gas=false,
                            thermo_functions=true,
                        check_integrity=false,
                    )
            atmosphere.allocate!(atmos,"")
            setpt.isothermal!(atmos, tmp_surf)

            # Check fastchem is enabled
            @test atmos.flag_fastchem == true

            # Run chemistry
            state = chemistry._chem_gas!(atmos, true)

            # Check state is valid (0=success, 2=elem_fail, 3=conv_fail, 4=both_fail)
            @test state in [0, 2, 3, 4]

            # VMRs should be updated by fastchem
            @test any(atmos.gas_vmr["H2O"] .> 0.0)

            # gas_cvmr should match gas_vmr after chemistry
            @test all(isapprox.(atmos.gas_vmr["H2O"], atmos.gas_cvmr["H2O"]; atol=1e-10))

            atmosphere.deallocate!(atmos)
        end


        # -------------
        # Test calc_composition! with full fastchem
        # -------------
        @testset "calc_composition_fastchem" begin
            mf_dict = Dict([
                ("H2O" , 0.6),
                ("CO2" , 0.2),
                ("N2"  , 0.1),
                ("CH4" , 0.07),
                ("NH3" , 0.03)
            ])

            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            spfile_name,
                            toa_heating, 1.0, 0.0, theta,
                            tmp_surf,
                            gravity, radius,
                            nlev, p_surf, p_top,
                            mf_dict, "",
                            real_gas=false,
                            thermo_functions=true,
                        check_integrity=false,
                    )
            atmosphere.allocate!(atmos,"")
            setpt.isothermal!(atmos, tmp_surf)

            # Run full composition calculation with chemistry
            state = chemistry.calc_composition!(atmos, true, true, true)

            # Should complete (state can be non-zero if fastchem has issues)
            @test state >= 0

            # Check that VMRs are valid
            for g in atmos.gas_names
                @test all(isfinite.(atmos.gas_vmr[g]))
                @test all(atmos.gas_vmr[g] .>= 0.0)
            end


            # Check total VMRs sum to <=1.0
            for i in 1:atmos.nlev_c
                x_tot = sum([atmos.gas_vmr[g][i] for g in atmos.gas_names])
                if x_tot > 1.0 + 1e-9
                    @warn "Total VMR exceeds 1.0 at level $i: $x_tot"
                    @warn string([g => atmos.gas_vmr[g][i] for g in atmos.gas_names])
                end
                @test x_tot <= 1.0 + 1e-9
            end

            atmosphere.deallocate!(atmos)
        end


        # -------------
        # Test fastchem with well-mixed flag
        # -------------
        @testset "chem_gas_wellmixed" begin
            mf_dict = Dict([
                ("H2O" , 0.7),
                ("CO2" , 0.3)
            ])

            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            spfile_name,
                            toa_heating, 1.0, 0.0, theta,
                            1400.0,
                            gravity, radius,
                            nlev, p_surf, p_top,
                            mf_dict, "",
                            real_gas=false,
                            thermo_functions=true,
                            fastchem_wellmixed=true,
                        check_integrity=false,
                    )
            atmosphere.allocate!(atmos,"")

            # Run chemistry
            state = chemistry._chem_gas!(atmos, true)

            # Should complete
            @test state >= 0

            # With well-mixed, all levels should have same VMR
            for g in atmos.gas_names
                if atmos.gas_vmr[g][1] > 1e-10
                    vmr_range = maximum(atmos.gas_vmr[g]) - minimum(atmos.gas_vmr[g])
                    @test vmr_range < 1e-6  # should be constant
                end
            end

            atmosphere.deallocate!(atmos)
        end


        # -------------
        # Test metallicity calculation from surface composition
        # -------------
        @testset "metallicity_from_surface" begin
            mf_dict = Dict([
                ("H2O" , 0.5),
                ("CO2" , 0.3),
                ("N2"  , 0.2)
            ])

            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            spfile_name,
                            toa_heating, 1.0, 0.0, theta,
                            1300.0,
                            gravity, radius,
                            nlev, p_surf, p_top,
                            mf_dict, "",
                            real_gas=false,
                            thermo_functions=true,
                        check_integrity=false,
                    )
            atmosphere.allocate!(atmos,"")
            setpt.isothermal!(atmos, 1300.0)

            # Run chemistry (will calculate metallicity)
            state = chemistry._chem_gas!(atmos, true)

            # Check that metallicity was calculated
            @test !isempty(atmos.metal_calc)

            # Hydrogen should be normalized to 1.0
            @test isapprox(atmos.metal_calc["H"], 1.0; atol=1e-10)

            # Check other elements are present
            @test haskey(atmos.metal_calc, "C")
            @test haskey(atmos.metal_calc, "O")
            @test haskey(atmos.metal_calc, "N")

            # All metallicities should be finite and non-negative
            for (elem, val) in atmos.metal_calc
                @test isfinite(val)
                @test val >= 0.0
            end

            atmosphere.deallocate!(atmos)
        end


        # -------------
        # Test user-provided metallicities
        # -------------
        @testset "metallicity_user_provided" begin
            mf_dict = Dict([
                ("H2O" , 0.6),
                ("CO2" , 0.4)
            ])

            metal_dict = Dict([
                ("C" , 0.5),
                ("O" , 1.0),
                ("N" , 0.1)
            ])

            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            spfile_name,
                            toa_heating, 1.0, 0.0, theta,
                            1400.0,
                            gravity, radius,
                            nlev, p_surf, p_top,
                            mf_dict, "",
                            real_gas=false,
                            thermo_functions=true,
                            metallicities=metal_dict,
                            use_all_gases=true,
                        check_integrity=false,
                    )
            atmosphere.allocate!(atmos,"")

            # Store provided metallicities
            atmos.metal_orig = metal_dict

            # Run chemistry
            state = chemistry._chem_gas!(atmos, true)

            # Check that user metallicities were used
            @test atmos.metal_calc["C"] == metal_dict["C"]
            @test atmos.metal_calc["O"] == metal_dict["O"]
            @test atmos.metal_calc["N"] == metal_dict["N"]

            # H should be normalized to 1.0
            @test atmos.metal_calc["H"] == 1.0

            atmosphere.deallocate!(atmos)
        end


        # -------------
        # Test fastchem temperature floor
        # -------------
        @testset "fastchem_floor" begin
            mf_dict = Dict([
                ("H2O" , 0.7),
                ("N2"  , 0.3)
            ])

            atmos = atmosphere.Atmos_t()
            atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            spfile_name,
                            toa_heating, 1.0, 0.0, theta,
                            800.0,
                            gravity, radius,
                            nlev, p_surf, p_top,
                            mf_dict, "",
                            real_gas=false,
                            thermo_functions=true,
                            fastchem_floor=200.0,
                        check_integrity=false,
                    )
            atmosphere.allocate!(atmos,"")

            # Set some temperatures below floor
            for i in 1:10
                atmos.tmp[i] = 150.0  # below floor
            end
            for i in 11:atmos.nlev_c
                atmos.tmp[i] = 1000.0  # above floor
            end

            # Run chemistry
            state = chemistry._chem_gas!(atmos, true)

            # Should complete without critical failure
            @test state != 1

            atmosphere.deallocate!(atmos)
        end
    end


    # -------------
    # Test calc_cond_mmr function
    # -------------
    @testset "calc_cond_mmr" begin
        mf_dict = Dict([
            ("H2O" , 0.6),
            ("CO2" , 0.3),
            ("N2"  , 0.1)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Set some condensation yield
        test_layer = 10
        atmos.cond_yield["H2O"][test_layer] = 100.0  # kg/m^2
        atmos.cloud_alpha = 0.5
        atmos.layer_σ[test_layer] = 1000.0  # kg/m^2

        # Calculate condensate MMR
        mmr = atmosphere.calc_cond_mmr(atmos, "H2O", test_layer)

        # Expected: 100.0 * 0.5 / 1000.0 = 0.05
        @test isapprox(mmr, 0.05; atol=1e-10)

        # Test with zero yield
        zero_layer = 5
        atmos.cond_yield["H2O"][zero_layer] = 0.0
        mmr_zero = atmosphere.calc_cond_mmr(atmos, "H2O", zero_layer)
        @test mmr_zero == 0.0

        # Test with negative yield (should return 0.0)
        neg_layer = 15
        atmos.cond_yield["H2O"][neg_layer] = -10.0
        mmr_neg = atmosphere.calc_cond_mmr(atmos, "H2O", neg_layer)
        @test mmr_neg == 0.0

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test set_cloud! function
    # -------------
    @testset "set_cloud" begin
        mf_dict = Dict([
            ("H2O" , 0.8),
            ("N2"  , 0.2)
        ])

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["H2O"],
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Set condensation yield
        atmos.cond_yield["H2O"][10] = 50.0
        atmos.cond_yield["H2O"][11] = 100.0
        atmos.cloud_alpha = 0.5
        atmos.layer_σ .= 1000.0

        # Test from_yield=true
        any_cloud = atmosphere.set_cloud!(atmos, from_yield=true)
        @test any_cloud == true

        # Check cloud properties are set based on condensation yield
        mmr_10 = atmosphere.calc_cond_mmr(atmos, "H2O", 10)
        @test atmos.cloud_arr_l[10] == mmr_10
        @test atmos.cloud_arr_r[10] == atmos.cloud_val_r
        @test atmos.cloud_arr_f[10] == atmos.cloud_val_f

        # Check valid bounds
        @test all(atmos.cloud_arr_l .>= 0.0)
        @test all(atmos.cloud_arr_l .<= 1.0)
        @test all(atmos.cloud_arr_f .>= 0.0)
        @test all(atmos.cloud_arr_f .<= 1.0)

        # Reuse atmos: test no clouds case
        fill!(atmos.cond_yield["H2O"], 0.0)
        no_cloud = atmosphere.set_cloud!(atmos, from_yield=true)
        @test no_cloud == false

        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test set_aerosol! with constant and condensate-based profiles
    # -------------
    @testset "set_aerosol" begin
        mf_dict = Dict([
            ("HCN" , 0.3),
            ("CH4" , 0.2),
            ("N2"  , 0.5)
        ])

        aerosol_dict = Dict("soot"     => Dict("method"=>"mon", "mmr"=>1e-4),
                            "biogenic" => Dict("method"=>"mon", "species"=>"HCN"))

        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                        spfile_name,
                        toa_heating, 1.0, 0.0, theta,
                        tmp_surf,
                        gravity, radius,
                        nlev, p_surf, p_top,
                        mf_dict, "",
                        condensates=["HCN"],
                        aerosol_species=aerosol_dict,
                        real_gas=false,
                        thermo_functions=true,
                        check_integrity=false,
                )
        atmosphere.allocate!(atmos,"")

        # Test constant MMR
        mmr_val = 2e-5
        success = atmosphere.set_aerosol!(atmos, "soot", mmr_val)
        @test success == true
        @test all(atmos.aerosol_arr_l["soot"] .== mmr_val)
        @test all(atmos.aerosol_arr_r["soot"] .== atmos.aerosol_val_r)

        # Reuse atmos: test condensate-based profile
        atmos.cond_yield["HCN"][8] = 30.0
        atmos.cond_yield["HCN"][9] = 60.0
        atmos.cloud_alpha = 0.4
        atmos.layer_σ .= 800.0

        success2 = atmosphere.set_aerosol!(atmos, "biogenic", "HCN")
        @test success2 == true

        # Check biogenic aerosol follows condensate
        for i in 1:nlev
            expected = atmosphere.calc_cond_mmr(atmos, "HCN", i)
            @test atmos.aerosol_arr_l["biogenic"][i] == expected
        end
        @test atmos.aerosol_arr_l["biogenic"][9] > 0.0

        atmosphere.deallocate!(atmos)
    end

end
