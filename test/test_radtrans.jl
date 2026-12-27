using Test
using AGNI
using Logging
using LoggingExtras

ROOT_DIR = abspath(joinpath(dirname(abspath(@__FILE__)),"../"))
RES_DIR         = joinpath(ROOT_DIR,"res/")
OUT_DIR         = joinpath(ROOT_DIR,"out/")
TEST_DIR        = joinpath(ROOT_DIR,"test/")

function _make_grey_atmos(; nlev_c::Int64=100,
                                instellation::Float64=900.0,
                                p_surf::Float64=1.0,
                                p_top::Float64=1e-6,
                                transspec_ref_tau::Float64=1.1,
                                transspec_ref_wl::Float64=1e-6,
                                transspec_ref_p::Float64=1e-3)
    atmos = atmosphere.Atmos_t()
    ok = atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            "greygas",
                            instellation, 1.0, 0.0, 0.0,
                            400.0,
                            10.0, 1.0e7,
                            nlev_c, p_surf, p_top,
                            Dict("N2" => 1.0), "";
                            real_gas=false,
                            thermo_functions=false,
                            flag_rayleigh=false,
                            flag_cloud=false,
                            transspec_ref_tau=transspec_ref_tau,
                            transspec_ref_wl=transspec_ref_wl,
                            transspec_ref_p=transspec_ref_p)
    ok || error("Failed to setup transspec atmosphere")
    atmosphere.allocate!(atmos, ""; check_safe_gas=false) || error("Failed to allocate transspec atmosphere")
    setpt.isothermal!(atmos, 500.0)
    atmosphere.calc_layer_props!(atmos)
    return atmos
end

@testset "radtrans" begin

    # -------------
    # Test instellation
    # -------------
    @testset "instellation" begin
        tmp_surf        = 200.0    # Surface temperature [kelvin]
        toa_heating     = 1000.00     # Instellation flux [W m-2]
        p_surf          = 50.0    # bar
        theta           = 65.0
        mf_dict         = Dict([
                                ("H2O" , 0.8),
                                ("CO2" , 0.2),
                                ])
        spfile_name   = "$RES_DIR/spectral_files/Proudspire/64/Proudspire.sf"

        # Setup atmosphere
        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                                spfile_name,
                                toa_heating, 1.0, 0.0, theta,
                                tmp_surf,
                                gravity, radius,
                                nlev_centre, p_surf, p_top,
                                mf_dict,"",
                                flag_gcontinuum=false,
                                flag_rayleigh=false,
                                overlap_method="rorr",
                                real_gas=false
                        )
        atmosphere.allocate!(atmos,"$RES_DIR/stellar_spectra/sun.txt")
        energy.radtrans!(atmos, false)

        # Test absorbed flux
        val_e = toa_heating * cosd(theta)
        val_o = atmos.flux_d_sw[1]
        test_check = isapprox(val_e, val_o; atol=2)
        if !test_check
            @error ("Expected value = $(val_e) W m-2\n Modelled value = $(val_o) W m-2")
        end
        @test test_check

        # Test no-scattering
        val_o = atmos.flux_u_sw[2]
        val_e = 0.0
        @info "Expected value = $(val_e) W m-2"
        @info "Modelled value = $(val_o) W m-2"
        test_check = isapprox(val_e,val_o; atol=1.0e-10)
        if !test_check
            @error ("Expected value = $(val_e) W m-2\n Modelled value = $(val_o) W m-2")
        end
        @test test_check
        atmosphere.deallocate!(atmos)
    end


    # -------------
    # Test radiative transfer effects
    # -------------
    @testset "radtrans" begin
        tmp_surf        = 1300.0    # Surface temperature [kelvin]
        toa_heating     = 1000.00    # Instellation flux [W m-2]
        p_surf          = 300.0    # bar
        theta           = 45.0
        mf_dict         = Dict([
                                ("H2O" , 1.0),
                                ("N2"  , 1.0e-9)
                                ])
        spfile_name   = "$RES_DIR/spectral_files/Oak/318/Oak.sf"

        # Setup atmosphere
        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                                spfile_name,
                                toa_heating, 1.0, 0.0, theta,
                                tmp_surf,
                                gravity, radius,
                                300, p_surf, p_top,
                                mf_dict,"",
                                flag_gcontinuum=true,
                                flag_rayleigh=false,
                                overlap_method="ee",
                                surface_material="greybody",
                                albedo_s=0.5,
                                real_gas=false
                        )
        atmosphere.allocate!(atmos,"$RES_DIR/stellar_spectra/sun.txt")
        setpt.dry_adiabat!(atmos)
        setpt.saturation!(atmos, "H2O")
        atmosphere.calc_layer_props!(atmos)
        energy.radtrans!(atmos, true; calc_cf=true)
        energy.radtrans!(atmos, false)

        # Test hydrostatic integrator
        @testset "hydrostatic" begin

            # check shape
            @test size(atmos.r) == (atmos.nlev_c,)

            # check that radius increases with height
            @test all(diff(atmos.r) .< 0.0)

            # check that gravity decreases with height
            @test all(diff(atmos.g) .> 0.0)

            # check that acceleration and gravity are the same, in this case
            @test all(isapprox.(atmos.a, atmos.g; atol=1e-5))

            # check surface value equals radius of planet
            @test isapprox(atmos.rl[end], atmos.rp; atol=1e-5)

            # check pressure decreases with height
            @test all(diff(atmos.pl) .> 0.0)
            @test all(diff(atmos.p) .> 0.0)

            # check all layers are bound
            @test all(atmos.layer_isbound)

            # check known value (converged: independent of hydrograv_steps to ~1e-8)
            val_e = 1.6345635358947102
            val_o = atmos.r[1] / AGNI.consts.R_earth # height of topmost layer-centre

            test_check = isapprox(val_e, val_o; rtol=rtol)
            if !test_check
                @error ("Expected value = $(val_e) Rearth \n Modelled value = $(val_o) Rearth")
            end
            @test test_check
        end

        # Test contribution function
        @testset "contrib_function" begin
            # check all >0
            @test all(atmos.contfunc_band .>= 0.0)
        end


        # Test optical depth
        @testset "optical_depth" begin
            # check all >0
            @test all(atmos.tau_band .>= 0.0)

            # check shape
            @test size(atmos.tau_band) == (atmos.nlev_l, atmos.nbands)

            # check that tau increases with depth, over each band
            for b in 1:atmos.nbands
                 @test all(diff(atmos.tau_band[:,b]) .>= 0.0)
            end
        end

        # Test OLR is positive and summed correctly
        @testset "olr_summed" begin

            # bolometric value is positive
            @test all(atmos.flux_u_lw .>= 0.0)

            # sum over bands equals bolometric value
            val_e = sum(atmos.band_u_lw[1,:])
            val_o = atmos.flux_u_lw[1]
            @test isapprox(val_e, val_o; rtol=rtol)
        end



        # Test greenhouse
        @testset "greenhouse_limit" begin
            val_e = [270.0, 280.0]
            val_o = atmos.flux_u_lw[1]
            test_check = ( val_o > val_e[1]) && (val_o < val_e[2])
            if !test_check
                @error ("Expected range = $(val_e) W m-2 \n Modelled value = $(val_o) W m-2")
            end
            @test test_check
        end


        # Test surface albedo
        @testset "surf_albedo" begin

            # check that all upward fluxes are positive
            @test all(atmos.flux_u_sw .>= 0.0)

            # check known value
            # known from previous tests; updated for σ = Δp/a
            #    (was 29.699515011666094)
            val_e = 30.246728893950902
            val_o = atmos.flux_u_sw[end] # bottom level
            test_check = isapprox(val_e, val_o; rtol=1e-3)
            if !test_check
                @error ("Expected value = $(val_e) W m-2\n Modelled value = $(val_o) W m-2")
            end
            @test test_check
        end


        # Test write NetCDF
        @testset "write_ncdf" begin
            out_path::String = joinpath(OUT_DIR,"agni_atm.nc")
            rm(out_path, force=true)
            save.write_ncdf(atmos, out_path)
            @test isfile(out_path)
            rm(out_path, force=true)
        end

        # Test plots
        @testset "plot" begin
            function _assert_plot_output(path::String, plt)
                @test plt !== nothing
                @test isfile(path)
                @test filesize(path) > 0
            end

            out_path = joinpath(OUT_DIR, "agni_plot_tmp.png")
            rm(out_path, force=true)
            plt_pt = plotting.plot_pt(atmos, out_path; incl_magma=true, title="TP profile")
            _assert_plot_output(out_path, plt_pt)

            # no-save branch
            @test plotting.plot_pt(atmos, ""; incl_magma=false, title="") !== nothing

            out_path = joinpath(OUT_DIR, "agni_plot_rad.png")
            rm(out_path, force=true)
            plt_ra = plotting.plot_radius(atmos, out_path; title="Radius profile")
            _assert_plot_output(out_path, plt_ra)

            out_path = joinpath(OUT_DIR, "agni_plot_alb.png")
            rm(out_path, force=true)
            plt_alb = plotting.plot_albedo(atmos, out_path)
            _assert_plot_output(out_path, plt_alb)

            out_path = joinpath(OUT_DIR, "agni_plot_flux.png")
            rm(out_path, force=true)
            plt_fl = plotting.plot_fluxes(atmos, out_path;
                                            incl_eff=true, incl_mlt=true,
                                            incl_cdct=true, incl_latent=true,
                                            incl_deep=true, title="Flux budget")
            _assert_plot_output(out_path, plt_fl)

            out_path = joinpath(OUT_DIR, "agni_plot_flux_radonly.png")
            rm(out_path, force=true)
            plt_fl_rad = plotting.plot_fluxes(atmos, out_path;
                                                incl_eff=false, incl_mlt=false,
                                                incl_cdct=false, incl_latent=false,
                                                incl_deep=false, title="")
            _assert_plot_output(out_path, plt_fl_rad)

            out_path = joinpath(OUT_DIR, "agni_plot_vmr.png")
            rm(out_path, force=true)
            plt_vmr = plotting.plot_vmr(atmos, out_path)
            _assert_plot_output(out_path, plt_vmr)

            out_path = joinpath(OUT_DIR, "agni_plot_cloud.png")
            rm(out_path, force=true)
            plt_cld = plotting.plot_cloud(atmos, out_path; title="Cloud profile")
            _assert_plot_output(out_path, plt_cld)

            out_path = joinpath(OUT_DIR, "agni_plot_emission.png")
            rm(out_path, force=true)
            plt_emis = plotting.plot_emission(atmos, out_path)
            _assert_plot_output(out_path, plt_emis)

            out_path = joinpath(OUT_DIR, "agni_plot_contfunc1.png")
            rm(out_path, force=true)
            plt_cf1 = plotting.plot_contfunc1(atmos, out_path; cf_min=1e-7)
            _assert_plot_output(out_path, plt_cf1)

            out_path = joinpath(OUT_DIR, "agni_plot_contfunc2.png")
            rm(out_path, force=true)
            plt_cf2 = plotting.plot_contfunc2(atmos, out_path)
            _assert_plot_output(out_path, plt_cf2)

            out_path = joinpath(OUT_DIR, "agni_plot_tau.png")
            rm(out_path, force=true)
            plt_tau = plotting.plot_tau(atmos, out_path)
            _assert_plot_output(out_path, plt_tau)

            out_path = joinpath(OUT_DIR, "agni_plot_jacobian.png")
            rm(out_path, force=true)
            jac = reshape(collect(range(-5.0, 5.0, length=100)), 10, 10)
            pert = fill(true, 10)
            pert[2:2:end] .= false
            plt_jac = plotting.jacobian(jac, out_path; perturb=pert)
            _assert_plot_output(out_path, plt_jac)

            out_path = joinpath(OUT_DIR, "agni_plot_combined.png")
            rm(out_path, force=true)
            plt_combo = plotting.combined(plt_pt, plt_fl, plt_vmr, plt_ra, plt_cld, plt_jac, "integration diagnostics", out_path)
            _assert_plot_output(out_path, plt_combo)

            # Guard branches when radiance outputs are unavailable
            orig_is_out_lw = atmos.is_out_lw
            orig_is_out_sw = atmos.is_out_sw
            atmos.is_out_lw = false
            atmos.is_out_sw = false

            out_path = joinpath(OUT_DIR, "agni_plot_alb_skip.png")
            rm(out_path, force=true)
            @test plotting.plot_albedo(atmos, out_path) === nothing
            @test !isfile(out_path)

            out_path = joinpath(OUT_DIR, "agni_plot_emission_skip.png")
            rm(out_path, force=true)
            @test plotting.plot_emission(atmos, out_path) === nothing
            @test !isfile(out_path)

            out_path = joinpath(OUT_DIR, "agni_plot_contfunc1_skip.png")
            rm(out_path, force=true)
            @test plotting.plot_contfunc1(atmos, out_path) === nothing
            @test !isfile(out_path)

            out_path = joinpath(OUT_DIR, "agni_plot_contfunc2_skip.png")
            rm(out_path, force=true)
            @test plotting.plot_contfunc2(atmos, out_path) === nothing
            @test !isfile(out_path)

            out_path = joinpath(OUT_DIR, "agni_plot_tau_skip.png")
            rm(out_path, force=true)
            @test plotting.plot_tau(atmos, out_path) === nothing
            @test !isfile(out_path)

            atmos.is_out_lw = orig_is_out_lw
            atmos.is_out_sw = orig_is_out_sw
        end

        atmosphere.deallocate!(atmos)
    end



    # -------------
    # Test Rayleigh scattering
    # -------------
    @testset "rayleigh" begin
        tmp_surf        = 400.0    # Surface temperature [kelvin]
        toa_heating     = 1000.00    # Instellation flux [W m-2]
        p_surf          = 10.0    # bar
        theta           = 75.0
        mf_dict         = Dict([
                                ("H2O" , 0.6),
                                ("CO2" , 0.4),
                                ])
        spfile_name   = "$RES_DIR/spectral_files/Proudspire/64/Proudspire.sf"

        # Setup atmosphere
        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                                spfile_name,
                                toa_heating, 1.0, 0.0, theta,
                                tmp_surf,
                                gravity, radius,
                                nlev_centre, p_surf, p_top,
                                mf_dict, "",
                                flag_gcontinuum=true,
                                flag_rayleigh=true,
                                overlap_method="rorr",
                                real_gas=false
                        )
        atmosphere.allocate!(atmos,"$RES_DIR/stellar_spectra/sun.txt")
        atmosphere.calc_layer_props!(atmos)
        energy.radtrans!(atmos, true)
        energy.radtrans!(atmos, false)

        # check less than instellation
        @test atmos.flux_u_sw[1] < toa_heating

        # check that bolometric equals sum of total over bands
        val_e = sum(atmos.band_u_sw[1,:])
        val_o = atmos.flux_u_sw[1]
        @test isapprox(val_e, val_o; rtol=rtol)

        # check known value, for Proudspire/64 with resort-rebin overlap
        val_e = 55.01006
        val_o = atmos.flux_u_sw[20]
        test_check = isapprox(val_e, val_o; rtol=1e-3)
        if !test_check
            @error ("Expected value = $(val_e) W m-2\n Modelled value = $(val_o) W m-2")
        end
        atmosphere.deallocate!(atmos)
        @test test_check
    end



    # -------------
    # Test heating rate calculation
    # -------------
    @testset "total_fluxes" begin
        tmp_surf        = 2500.0    # Surface temperature [kelvin]
        toa_heating     = 1000.0    # Instellation flux [W m-2]
        p_surf          = 5.0     # bar
        theta           = 45.0
        mf_dict         = Dict([
                                ("H2O" , 1.0)
                                ])
        spfile_name   = "$RES_DIR/spectral_files/Oak/318/Oak.sf"

        # Setup atmosphere
        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                                spfile_name,
                                toa_heating, 1.0, 0.0, theta,
                                tmp_surf,
                                gravity, radius,
                                nlev_centre, p_surf, p_top,
                                mf_dict, "",
                                flag_gcontinuum=true,
                                flag_rayleigh=false,
                                overlap_method="ro",
                                thermo_functions=false,
                                real_gas=false
                        )
        atmosphere.allocate!(atmos,"$RES_DIR/stellar_spectra/sun.txt")
        setpt.isothermal!(atmos, 300.0)
        atmosphere.calc_layer_props!(atmos)
        atmos.flux_tot[:] .= 0.0
        energy.radtrans!(atmos, true)
        energy.radtrans!(atmos, false)
        atmos.flux_tot += atmos.flux_n
        energy.calc_hrates!(atmos)

        # from previous tests
        val_e = 6.3658225891529066
        val_o = atmos.heating_rate[atmos.nlev_c-10]
        test_check = isapprox(val_e, val_o; rtol=1e-3)
        if !test_check
            @error ("Expected value = $(val_e) K/day\n Modelled value = $(val_o) K/day")
        end
        @test test_check


        # -------------
        # Test flux calculation
        # -------------

        # evaluate
        energy.calc_fluxes!(atmos, radiative=true, convective=true, conductive=true, sens_heat=true, latent_heat=true, deep=true)

        # check that sum of flux components equals total flux
        val_e = atmos.flux_n + atmos.flux_cdct + atmos.flux_cdry + atmos.flux_l + atmos.flux_deep
        val_e[end] += atmos.flux_sens
        val_o = atmos.flux_tot
        for i in 1:atmos.nlev_c
            test_check = isapprox(val_e[i], val_o[i]; rtol=rtol)
            if !test_check
                @error ("At level $i: Expected value = $(val_e[i]) W m-2\n Modelled value = $(val_o[i]) W m-2")
            end
            @test test_check
        end

        # check against known value
        val_e = 8602.40387091133
        val_o = atmos.flux_tot[atmos.nlev_c-10]
        test_check = isapprox(val_e, val_o; rtol=1e-3)
        if !test_check
            @error ("Expected value = $(val_e) W m-2\n Modelled value = $(val_o) W m-2")
        end
        @test test_check

        # -------------
        # Transparent atmosphere solver (sol_type = 4)
        # -------------
        @info " "
        @info "Testing transparent solver (sol_type=4)"
        atmosphere.make_transparent!(atmos)
        atmos.target_olr = 5000.0
        solver.solve_transparent!(atmos; sol_type=4)
        val_e = atmos.target_olr
        val_o = atmos.flux_u_lw[1]
        test_check = isapprox(val_e, val_o; rtol=1e-3)
        if !test_check
            @error ("Expected value = $(val_e) W m-2\n Modelled value = $(val_o) W m-2")
        end
        @test test_check

        # -------------
        # Transparent atmosphere solver (sol_type = 3)
        # -------------
        atmosphere.make_transparent!(atmos)
        atmos.flux_int = 1200.0
        solver.solve_transparent!(atmos; sol_type=3)
        val_e = atmos.flux_int
        val_o = atmos.flux_tot[1]
        test_check = isapprox(val_e, val_o; rtol=1e-2, atol=0.5)
        if !test_check
            @error ("Expected value = $(val_e) W m-2\n Modelled value = $(val_o) W m-2")
        end
        @test test_check


        atmosphere.deallocate!(atmos)
    end

    # Greygas radiative transfer scheme
    @testset "greygas" begin

        atmos = _make_grey_atmos()

        energy.radtrans!(atmos, true)
        energy.radtrans!(atmos, false)

        # check that fluxes are finite
        @test all(isfinite.(atmos.flux_d_lw))
        @test all(isfinite.(atmos.flux_u_lw))
        @test all(isfinite.(atmos.flux_d_sw))

        # check that scattering is zero
        @test all(isapprox.(atmos.flux_u_sw, 0.0; rtol=0.0, atol=1e-12))

        # test that band fluxes consistent with bolometric fluxes
        @test isapprox(atmos.band_d_lw[1, 1], atmos.flux_d_lw[1]; rtol=0.0, atol=1e-12)
        @test isapprox(atmos.band_d_sw[1, 1], atmos.flux_d_sw[1]; rtol=0.0, atol=1e-12)

        atmosphere.deallocate!(atmos)
    end

    # -------------
    # Radiative effect of an aerosol whose optical properties are calculated at runtime with
    # Mie theory (SiO2 glass, r_eff = 1 μm). A dry adiabat is used so that a cloud aloft
    # emits at lower temperatures than the surface. Contract:
    #   - zero MMR reproduces the aerosol-free fluxes
    #   - fluxes remain finite and non-negative for all MMRs
    #   - reflected SW increases and OLR decreases monotonically with MMR (bright, cold cloud)
    #   - in the optically thin limit the flux perturbation is linear in MMR
    # -------------
    @testset "mie_aerosol_changes_fluxes_monotonically" begin
        spfile = "$RES_DIR/spectral_files/Proudspire/32/Proudspire.sf"
        aer = Dict("sio2" => Dict("method"=>"mie", "mmr"=>0.0, "nk_file"=>"SiO2_amorph",
                                    "r_eff"=>1e-6, "sigma_g"=>1.65))
        atmos = atmosphere.Atmos_t()
        @test atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, spfile,
                                1000.0, 1.0, 0.0, 45.0, 1500.0, gravity, radius,
                                40, 10.0, 1e-5, Dict("H2O"=>0.5, "CO2"=>0.5), "";
                                flag_aerosol=true, aerosol_species=aer,
                                flag_rayleigh=false, flag_gcontinuum=false,
                                real_gas=false, thermo_functions=false)
        @test atmosphere.allocate!(atmos, "$RES_DIR/stellar_spectra/sun.txt")
        @test atmos.aerosol_names == ["sio2"]
        @test atmos.aerosol_custom_types[atmosphere.AEROSOL_CUSTOM_TYPE0 + 1] == "sio2"
        @test size(atmos.aerosol_band_props["sio2"]) == (atmos.nbands, 3)
        setpt.dry_adiabat!(atmos)
        atmosphere.calc_layer_props!(atmos)

        function fluxes(mmr)
            fill!(atmos.aerosol_arr_l["sio2"], mmr)
            energy.radtrans!(atmos, true)
            energy.radtrans!(atmos, false)
            return (atmos.flux_u_lw[1], atmos.flux_u_sw[1], atmos.flux_d_sw[end])
        end

        # reference without aerosol: disable the aerosol flag entirely
        atmos.control.l_aerosol = false
        olr_clear, swu_clear, _ = fluxes(0.0)
        atmos.control.l_aerosol = true

        olr_0, swu_0, _ = fluxes(0.0)
        @test isapprox(olr_0, olr_clear; rtol=1e-10)
        @test isapprox(swu_0, swu_clear; rtol=1e-10, atol=1e-10)

        mmrs = [1e-8, 1e-7, 1e-6, 1e-5]
        res  = [fluxes(m) for m in mmrs]
        olr  = [r[1] for r in res]
        swu  = [r[2] for r in res]
        sws  = [r[3] for r in res]
        @test all(isfinite, olr) && all(isfinite, swu) && all(isfinite, sws)
        @test all(olr .> 0.0) && all(swu .>= 0.0) && all(sws .>= 0.0)
        @test all(diff(vcat(olr_0, olr)) .< 0.0)     # OLR decreases
        @test all(diff(vcat(swu_0, swu)) .> 0.0)     # reflection increases

        # Discrimination guard: the thickest cloud changes OLR by more than 1%
        @test (olr_0 - olr[end]) / olr_0 > 0.01

        # optically thin limit: doubling a tiny MMR doubles the perturbation
        olr_a, _, _ = fluxes(1e-11)
        olr_b, _, _ = fluxes(2e-11)
        @test isapprox((olr_0 - olr_b) / (olr_0 - olr_a), 2.0; rtol=0.02)

        atmosphere.deallocate!(atmos)
    end

    # -------------
    # A failure to calculate Mie optical properties (here, a material with a density but no
    # refractive index file) must make allocate! return false, rather than throw. Config
    # validation would normally catch this, so the material is changed after setup!.
    # -------------
    @testset "mie_failure_returns_false_from_allocate" begin
        spfile = "$RES_DIR/spectral_files/Proudspire/32/Proudspire.sf"
        aer = Dict("sio2" => Dict("method"=>"mie", "mmr"=>1e-6, "nk_file"=>"SiO2_amorph",
                                    "r_eff"=>1e-6, "sigma_g"=>1.65))
        atmos = atmosphere.Atmos_t()
        @test atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, spfile,
                                1000.0, 1.0, 0.0, 45.0, 1500.0, gravity, radius,
                                20, 10.0, 1e-5, Dict("H2O"=>0.5, "CO2"=>0.5), "";
                                flag_aerosol=true, aerosol_species=aer,
                                flag_rayleigh=false, real_gas=false, thermo_functions=false)
        @test !isfile(AGNI.aerosol_optics.nk_path("H2"))       # no refractive index data
        @test AGNI.density.condensate_rho("H2") > 0.0           # but a known density
        atmos.aerosol_optics["sio2"]["nk_file"] = "H2"
        ok = true
        logs, ok = Test.collect_test_logs() do
            atmosphere.allocate!(atmos, "$RES_DIR/stellar_spectra/sun.txt")
        end
        @test ok == false
        @test any(occursin("optical properties of aerosol 'sio2'", l.message)
                    for l in logs if l.level == Logging.Error)
    end

    # -------------
    # Water clouds require droplet data (block 10) in the spectral file, with the Pade
    # parametrisation for droplet type 5. A spectral file with block 10 removed must be
    # rejected at allocation, while the unmodified file is accepted (positive control).
    # -------------
    @testset "cloud_requires_droplet_block" begin
        tmpdir = mktempdir()
        spfile = "$RES_DIR/spectral_files/Proudspire/32/Proudspire.sf"

        # copy of the spectral file with block 10 stripped
        stripped = joinpath(tmpdir, "noblock10.sf")
        lines = readlines(spfile)
        keep = trues(length(lines))
        inblk = false
        for (i, l) in enumerate(lines)
            if startswith(l, "*BLOCK: TYPE =   10")
                inblk = true
            end
            if inblk
                keep[i] = false
                startswith(l, "*END") && (inblk = false)
            end
        end
        @test count(.!keep) > 0
        open(stripped, "w") do f
            write(f, join(lines[keep], "\n") * "\n")
        end
        cp(spfile*"_k", stripped*"_k"; force=true)

        for (sf, expect) in ((stripped, false), (spfile, true))
            atmos = atmosphere.Atmos_t()
            @test atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, sf,
                                    1000.0, 1.0, 0.0, 45.0, 300.0, gravity, radius,
                                    20, 1.0, 1e-5, Dict("H2O"=>0.1, "CO2"=>0.9), "";
                                    flag_cloud=true, flag_rayleigh=false,
                                    real_gas=false, thermo_functions=false)
            ok = with_logger(MinLevelLogger(current_logger(), Logging.Error+1)) do
                atmosphere.allocate!(atmos, "$RES_DIR/stellar_spectra/sun.txt")
            end
            @test ok == expect
            expect && atmosphere.deallocate!(atmos)
        end
        rm(tmpdir; force=true, recursive=true)
    end

    # Set up an atmosphere on Proudspire/32, loading all gases of the spectral file or only
    # those in vmr, and solve the radiative transfer on a log-linear T(p) profile
    function _named_gases_atmos(vmr, load_all; overlap="ee", cont=true, ray=true,
                                tmp_surf=1500.0, isothermal=false)
        atmos = atmosphere.Atmos_t()
        atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                          "$RES_DIR/spectral_files/Proudspire/32/Proudspire.sf",
                          1800.0, 0.375, 0.0, 48.19, tmp_surf, 9.81, 6.37e6,
                          30, 100.0, 1e-5, vmr, "";
                          flag_gcontinuum=cont, flag_rayleigh=ray, overlap_method=overlap,
                          real_gas=false, load_all_opacities=load_all) || error("setup failed")
        with_logger(MinLevelLogger(current_logger(), Logging.Error+1)) do
            atmosphere.allocate!(atmos, "$RES_DIR/stellar_spectra/sun.txt"; check_safe_gas=false)
        end || error("allocate failed")
        isothermal ? setpt.isothermal!(atmos, tmp_surf) : setpt.loglinear!(atmos, 300.0)
        atmosphere.calc_layer_props!(atmos)
        energy.radtrans!(atmos, true)
        energy.radtrans!(atmos, false)
        return atmos
    end

    # -------------
    # Loading only the gases of an H2O/CO2/N2 atmosphere removes the 11 absent gases of
    # Proudspire from each band, and the continua that involve them. The removed gases have
    # zero abundance, and H2O (the first-listed absorber in every band of Proudspire) is still
    # loaded, so the longwave and shortwave fluxes must equal those with all gases loaded, for
    # both equivalent extinction and random overlap with resorting and rebinning.
    # -------------
    @testset "named_gases_reproduce_all_gas_fluxes" begin
        vmr = Dict("H2O"=>0.1, "CO2"=>0.75, "N2"=>0.15)
        named = ["CO2", "H2O", "N2"]
        for (overlap, rt) in (("ee", 1e-8), ("rorr", 1e-6))
            A = _named_gases_atmos(vmr, true; overlap=overlap)
            B = _named_gases_atmos(vmr, false; overlap=overlap)
            @test A.load_all_opacities
            @test !B.load_all_opacities
            @test length(spectrum.absorbing_gas_names(A.spectrum, A.gas_soc_names)) == 14
            @test sort(spectrum.absorbing_gas_names(B.spectrum, B.gas_soc_names)) == named

            # every continuum kept in a band involves only named gases
            cont = B.spectrum.ContGen
            gas_names = B.gas_soc_names
            kept = [(gas_names[cont.index_cont_gas_1[cont.index_cont[j, b]]],
                     gas_names[cont.index_cont_gas_2[cont.index_cont[j, b]]])
                    for b in 1:B.nbands for j in 1:cont.n_band_cont[b]]
            @test !isempty(kept)
            @test all(g1 in named && g2 in named for (g1, g2) in kept)

            # Discrimination guard: absorbers and continua were removed from the bands
            nabs(x) = sum(x.spectrum.Gas.n_band_absorb[b] for b in 1:x.nbands)
            ncont(x) = sum(x.spectrum.ContGen.n_band_cont[b] for b in 1:x.nbands)
            @test nabs(B) < nabs(A) / 2
            @test ncont(B) < ncont(A) / 2

            # fluxes agree; recompute both bands in turn, since radtrans! overwrites them
            for lw in (true, false)
                energy.radtrans!(A, lw)
                energy.radtrans!(B, lw)
                FA = lw ? A.flux_u_lw : A.flux_u_sw
                FB = lw ? B.flux_u_lw : B.flux_u_sw
                @test all(isapprox.(FB, FA; rtol=rt, atol=1e-12))
            end

            # Discrimination guard: the atmosphere is optically thick in the longwave, so the
            # agreement above is not that of two transparent columns
            energy.radtrans!(A, true)
            @test A.flux_u_lw[1] < 0.9 * consts.σSB * 1500.0^4
            atmosphere.deallocate!(A)
            atmosphere.deallocate!(B)
        end
    end

    # -------------
    # Edge case: an atmosphere of He alone, which Proudspire does not contain. With only the
    # named gases, no absorber is loaded in any band; with all gases, every absorber has zero
    # abundance. Without continua or Rayleigh scattering the column is transparent, so in both
    # cases the OLR of an isothermal 1000 K atmosphere is that of a blackbody surface, σT⁴.
    # The 1e-4 tolerance covers the band integration of the Planck function (1.7e-5 here).
    # -------------
    @testset "named_gases_absent_from_file_leave_a_transparent_column" begin
        T = 1000.0
        A = _named_gases_atmos(Dict("He"=>1.0), true; cont=false, ray=false,
                               tmp_surf=T, isothermal=true)
        B = _named_gases_atmos(Dict("He"=>1.0), false; cont=false, ray=false,
                               tmp_surf=T, isothermal=true)
        @test isempty(spectrum.absorbing_gas_names(B.spectrum, B.gas_soc_names))
        @test sum(B.spectrum.Gas.n_band_absorb[b] for b in 1:B.nbands) == 0
        energy.radtrans!(A, true)
        energy.radtrans!(B, true)
        @test isapprox(A.flux_u_lw[1], consts.σSB * T^4; rtol=1e-4)
        @test isapprox(B.flux_u_lw[1], A.flux_u_lw[1]; rtol=1e-10)
        # Discrimination guard: a 1 % error in temperature would change σT⁴ by 4 %
        @test !isapprox(B.flux_u_lw[1], consts.σSB * (1.01*T)^4; rtol=1e-4)
        atmosphere.deallocate!(A)
        atmosphere.deallocate!(B)
    end

    # -------------
    # Chemistry needs every gas: setup! loads all gases when use_all_vols or use_all_gases is
    # set (as when FastChem is enabled), even if load_all_opacities is false. Without them, the
    # requested selection is kept (positive control).
    # -------------
    @testset "chemistry_flags_force_loading_all_gases" begin
        sf = "$RES_DIR/spectral_files/Proudspire/32/Proudspire.sf"
        vmr = Dict("H2O"=>0.1, "CO2"=>0.9)
        for (vols, gases, expect) in ((true, false, true), (false, true, true), (false, false, false))
            atmos = atmosphere.Atmos_t()
            @test atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, sf,
                                    1000.0, 1.0, 0.0, 45.0, 300.0, gravity, radius,
                                    20, 1.0, 1e-5, vmr, "";
                                    load_all_opacities=false, use_all_vols=vols,
                                    use_all_gases=gases, real_gas=false)
            @test atmos.load_all_opacities == expect
        end
    end

    # Sulfur vapour: only the share of the sulfur in S2 absorbs. The SO2 table takes the name S2.
    #    The reference has the setting off, the amount of S2 lowered by hand, and the layer
    #    masses of the first column, whose gravity falls less with height.
    @testset "sulfur_vapour_opacity" begin
        sf = "$RES_DIR/spectral_files/Proudspire/32/Proudspire.sf"
        function _column(on)
            atmos = atmosphere.Atmos_t()
            @test atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, sf, 1000.0, 1.0, 0.0, 45.0, 900.0,
                                    gravity, radius, 20, 10.0, 1e-3, Dict("S2" => 0.3, "N2" => 0.7), "";
                                    real_gas=false, sulfur_vapour=on)
            atmosphere.allocate!(atmos, "$RES_DIR/stellar_spectra/sun.txt")
            atmos.gas_soc_names = replace(atmos.gas_soc_names, "SO2" => "S2")
            @. atmos.tmpl = 900.0 * (atmos.pl / atmos.p_boa)^0.1
            @. atmos.tmp  = 900.0 * (atmos.p / atmos.p_boa)^0.1
            atmosphere.calc_layer_props!(atmos)
            return atmos
        end
        on, by_hand, all_S2 = _column(true), _column(false), _column(false)
        share = [sulfur.sulfur_split(on.tmp[i], on.p[i], 0.3)[2] for i in 1:on.nlev_c]
        @test maximum(share) < 0.9
        by_hand.gas_vmr["S2"] .*= share
        for a in (by_hand, all_S2)
            @test isapprox(a.layer_σ, on.layer_σ; rtol=0.01)
            a.layer_σ .= on.layer_σ
        end
        for a in (on, by_hand, all_S2)
            energy.radtrans!(a, true)
            energy.radtrans!(a, false)
        end
        for f in (:band_u_lw, :band_d_lw, :band_u_sw, :band_d_sw)
            @test all(isapprox.(getfield(on, f), getfield(by_hand, f); rtol=1e-6, atol=1e-9))
        end
        # all sulfur as S2 gives another flux
        @test !isapprox(on.flux_u_lw[1], all_S2.flux_u_lw[1]; rtol=1e-3)
        foreach(atmosphere.deallocate!, (on, by_hand, all_S2))
    end
end
