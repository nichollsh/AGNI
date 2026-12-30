using Test
using AGNI

ROOT_DIR = abspath(joinpath(dirname(abspath(@__FILE__)),"../"))
RES_DIR  = joinpath(ROOT_DIR,"res/")
OUT_DIR  = joinpath(ROOT_DIR,"out/")

const DH_GRAVITY = 10.0
const DH_RADIUS = 1.0e7

function _make_greygas_atmos(; instellation::Float64=1000.0,
                               nlev_c::Int=30,
                               p_surf::Float64=10.0,
                               p_top::Float64=1e-6)
    atmos = atmosphere.Atmos_t()
    mf_dict = Dict([("N2", 1.0)])

    ok = atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR,
                            "greygas",
                            instellation, 1.0, 0.0, 0.0,
                            300.0,
                            DH_GRAVITY, DH_RADIUS,
                            nlev_c, p_surf, p_top,
                            mf_dict, "";
                            real_gas=false,
                            thermo_functions=false,
                            flag_rayleigh=false,
                            flag_cloud=false)
    ok || error("Failed to setup greygas atmosphere for deep heating tests")

    ok = atmosphere.allocate!(atmos, ""; check_safe_gas=false)
    ok || error("Failed to allocate greygas atmosphere for deep heating tests")

    return atmos
end

@testset "deep_heating" begin
    # Both weighting methods should recover the prescribed flux
    @testset "normalisation_preserves_prescribed_flux" begin
        atmos = _make_greygas_atmos()
        for method in ("pressure", "mass")

            @test atmosphere.set_deep_heating!(
                atmos, 1.0e5, 4.0,
                0.0, 10.0,
                method, "clamp", "abs"
            )

            @test energy.calc_fluxes!(atmos; deep=true)

            @test isapprox(atmos.flux_deep[end], 0.0; atol=1e-12)

            @test isapprox(-atmos.flux_deep[1], 10.0;
                            rtol=1e-10, atol=1e-12)

            @test all(isfinite, atmos.flux_deep)

            # Positive atmospheric heating must give a positive energy source
            @test isapprox(sum(atmos.flux_dif), 10.0;
                            rtol=1e-10, atol=1e-12)

            # Check the weighting used by each method
            z = log10.(atmos.p ./ 1.0e5) ./ 4.0
            G = exp.(-0.5 .* z.^2)

            divisor = method == "pressure" ? atmos.p : atmos.g
            w = G .* diff(atmos.pl) ./ divisor

            @test isapprox(diff(atmos.flux_deep),
                            10.0 .* w ./ sum(w);
                            rtol=1e-10, atol=1e-12)

            # Zero flux must clear the previous profile
            atmos.deepheat_flux_abs = 0.0
            @test energy.deep_heating!(atmos)
            @test all(iszero, atmos.flux_deep)

        end

        atmosphere.deallocate!(atmos)
    end

    @testset "narrow_gaussian" begin
        atmos = _make_greygas_atmos(nlev_c=15, p_surf=1e3, p_top=1e-10)

        # Centre the Gaussian between two widely spaced levels
        j = argmax(diff(log10.(atmos.p)))
        Pmid = sqrt(atmos.p[j] * atmos.p[j+1])

        for method in ("pressure", "mass")
            ok = atmosphere.set_deep_heating!(atmos,
                                            Pmid, 0.01,
                                            0.0, 7.0,
                                            method, "clamp", "abs")
            @test ok
            @test energy.deep_heating!(atmos)
            @test all(isfinite, atmos.flux_deep)
            @test isapprox(-atmos.flux_deep[1], 7.0; atol=1e-10)
            @test iszero(atmos.flux_deep[end])
        end

        atmosphere.deallocate!(atmos)
    end

    @testset "mass_norm_rel" begin
        atmos = _make_greygas_atmos(instellation=1000.0)

        ok = atmosphere.set_deep_heating!(atmos,
                                            1.0e5, 0.7,
                                            0.1, 0.0,
                                            "mass", "clamp", "rel")
        @test ok

        @test energy.deep_heating!(atmos)
        @test isapprox(atmos.flux_deep[1], -100.0; rtol=1e-6, atol=1e-8)
        @test all(diff(atmos.flux_deep) .>= 0.0)
        @test iszero(atmos.flux_deep[end])

        atmosphere.deallocate!(atmos)
    end

    @testset "boundary_flux_abs" begin
        atmos = _make_greygas_atmos(instellation=500.0)

        ok = atmosphere.set_deep_heating!(atmos,
                                            1.0e9, 0.5,
                                            0.0, 250.0,
                                            "pressure", "boundary_flux", "abs")
        @test ok

        energy.calc_fluxes!(atmos; deep=true)
        @test all(iszero, atmos.flux_dif)
        @test all(isapprox.(atmos.flux_deep, -250.0; rtol=0.0, atol=1e-10))

        diff = atmos.flux_deep .- atmos.flux_tot
        @test all(isapprox.(diff, 0.0; atol=1e-10))

        atmosphere.deallocate!(atmos)
    end

    @testset "power_off" begin
        atmos = _make_greygas_atmos(instellation=800.0)

        ok = atmosphere.set_deep_heating!(atmos,
                                            1.0e5, 0.5,
                                            1.0, 999.0,
                                            "mass", "clamp", "off")
        @test ok

        energy.deep_heating!(atmos)
        @test all(atmos.flux_deep .== 0.0)

        atmosphere.deallocate!(atmos)
    end
end
