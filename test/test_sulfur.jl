# Contract of the option `sulfur_vapour`: the split of S2 into S2 to S8 (src/phys/sulfur.jl) and
#    each place that uses it, against a separate calculation from the tables of Rau et al. (1973).
using Test
using AGNI
using Logging
using NCDatasets

ROOT_DIR = abspath(joinpath(dirname(abspath(@__FILE__)),"../"))
OUT_DIR  = joinpath(ROOT_DIR,"out/")

# Separate calculation of the sulfur equilibrium for these tests. It shares no code or constant
#    with AGNI. Rows S2 to S8 of Tables 1 and 2 of Rau et al. (1973) in cal, kcal, mol, K, atm:
#    k, heat capacity a + 1e-3 b T + 1e5 c / T^2, enthalpy and entropy at 298.15 K
const RAU_TABLES = [ 2  8.540 0.280 -0.790 31.20  54.40
                     3 12.854 1.040 -1.554 33.81  64.39
                     4 19.092 0.783 -2.820 34.84  74.22
                     5 25.558 0.253 -3.771 26.14  73.74
                     6 31.580 0.120 -4.400 24.36  84.60
                     7 37.038 0.613 -4.723 27.17  97.41
                     8 42.670 0.860 -5.110 24.32 102.76 ]
const R_CAL = 8.314462618 / 4.184   # gas constant [cal K-1 mol-1]

# Where the rising function `f` passes `target`, by bisection between `lo` and `hi`
function bisect(f, target, lo, hi)
    for _ in 1:200
        mid = (lo + hi) / 2
        f(mid) > target ? (hi = mid) : (lo = mid)
    end
    return lo
end

# Enthalpy [cal mol-1] and entropy at 1 atm [cal K-1 mol-1] of the molecules S2 to S8
function sulfur_h_s(T)
    k, a, b, c, h0, s0 = eachcol(RAU_TABLES)
    h = @. 1e3h0 + a * (T - 298.15) + 1e-3b * (T^2 - 298.15^2) / 2 - 1e5c * (1/T - 1/298.15)
    s = @. s0 + a * log(T / 298.15) + 1e-3b * (T - 298.15) - 1e5c * (1/T^2 - 1/298.15^2) / 2
    return h, s
end

# Pressures of S2 to S8 [Pa] and true moles per model mole, from a bisection for ln p(S2)
function count_vapour(T, P, x)
    h, s = sulfur_h_s(T)
    k = RAU_TABLES[:, 1]
    lnK = @. -((h - T * s) - k / 2 * (h[1] - T * s[1])) / (R_CAL * T)
    pressures(y) = @. 101325.0 * exp(lnK + k / 2 * y)
    total(y) = sum(pressures(y) .* (1 .+ k ./ 2 .* (1 - x) / x))
    p = pressures(bisect(total, P, -200.0, log(P / 101325.0)))
    return p, P * x / sum(k ./ 2 .* p)
end

# Entropy of 1 model mole [cal K-1], for other gases with a constant heat capacity `cd`
function mixture_entropy(T, P, x, cd)
    p, n = count_vapour(T, P, x)
    s = sulfur_h_s(T)[2]
    S = sum(@. n * p / P * (s - R_CAL * log(p / 101325.0)))
    return x < 1 ? S + (1 - x) * (cd * log(T) - R_CAL * log((1 - x) * P / n)) : S
end

# dln(T)/dln(P) at constant entropy, by finite differences; `cd` in cal K-1 mol-1
function count_adiabat(T, P, x, cd; e=1e-4)
    dS_dlnP = mixture_entropy(T, P * exp(e), x, cd) - mixture_entropy(T, P * exp(-e), x, cd)
    dS_dlnT = mixture_entropy(T * exp(e), P, x, cd) - mixture_entropy(T * exp(-e), P, x, cd)
    return -dS_dlnP / dS_dlnT
end

# 1 + dln(n)/dln(T) by finite differences
function count_delta(T, P, x; e=1e-4)
    return 1 + log(count_vapour(T * exp(e), P, x)[2] / count_vapour(T * exp(-e), P, x)[2]) / 2e
end

# Pressure of sulfur vapour [Pa] that holds the mass `m` [kg m-2] at g = 10 m s-2, at most at saturation;
#    `p_o` and `μ_o` are the pressure [Pa] and the molar mass [kg mol-1] of the other gases together,
#    `μ_S` is the molar mass of S2
function ground_sulfur(T, m, p_o, μ_o, μ_S)
    function mass(lnp)
        w = sum(RAU_TABLES[:, 1] ./ 2 .* count_vapour(T, exp(lnp), 1.0)[1]) * μ_S
        return w / (w + p_o * μ_o) * (exp(lnp) + p_o) / 10.0
    end
    return min(sulfur.sulfur_saturation(T)[2], exp(bisect(mass, m, -60.0, 25.0)))
end

# Mass of the sulfur in the gas of a well-mixed column [kg m-2]
function gas_sulfur(atmos)
    return atmos.gas_vmr["S2"][end] * atmos.gas_dat["S2"].mmw / atmos.layer_μ[end] * atmos.p_boa / atmos.grav_surf
end

# Column of S2 and N2 (or `mf`) with the grey gas scheme
function sulfur_column(; x=0.3, mf=Dict("S2" => x, "N2" => 1 - x), T=900.0, p_surf=10.0, p_top=1e-2,
                         nlev=40, on=true, real_gas=false, check_safe_gas=true, kwargs...)
    atmos = atmosphere.Atmos_t()
    ok = atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, "greygas", 1000.0, 1.0, 0.0, 60.0,
                            T, 10.0, 6.37e6, nlev, p_surf, p_top, mf, "";
                            real_gas=real_gas, check_integrity=false, sulfur_vapour=on, kwargs...)
    ok || return nothing
    atmosphere.allocate!(atmos, ""; check_safe_gas) || return nothing
    fill!(atmos.tmp, T); fill!(atmos.tmpl, T)
    atmosphere.calc_layer_props!(atmos)
    return atmos
end

@testset "sulfur" begin

    # -------------
    # Constants of Rau et al. (1973) at 900 K by hand; 1 bar for 1 atm changes K_8 by 4 %
    # -------------
    @testset "equilibrium_constants" begin
        lnK = sulfur._thermo(900.0)[3]
        k = 2:8
        lnK_atm = [lnK[i] + (k[i] / 2 - 1) * log(101325.0) for i in 1:7]
        expected = (0.0, -1.371539181829997, -1.684485352212543, -1.683004100188242,
                    0.13931507937634954, 0.354851793980551, -0.013766732585591256)
        for i in 1:7
            @test isapprox(exp(lnK_atm[i]), exp(expected[i]); rtol=1e-6)
        end
    end

    # -------------
    # Moles, share of S2, delta and heat capacity against a second derivation with separate code
    # -------------
    @testset "split_reference_values" begin
        #         T [K]   P [Pa]  x      n                 share               delta              C_S [J/K]
        for r in (
            (900.0, 200000.0, 0.58, 0.73751151244588, 0.29529399829613, 3.2129632031021, 273.76045017538),
            (700.0, 50000.0, 0.3, 0.79821659952774, 0.039445105020384, 1.2370267066723, 50.264790030294),
            (1200.0, 5000000.0, 0.32, 0.95395982462812, 0.69216655234005, 1.4610916927765, 58.995577068545),
            (1700.0, 430000000.0, 0.32, 0.92235553124584, 0.50742801268029, 1.4036633252756, 40.028611811013),
            (1500.0, 100000.0, 0.3, 0.99875133788172, 0.98767412184979, 1.0053011112129, 11.578500823227),
            (800.0, 100000.0, 0.01, 0.99938237309386, 0.86525295140558, 1.0120169339313, 2.3584725083767),
            (500.0, 100.0, 0.4, 0.71597226994424, 0.0029152729540227, 1.1062881686782, 35.450480846611),
            (900.0, 200000.0, 1.0, 0.4274558163885, 0.14898545196187, 5.4560399147839, 335.40911307953),
        )
            n, share, δ, C_S = sulfur.sulfur_split(r[1], r[2], r[3])
            @test isapprox(n, r[4]; rtol=1e-9)
            @test isapprox(share, r[5]; rtol=1e-9)
            @test isapprox(δ, r[6]; rtol=1e-9)
            @test isapprox(C_S, r[7]; rtol=1e-9)
        end
    end

    # -------------
    # Limits of the split: no sulfur, a trace, only sulfur, cold gas, hot thin gas
    # -------------
    @testset "split_limits" begin
        @test sulfur.sulfur_split(900.0, 1e5, 0.0) == (1.0, 1.0, 1.0, 0.0)
        @test sulfur.sulfur_split(900.0, 1e5, -1e-9) == (1.0, 1.0, 1.0, 0.0)
        for T in (1.0, 150.0, 400.0, 900.0, 1313.0, 6000.0), P in (1e-5, 1e2, 1e5, 1e9), x in (1e-300, 1e-9, 0.5, 1.0)
            n, share, δ, C_S = sulfur.sulfur_split(T, P, x)
            @test 1 - 3x/4 - 1e-12 <= n <= 1    # between only S8 and only S2
            @test 0 < share <= 1
            @test isfinite(δ) && δ > 1 - 1e-9   # heat favours the smaller molecules
            @test isfinite(C_S) && C_S >= 0
        end
        # an amount whose inverse is no finite number is no sulfur; NaN stays NaN
        @test sulfur.sulfur_split(900.0, 1e5, 1e-310) == (1.0, 1.0, 1.0, 0.0)
        @test all(isnan, sulfur.sulfur_split(900.0, 1e5, NaN))
        # round-off above x = 1 counts as pure sulfur
        @test sulfur.sulfur_split(900.0, 1e5, nextfloat(1.0)) == sulfur.sulfur_split(900.0, 1e5, 1.0)
        # hot thin gas is only S2
        @test isapprox(sulfur.sulfur_split(3000.0, 100.0, 0.3)[1], 1.0; atol=1e-4)
    end

    # -------------
    # The adiabat keeps the entropy of the mixture. Without delta it is 0.021 and not 0.068 at 900 K.
    # -------------
    @testset "adiabat_entropy" begin
        cd = 35.0   # heat capacity of the other gases [J K-1 mol-1]
        for (T, P, x) in ((600.0, 5e3, 0.3), (700.0, 5e4, 0.3), (900.0, 2e5, 0.58), (900.0, 3e6, 0.3),
                          (1000.0, 3e7, 0.42), (1200.0, 5e6, 0.32), (1500.0, 1e5, 0.3), (1700.0, 4.3e8, 0.32))
            n, _, δ, C_S = sulfur.sulfur_split(T, P, x)
            grad = 8.314462618 * n * δ / ((1 - x) * cd + C_S)
            @test isapprox(grad, count_adiabat(T, P, x, cd / 4.184); rtol=1e-4)
        end
    end

    # -------------
    # Boiling point at 1 atm: 717.824 K (IPTS-68); `B` is the pressure times the fugacity coefficient
    # -------------
    @testset "boiling_point" begin
        psat(T) = sulfur.sulfur_saturation(T)[2] / sulfur._fugacity_coeff(T, sulfur._psat_liquid(T))
        @test isapprox(bisect(psat, 101325.0, 600.0, 900.0), 717.824; atol=1.0)
        # fugacity coefficients from the roots of the cubic equation in separate code; without the
        #    acentric factor they are 0.9 to 1.3 % larger from 1000 to 1262 K
        for (T, ϕ) in ((717.8, 0.9887690021), (1000.0, 0.9029892629), (1200.0, 0.7552327650), (1262.0, 0.6952729207))
            @test isapprox(sulfur._fugacity_coeff(T, sulfur._psat_liquid(T)), ϕ; rtol=1e-8)
            @test isapprox(sulfur.sulfur_saturation(T)[2], ϕ * sulfur._psat_liquid(T); rtol=1e-8)
        end
        # critical point
        @test isapprox(sulfur._psat_liquid(1313.0), 179.7 * 101325.0; rtol=1e-12)
    end

    # -------------
    # S6, S7 and S8 over the liquid: Detry et al. (1967), Table 1, p. 317 [atm]
    # -------------
    @testset "pressures_over_liquid" begin
        for (t, measured) in ((200.0, (5.50e-4, 3.28e-4, 1.89e-3)), (250.0, (3.60e-3, 2.63e-3, 1.02e-2)),
                              (300.0, (1.60e-2, 1.27e-2, 3.64e-2)), (350.0, (5.25e-2, 4.55e-2, 9.70e-2)),
                              (400.0, (1.37e-1, 1.26e-1, 2.14e-1)))
            T = t + 273.15
            A, B = sulfur.sulfur_saturation(T)
            n, share, _, _ = sulfur.sulfur_split(T, B, 1.0)
            p2 = share * A
            p = [exp(sulfur._thermo(T)[3][i] + (i + 1) / 2 * log(p2)) / 101325.0 for i in 5:7]
            @test isapprox(n, B / A; rtol=1e-10)
            for i in 1:3
                @test isapprox(p[i], measured[i]; rtol=0.10)
            end
        end
    end

    # -------------
    # Saturation: the solid, the numerical rise above 1263 K, and the largest mole fraction
    # -------------
    @testset "saturation" begin
        # continuous where the rules change, and rising with temperature
        for T in (389.5, 1263.0)
            @test isapprox(sulfur.sulfur_saturation(T - 1e-6)[1], sulfur.sulfur_saturation(T + 1e-6)[1]; rtol=1e-6)
            @test isapprox(sulfur.sulfur_saturation(T - 1e-6)[2], sulfur.sulfur_saturation(T + 1e-6)[2]; rtol=1e-6)
        end
        T = 200.0:0.5:1313.0
        for i in 1:2
            v = [sulfur.sulfur_saturation(t)[i] for t in T]
            @test all(diff(v) .> 0)
        end
        # heat of sublimation of S8 as in Zahnle et al. (2016) Eq. 4, 11800 K
        slope = log(sulfur.sulfur_saturation(380.0)[2] / sulfur.sulfur_saturation(300.0)[2]) / (1/300.0 - 1/380.0)
        @test isapprox(slope, 11800.0; rtol=1e-9)
        # 10000 bar at the critical temperature, as the S2 curve of `species.fade_sat_S2!`
        @test isapprox(sulfur.sulfur_saturation(1313.0)[1], 1e9; rtol=1e-9)

        # largest mole fraction
        @test sulfur.sulfur_max_vmr(1313.1, 1e9) == 1.0     # no liquid
        @test sulfur.sulfur_max_vmr(600.0, 5e3) == 1.0      # pressure below that of the vapour
        for (T, P) in ((450.0, 1e4), (600.0, 1e5), (717.8, 5e5), (900.0, 3e6), (1200.0, 2e7))
            x = sulfur.sulfur_max_vmr(T, P)
            p, n = count_vapour(T, P, x)
            B = sulfur.sulfur_saturation(T)[2]
            @test 0 < x < 1
            @test isapprox(sum(p), B; rtol=1e-6)
            @test isapprox(P * (1 - x) / n + B, P; rtol=1e-6)
        end
    end

    # -------------
    # Dew temperature: the inverse of the saturation, also for a gas of sulfur alone
    # -------------
    @testset "dew_temperature" begin
        for (P, x) in ((1e3, 1.0), (101325.0, 1.0), (1e6, 1.0), (1e5, 0.3), (3e6, 0.58))
            T = sulfur.sulfur_dew_temperature(P, x)
            @test isapprox(sum(count_vapour(T, P, x)[1]), sulfur.sulfur_saturation(T)[2]; rtol=1e-6)
        end

        # water in sulfur gas condenses where its true pressure is saturated, at any present temperature
        P, mf = 1e5, Dict("S2" => 0.5, "H2O" => 0.5)
        warm, cold = (sulfur_column(; mf=mf, T=T) for T in (900.0, 350.0))
        Tdew = atmosphere.dew_temperature(warm, "H2O", P, 20)
        @test Tdew == atmosphere.dew_temperature(cold, "H2O", P, 20)
        n = count_vapour(Tdew, P, 0.5)[2]
        @test n < 0.7
        @test isapprox(0.5 * P / n, species.get_Psat(warm.gas_dat["H2O"], Tdew); rtol=0.02)
    end

    # -------------
    # True pressure of a given amount of sulfur
    # -------------
    @testset "sulfur_pressure" begin
        @test sulfur.sulfur_pressure(900.0, 0.0) == 0.0
        @test isnan(sulfur.sulfur_pressure(900.0, NaN))
        for (T, P, x) in ((500.0, 1e3, 0.3), (900.0, 2e5, 0.58), (1500.0, 1e8, 1.0))
            p, n = count_vapour(T, P, x)
            @test isapprox(sulfur.sulfur_pressure(T, x * P / n), sum(p); rtol=1e-9)
        end
    end

    # -------------
    # Setting off, or on without sulfur: every layer property has the same bits
    # -------------
    @testset "no_sulfur_equal_bits" begin
        fields = (:layer_μ, :layer_cp, :layer_kc, :layer_ρ, :layer_Hp, :layer_thick, :r, :g)
        for mf in (Dict("S2" => 0.0, "N2" => 0.6, "H2O" => 0.4), Dict("N2" => 0.6, "H2O" => 0.4))
            off = sulfur_column(; mf=mf, on=false, real_gas=true)
            on  = sulfur_column(; mf=mf, on=true, real_gas=true)
            for f in fields
                @test all(getfield(on, f) .=== getfield(off, f))
            end
            @test all(on.layer_n .=== 1.0) && all(on.layer_δ .=== 1.0) && all(on.layer_S2 .=== 1.0)
        end
        # rain at the ground and aloft, and evaporation, without sulfur
        a_on, a_off = map((true, false)) do on
            a = sulfur_column(; mf=Dict("S2" => 0.0, "N2" => 0.62, "H2O" => 0.38), on=on, T=350.0, p_surf=1.2345678,
                                condensates=["H2O", "S2"], evap_efficiency=1.0, real_gas=true)
            @. a.tmp = 350.0 * (a.p / a.p_boa)^0.15
            chemistry._sat_surf!(a)
            chemistry._sat_aloft!(a)
            return a
        end
        @test a_on.p_boa < 1.2e5 && sum(a_on.cond_yield["H2O"]) > 0
        for f in (:p, :layer_μ, :layer_cp, :layer_ρ, :r)
            @test all(getfield(a_on, f) .=== getfield(a_off, f))
        end
        for g in ("N2", "H2O")
            @test all(a_on.gas_vmr[g] .=== a_off.gas_vmr[g])
            @test all(a_on.cond_yield[g] .=== a_off.cond_yield[g])
        end
        # with sulfur in the gas and the setting off, the gas stays S2
        off = sulfur_column(on=false)
        @test all(off.layer_n .=== 1.0) && all(off.layer_δ .=== 1.0) && all(off.layer_S2 .=== 1.0)
        @test isapprox(off.layer_ρ[end], off.p[end] * off.layer_μ[end] / (8.314462618 * 900.0); rtol=1e-12)
    end

    # -------------
    # Layer properties with sulfur against the separate calculation
    # -------------
    @testset "layer_properties" begin
        on  = sulfur_column(hydrograv_constg=true)
        off = sulfur_column(on=false, hydrograv_constg=true)
        @test all(on.layer_μ .=== off.layer_μ)  # mass of 1 mole of the stored gas

        e = 1e-4
        for i in (1, 20, 40)
            T, P = on.tmp[i], on.p[i]
            p, n = count_vapour(T, P, 0.3)
            @test isapprox(on.layer_n[i], n; rtol=1e-9)
            @test isapprox(on.layer_S2[i], p[1] * n / (0.3 * P); rtol=1e-9)
            @test isapprox(on.layer_δ[i], count_delta(T, P, 0.3); rtol=1e-6)
            @test isapprox(on.layer_ρ[i], P * on.layer_μ[i] / (n * 8.314462618 * T); rtol=1e-9)
            @test isapprox(atmosphere.true_mmw(on, i), on.layer_μ[i] / n; rtol=1e-9)
            @test isapprox(on.layer_Hp[i], off.layer_Hp[i] * n; rtol=1e-9)
            # heat capacity from the entropy of the mixture
            cd = species.get_Cp(on.gas_dat["N2"], T) * on.gas_dat["N2"].mmw / 4.184
            cp = (mixture_entropy(T * exp(e), P, 0.3, cd) - mixture_entropy(T * exp(-e), P, 0.3, cd)) / 2e * 4.184
            @test isapprox(on.layer_cp[i] * on.layer_μ[i], cp; rtol=1e-6)
        end

        # thickness of a column of fixed temperature: the integral of n R T / (mu g) dln(P)
        thick = sum(count_vapour(900.0, on.p[i], 0.3)[2] * off.layer_thick[i] for i in 1:on.nlev_c)
        @test isapprox(on.rl[1] - on.rl[end], thick; rtol=1e-6)
        @test on.rl[1] - on.rl[end] < 0.96 * (off.rl[1] - off.rl[end])
    end

    # -------------
    # Real gases keep their tables: only the volume of the sulfur changes
    # -------------
    @testset "real_gas_density" begin
        mf = Dict("S2" => 0.3, "H2O" => 0.7)
        on  = sulfur_column(; mf=mf, p_surf=500.0, real_gas=true)
        off = sulfur_column(; mf=mf, p_surf=500.0, real_gas=true, on=false)
        for i in (1, 40)
            n = count_vapour(900.0, on.p[i], 0.3)[2]
            dv = (n - 1) * 8.314462618 * 900.0 / on.p[i]    # change in volume of 1 model mole [m3]
            @test isapprox(on.layer_μ[i] / on.layer_ρ[i] - off.layer_μ[i] / off.layer_ρ[i], dv; rtol=1e-6)
        end
    end

    # -------------
    # Dry adiabat of the start profile keeps the entropy
    # -------------
    @testset "dry_adiabat" begin
        on = sulfur_column(nlev=300, T=1000.0, thermo_functions=false)
        @test setpt.dry_adiabat!(on)
        cd = species.get_Cp(on.gas_dat["N2"], 900.0) * on.gas_dat["N2"].mmw / 4.184
        # temperature with the entropy of the surface, by bisection
        S0 = mixture_entropy(1000.0, on.p_boa, 0.3, cd)
        for i in (1, 100, 200, 300)
            T_S0 = bisect(T -> mixture_entropy(T, on.p[i], 0.3, cd), S0, 100.0, 1100.0)
            @test isapprox(on.tmp[i], T_S0; rtol=5e-3)
        end
    end

    # -------------
    # Stability limit of the convection scheme: the entropy gradient of the mixture
    # -------------
    @testset "convection_gradient" begin
        for asymptotic in (true, false)
            on = sulfur_column(nlev=200, p_top=0.5, thermo_functions=false, mlt_asymptotic=asymptotic, Kzz_type=3)
            @. on.tmp  = 900.0 * (on.p / on.p_boa)^0.3      # steeper than any adiabat of this gas
            @. on.tmpl = 900.0 * (on.pl / on.p_boa)^0.3
            atmosphere.calc_layer_props!(on)
            @test energy.convect.convection!(on)
            cd = species.get_Cp(on.gas_dat["N2"], 900.0) * on.gas_dat["N2"].mmw / 4.184
            for i in (20, 100, 190)
                @test on.mask_c[i]
                # buoyancy of a parcel: its change in density is δ times its change in temperature
                T, P = on.tmpl[i], on.pl[i]
                δ = count_delta(T, P, 0.3)
                Hp = (on.layer_Hp[i] + on.layer_Hp[i-1]) / 2
                grad = 0.3 - (on.w_conv[i] / on.λ_conv[i])^2 * Hp / (on.gl[i] * δ)
                @test δ > (i == 190 ? 1.4 : 1.0)
                # mixing of tracers goes with the cube root of the buoyancy flux
                μ = sum(on.layer_μ[j] / count_vapour(on.tmp[j], on.p[j], 0.3)[2] for j in i-1:i) / 2
                ρcp = sum(on.layer_ρ[i-1:i] .* on.layer_cp[i-1:i]) / 2
                Kzz = Hp / 3 * (on.λ_conv[i] / Hp)^(4/3) * cbrt(8.314462618 * on.flux_cdry[i] * δ / (μ * ρcp))
                @test isapprox(on.Kzz[i], Kzz; rtol=5e-3)
                @test isapprox(grad, count_adiabat(T, P, 0.3, cd); rtol=2e-3)
            end
        end
    end

    # -------------
    # Sulfur rain aloft: the sulfur that stays has the pressure of the saturated vapour
    # -------------
    @testset "rain_aloft" begin
        on = sulfur_column(condensates=["S2"], nlev=60)
        @. on.tmp = 900.0 * (on.p / on.p_boa)^0.12
        @. on.tmpl = 900.0 * (on.pl / on.p_boa)^0.12
        μ_0 = on.layer_μ[end]
        chemistry.calc_composition!(on, false, false, true)
        rain = findall(on.gas_sat["S2"] .& (on.cond_yield["S2"] .> 0))
        @test length(rain) > 10
        @test !on.gas_sat["S2"][end]
        for i in rain
            x = on.gas_vmr["S2"][i]
            p, n = count_vapour(on.tmp[i], on.p[i], x)
            @test isapprox(sum(p), sulfur.sulfur_saturation(on.tmp[i])[2]; rtol=1e-6)
            @test isapprox(on.layer_n[i], n; rtol=1e-6)
            @test isapprox(on.gas_vmr["N2"][i], 1 - x; rtol=1e-9)
        end

        # mass of the rain: the sulfur that a layer loses, per mass of its first composition. The
        #    rain changes the height and so the gravity of the layer a little.
        for i in rain
            x_0 = i == on.nlev_c ? 0.3 : min(0.3, minimum(on.gas_vmr["S2"][i+1:end]))
            lost = on.gas_dat["S2"].mmw * on.p[i] * (x_0 - on.gas_vmr["S2"][i])
            @test isapprox(on.cond_yield["S2"][i], lost / (on.g[i] * μ_0); rtol=1e-3)
        end

        # rain that evaporates fills a layer to the same limit
        wet = sulfur_column(condensates=["S2"], nlev=60, evap_efficiency=1.0)
        wet.tmp .= on.tmp; wet.tmpl .= on.tmpl
        chemistry.calc_composition!(wet, false, false, true)
        wetted = findall(wet.cond_yield["S2"] .< 0)
        @test !isempty(wetted)
        i = first(wetted)   # the highest dry layer gets more rain than it can hold
        @test isapprox(wet.gas_vmr["S2"][i], sulfur.sulfur_max_vmr(wet.tmp[i], wet.p[i]); rtol=1e-6)
        @test wet.gas_vmr["S2"][i] > on.gas_vmr["S2"][i]

        # sulfur rain evaporates in a dry layer at 1250 K, but not above 1263 K, where the
        #    condensation of sulfur fades out
        for (T_low, evaporates) in ((1250.0, true), (1280.0, false))
            hot = sulfur_column(condensates=["S2"], p_surf=100.0, nlev=60, evap_efficiency=1.0)
            @. hot.tmp = ifelse(hot.p < 0.5 * hot.p_boa, 600.0, T_low)
            chemistry.calc_composition!(hot, false, false, true)
            @test any(hot.cond_yield["S2"] .> 0)
            @test any(hot.cond_yield["S2"][hot.tmp .> 1000.0] .< 0) == evaporates
        end
    end

    # -------------
    # Dew point of water in sulfur gas: x P / n, not x P, reaches the saturation pressure
    # -------------
    @testset "water_in_sulfur" begin
        for T in (350.0, 380.0, 420.0)
            # 0.7 P is below the saturation pressure at the ground, 0.7 P / n above it
            P = 1.38 * species.get_Psat(sulfur_column(mf=Dict("H2O" => 1.0)).gas_dat["H2O"], T)
            on = sulfur_column(; mf=Dict("S2" => 0.3, "H2O" => 0.7), condensates=["H2O"], T=T,
                                p_surf=P/1e5, p_top=P/1.2e5, nlev=15)
            # colder aloft, so that each layer rains out
            @. on.tmp = T * (on.p / on.p_boa)^0.15
            chemistry.calc_composition!(on, false, false, true)
            for i in (1, 8, 15)
                x_w = on.gas_vmr["H2O"][i]
                n = count_vapour(on.tmp[i], on.p[i], 1 - x_w)[2]
                @test on.gas_sat["H2O"][i]
                @test n < 0.8
                @test isapprox(x_w * on.p[i] / n, species.get_Psat(on.gas_dat["H2O"], on.tmp[i]); rtol=1e-6)
                # the cold trap leaves each layer the water of the layer below
                x_0 = i == 15 ? 0.7 : on.gas_vmr["H2O"][i+1]
                μ_0 = 0.3 * on.gas_dat["S2"].mmw + 0.7 * on.gas_dat["H2O"].mmw
                rain = on.gas_dat["H2O"].mmw * on.p[i] * (x_0 - x_w) / (on.g[i] * μ_0)
                @test isapprox(on.cond_yield["H2O"][i], rain; rtol=1e-3)
            end
        end
    end

    # -------------
    # Water that evaporates fills a layer of sulfur gas to x P / n at the saturation pressure
    # -------------
    @testset "water_evaporates_in_sulfur" begin
        on = sulfur_column(; mf=Dict("S2" => 0.3, "H2O" => 0.7), condensates=["H2O"], T=430.0,
                            p_surf=4.0, p_top=0.4, nlev=30, evap_efficiency=1.0)
        @. on.tmp = 430.0 * (on.p / on.p_boa)^0.12
        chemistry.calc_composition!(on, false, false, true)
        wetted = findall(on.cond_yield["H2O"] .< 0)
        @test !isempty(wetted)
        i = first(wetted)   # the highest dry layer gets more rain than it can hold
        x = on.gas_vmr["H2O"][i]
        p_sat = species.get_Psat(on.gas_dat["H2O"], on.tmp[i])
        n_0, n = (count_vapour(on.tmp[i], on.p[i], y)[2] for y in (0.3, 1 - x))
        @test n_0 < 0.8
        @test isapprox(x * on.p[i] / n_0, p_sat; rtol=1e-6)     # the limit has the n of the dry layer
        @test 0.95p_sat < x * on.p[i] / n < p_sat
    end

    # -------------
    # Ground: sulfur rain leaves the other gases at their pressure and sulfur at saturation
    # -------------
    @testset "rain_at_ground" begin
        on = sulfur_column(condensates=["S2"], p_surf=100.0, x=0.4)
        p, n = count_vapour(900.0, 1e7, 0.4)
        B = sulfur.sulfur_saturation(900.0)[2]
        other = 1e7 * 0.6 / n
        @test sum(p) > 1.5B
        @test chemistry._sat_surf!(on)
        @test isapprox(on.p_boa, other + B; rtol=1e-6)
        x = on.gas_vmr["S2"][end]
        @test isapprox(sum(on.gas_vmr[g][end] for g in on.gas_names), 1.0; rtol=1e-9)
        @test isapprox(sum(count_vapour(900.0, on.p_boa, x)[1]), B; rtol=1e-6)
        # sulfur in the gas and the liquid is the sulfur of the start [kg m-2]
        sulfur_mass(y, P) = P / 10.0 * y * on.gas_dat["S2"].mmw / (y * on.gas_dat["S2"].mmw + (1 - y) * on.gas_dat["N2"].mmw)
        @test isapprox(sulfur_mass(x, on.p_boa) + on.ocean_tot["S2"], sulfur_mass(0.4, 1e7); rtol=1e-9)

        # a gas of sulfur alone keeps its mass, also where almost all of it freezes
        for (T, p_surf) in ((900.0, 100.0), (900.0, 12.0), (200.0, 100.0))
            pure = sulfur_column(mf=Dict("S2" => 1.0), condensates=["S2"], T=T, p_surf=p_surf, check_safe_gas=false)
            @test chemistry._sat_surf!(pure)
            @test isapprox(pure.p_boa / 10.0 + pure.ocean_tot["S2"], p_surf * 1e4; rtol=1e-9)
            @test isapprox(pure.gas_vmr["S2"][end], 1.0; rtol=1e-12)
        end

        # liquid sulfur evaporates to saturation, or until none is left; the sulfur of the start remains
        for (gas, ocean, left) in (("N2", 100.0, false), ("N2", 1e6, true), ("H2", 100.0, false), ("H2", 1e6, true))
            wet = sulfur_column(mf=Dict("S2" => 0.01, gas => 0.99), condensates=["S2"], T=650.0, p_surf=1.0)
            column() = wet.gas_vmr["S2"][end] * wet.gas_dat["S2"].mmw / wet.layer_μ[end] * wet.p_boa / 10.0
            m_0 = column()
            wet.ocean_ini["S2"] = wet.ocean_tot["S2"] = ocean
            @test chemistry._sat_surf!(wet)
            @test isapprox(column() + wet.ocean_tot["S2"], m_0 + ocean; rtol=1e-9)
            p_S = sum(count_vapour(650.0, wet.p_boa, wet.gas_vmr["S2"][end])[1])
            @test left ? isapprox(p_S, sulfur.sulfur_saturation(650.0)[2]; rtol=1e-6) : p_S < 0.9 * sulfur.sulfur_saturation(650.0)[2]
            @test left == (wet.ocean_tot["S2"] > 1e-3)
        end

        # Water rain changes the mean molar mass, and the sulfur pressure keeps the sulfur mass. Sulfur
        #    begins to condense near 460 K; the 2 temperatures around it have the same state
        for gas in ("H2", "N2", "CO2"), T in (440.0, 459.876, 459.877, 470.0, 520.0), c in (["H2O"], ["H2O", "S2"], ["S2", "H2O"])
            mf = Dict("S2" => 1e-4, "H2O" => 0.89991, gas => 0.09999)
            rain = sulfur_column(; mf, condensates=c, T=T, p_surf=60.0, check_safe_gas=false)
            m_0 = gas_sulfur(rain)
            p_o = 6e6 * mf[gas] / count_vapour(T, 6e6, 1e-4)[2]
            p_w = species.get_Psat(rain.gas_dat["H2O"], T)
            @test chemistry._sat_surf!(rain)
            @test rain.ocean_tot["H2O"] > 0
            @test isapprox(gas_sulfur(rain) + rain.ocean_tot["S2"], m_0; rtol=1e-9)
            μ_o = (p_o * rain.gas_dat[gas].mmw + p_w * rain.gas_dat["H2O"].mmw) / (p_o + p_w)
            p_S = ground_sulfur(T, m_0, p_o + p_w, μ_o, rain.gas_dat["S2"].mmw)
            if "S2" in c
                @test isapprox(rain.p_boa, p_o + p_w + p_S; rtol=1e-9)
                @test isapprox(sum(count_vapour(T, rain.p_boa, rain.gas_vmr["S2"][end])[1]), p_S; rtol=1e-6)
            end
            # exactly 0 where the gas holds all sulfur, because the log and the ocean depth read it
            liquid = "S2" in c && p_S == sulfur.sulfur_saturation(T)[2]
            @test liquid ? rain.ocean_tot["S2"] > 1e-9 * m_0 : iszero(rain.ocean_tot["S2"])
        end

        # a trace of liquid evaporates in full, also with no sulfur in the gas of the start
        for ocean in (1e-15, 1e-6)
            trace = sulfur_column(mf=Dict("S2" => 0.0, "N2" => 1.0), condensates=["S2"], T=650.0, p_surf=1.0)
            trace.ocean_ini["S2"] = trace.ocean_tot["S2"] = ocean
            @test chemistry._sat_surf!(trace)
            @test isapprox(gas_sulfur(trace), ocean; rtol=1e-9)
            @test iszero(trace.ocean_tot["S2"])
        end

        # mole fractions that do not sum to 1 give the sulfur of the same column with a sum of 1
        part = sulfur_column(mf=Dict("S2" => 0.4, "N2" => 0.59), condensates=["S2"], p_surf=100.0)
        chemistry.restore_composition!(part)
        @test isapprox(sum(part.gas_vmr[g][end] for g in part.gas_names), 0.99; rtol=1e-12)
        m_0 = gas_sulfur(part)
        @test chemistry._sat_surf!(part)
        @test part.ocean_tot["S2"] > 0.1m_0
        @test isapprox(gas_sulfur(part) + part.ocean_tot["S2"], m_0; rtol=1e-9)

        # a dry surface without liquid does not change
        dry = sulfur_column(condensates=["S2"], p_surf=1.0)
        chemistry._sat_surf!(dry)
        @test isapprox(dry.p_boa, 1e5; rtol=1e-12)
        @test isapprox(dry.gas_vmr["S2"][end], 0.3; rtol=1e-12)
        @test iszero(dry.ocean_tot["S2"])
    end

    # -------------
    # Places that need the true molar mass
    # -------------
    @testset "true_molar_mass" begin
        on  = sulfur_column()
        off = sulfur_column(on=false)
        n = count_vapour(900.0, on.p[end], 0.3)[2]
        # sensible heat: density of the gas
        for a in (on, off)
            a.tmp_surf = 910.0
            energy.sensible!(a)
        end
        @test isapprox(on.flux_sens / on.layer_cp[end], off.flux_sens / off.layer_cp[end] / n *
                                        energy.eval_exchange_coeff(on.r[end] - on.rp, on.surf_roughness) /
                                        energy.eval_exchange_coeff(off.r[end] - off.rp, off.surf_roughness); rtol=1e-9)
        # mean particle mass at the exobase
        @test isapprox(diagnostics._mfp_over_H(on, 1)[3], on.layer_μ[1] / on.layer_n[1] / 6.02214076e23; rtol=1e-8)
        # collisions at the exobase: all sulfur molecules have the diameter of S2
        n_1 = on.layer_n[1]
        σ(gas) = pi * on.gas_dat[gas].particle_d^2
        @test isapprox(diagnostics._mfp_over_H(on, 1)[2], (0.7 / n_1) * σ("N2") + (1 - 0.7 / n_1) * σ("S2"); rtol=1e-9)
        # molar mass at the pressure that a transit probes
        cool = sulfur_column(T=600.0)
        atmosphere.calc_observed_rho!(cool)
        n_t = count_vapour(600.0, cool.transspec_p, 0.3)[2]
        @test n_t < 0.85
        @test isapprox(cool.transspec_μ, cool.layer_μ[1] / n_t; rtol=0.01)
        # line-by-line profile: true mole fractions [ppmv], S2 without S3 to S8, less sulfur higher up
        @. on.tmpl = 900.0 * (on.pl / on.p_boa)^0.13
        @. on.gas_vmr["S2"] = 0.3 * (on.p / on.p_boa)^0.1
        @. on.gas_vmr["N2"] = 1 - on.gas_vmr["S2"]
        mkpath(on.rfm_work)
        rfm.write_profile(on)
        text = read(joinpath(on.rfm_work, "profile.atm"), String)
        values_of(gas) = parse.(Float64, split(split(split(text, "*$gas [ppmv]\n")[2], "*")[1]))
        for i in 1:on.nlev_l        # level counted from the ground; the level at the top has the gas of layer 1
            T, P = reverse(on.tmpl)[i], reverse(on.pl)[i]
            x = on.gas_vmr["S2"][max(on.nlev_l - i, 1)]
            p, n_i = count_vapour(T, P, x)
            @test isapprox(values_of("N2")[i], 1e6 * (1 - x) / n_i; rtol=1e-6)
            @test isapprox(values_of("S2")[i], 1e6 * p[1] / P; rtol=1e-6)
        end
        # dew point of sulfur in a prescribed profile
        cold = sulfur_column(T=500.0)
        @test setpt.saturation!(cold, "S2")
        i = 20
        @test isapprox(sulfur.sulfur_max_vmr(cold.tmp[i], cold.p[i]), 0.3; rtol=0.02)
    end

    # -------------
    # Solved grey column: with the reactions it convects and loses more heat, at the same flux on each level
    # -------------
    @testset "solved_column" begin
        on, off = (sulfur_column(; on=on, x=0.58, T=1200.0, p_surf=100.0, nlev=30) for on in (true, false))
        for atmos in (on, off)
            @test AGNI.solver.solve_energy.solve_energy!(atmos; sol_type=1, conduct=false, sens_heat=false, latent=false,
                                                rainout=false, oceans=false, modplot=0, save_frames=false)
            @test maximum(abs.(atmos.flux_tot .- atmos.flux_tot[1])) < 0.01 * atmos.flux_tot[1]
        end
        @test maximum(on.flux_cdry) > 0.5 * on.flux_tot[1]
        @test maximum(off.flux_cdry) == 0.0
        @test on.flux_tot[1] > 1.5 * off.flux_tot[1]
    end

    # -------------
    # Prescribed profile: solved without the latent heat, and the log says so if sulfur can condense
    # -------------
    @testset "prescribed_profile" begin
        for condensates in (["S2"], String[])
            atmos = sulfur_column(; condensates)
            logs, ok = Test.collect_test_logs() do
                AGNI.solver.solve_prescribed!(atmos; sol_type=1, atm_type=2)
            end
            @test ok
            @test all(iszero, atmos.flux_l)
            warned = any(occursin("latent heat", l.message) for l in logs if l.level == Logging.Warn)
            @test warned == !isempty(condensates)
            @test !any(l.level == Logging.Error for l in logs)
        end

        # a list of condensates with S2 has no effect in a gas without sulfur
        flux_l = map((true, false)) do on
            water = sulfur_column(; on, mf=Dict("S2" => 0.0, "N2" => 0.62, "H2O" => 0.38), condensates=["H2O", "S2"],
                                        T=350.0, p_surf=1.2345678)
            setpt.dry_adiabat!(water)
            chemistry.calc_composition!(water, true, false, true)
            @test AGNI.solver.solve_prescribed!(water; sol_type=1, atm_type=2)
            copy(water.flux_l)
        end
        @test maximum(abs, flux_l[1]) > 0
        @test flux_l[1] == flux_l[2]
    end

    # -------------
    # Combinations that would lose atoms or count heat twice are refused
    # -------------
    @testset "refused_settings" begin
        # without sulfur the option has no effect, so nothing is refused
        @test !isnothing(sulfur_column(mf=Dict("N2" => 1.0), mlt_criterion='l'))
        @test isnothing(sulfur_column(mf=Dict("S2" => 0.3, "S8" => 0.1, "N2" => 0.6)))
        for x_8 in (-0.01, NaN, Inf)
            @test isnothing(sulfur_column(mf=Dict("S2" => 0.3, "S8" => x_8, "N2" => 0.7)))
        end
        @test isnothing(sulfur_column(mlt_criterion='l'))
        # the larger molecules can be in the list of gases with a mole fraction of 0
        @test !isnothing(sulfur_column(use_all_vols=true))
        @test !isnothing(sulfur_column(mf=Dict("S2" => 0.3, "S8" => 0.1, "N2" => 0.6), on=false))
        on = sulfur_column(condensates=["S2"])
        @test !energy.latent!(on)
        on.flag_fastchem = true
        @test chemistry._chem_gas!(on, true) == 1
        # latent heat of the other gases stays available
        water = sulfur_column(; mf=Dict("S2" => 0.3, "H2O" => 0.7), condensates=["H2O"])
        @test energy.latent!(water)
    end

    # -------------
    # Output file: moles, share of S2 and the true molar mass
    # -------------
    @testset "output_file" begin
        for on in (true, false)
            atmos = sulfur_column(on=on)
            fname = joinpath(mktempdir(), "sulfur.nc")
            save.write_ncdf(atmos, fname)
            Dataset(fname, "r") do ds
                n = on ? count_vapour(900.0, atmos.p[7], 0.3)[2] : 1.0
                @test isapprox(ds["sulfur_n"][7], n; rtol=1e-9)
                @test ds["sulfur_S2"][:] == atmos.layer_S2
                @test isapprox(ds["mmw"][7], atmos.layer_μ[7] / n; rtol=1e-9)
            end
        end
    end
end
