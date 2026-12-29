using Test
using AGNI
using Random

# Moist convection, from `src/phys/moist.jl` and the option `mlt_moist` of `convection!`:
#    a rising parcel conserves energy and vapour, it is dry until it saturates, and its water,
#    velocity and flux match an independent calculation. The option does nothing when off.

ROOT_DIR = abspath(joinpath(dirname(abspath(@__FILE__)), "../"))
OUT_DIR  = joinpath(ROOT_DIR, "out/")

const R_GAS  = AGNI.consts.R_gas
const lift_parcel = AGNI.moist.lift_parcel

# Gas mixtures: mole fractions, temperature [K] and pressure [bar] of the lowest cell
const MIXTURES = Dict(
    "steam in N2"               => (Dict("H2O"=>0.08, "N2"=>0.92), 315.0, 1.0),
    "steam in H2 and CO2"       => (Dict("H2O"=>0.25, "H2"=>0.45, "CO2"=>0.3), 420.0, 10.0),
    "steam in H2 and CO2, hot"  => (Dict("H2O"=>0.45, "H2"=>0.25, "CO2"=>0.3), 500.0, 40.0),
)

# Mixtures in which several gases condense, one after the other or at the same time
const SEVERAL = Dict(
    "H2O and NH3" => (Dict("H2O"=>0.01, "NH3"=>0.03, "H2"=>0.80, "He"=>0.16), ["NH3", "H2O"], 340.0, 20.0),
    "CO2 and H2S" => (Dict("CO2"=>0.02, "H2S"=>0.02, "H2"=>0.78, "He"=>0.18), ["CO2", "H2S"], 230.0, 30.0),
    "S2 and H2O"  => (Dict("S2"=>0.002, "H2O"=>0.60, "H2"=>0.398), ["S2", "H2O"], 720.0, 10.0),
)

# Allocated grey-gas column, which needs no spectral files
function _moist_column(mix::Dict, tmp_surf::Float64, p_surf::Float64;
                        nlev::Int=50, p_top::Float64=1e-3, mlt_moist::Bool=true, s0::Float64=500.0,
                        condensates::Array{String,1}=["H2O"], real_gas::Bool=false, kwargs...)
    atmos = atmosphere.Atmos_t()
    atmosphere.setup!(atmos, ROOT_DIR, OUT_DIR, "greygas",
                        s0, 1.0, 0.0, 60.0, tmp_surf, 10.0, 6.37e6,
                        nlev, p_surf, p_top, mix, "";
                        condensates=condensates, real_gas=real_gas, thermo_functions=true,
                        mlt_moist=mlt_moist, kwargs...) || error("Failed to setup atmosphere")
    atmosphere.allocate!(atmos, ""; check_safe_gas=false) || error("Failed to allocate")
    return atmos
end

# Saturation curves with a constant latent heat: pressure [Pa] at a temperature [K], heat [J mol-1].
#    Tests that need two vapours close to saturation use them, so that new gas data do not move their
#    states. `ratio`: latent heat of a gas over the heat that its curve gives (1 for an ideal vapour).
const SIMPLE_CURVES = Dict("CO2"=>(2.74e4, 180.0, 2.59e4), "H2S"=>(1.18e4, 180.0, 2.2e4),
                           "SO2"=>(6.2e4, 250.0, 2.7e4), "NH3"=>(1.18e5, 250.0, 2.2e4), "H2O"=>(196.0, 260.0, 4.8e4))
function _simple_curves!(gases::Dict; ratio::Dict=Dict())
    for (name, (p, t, heat)) in SIMPLE_CURVES
        haskey(gases, name) || continue
        gas = gases[name]; gas.T_crit = 450.0
        gas.sat_T = collect(50.0:0.1:gas.T_crit); gas.lat_T = copy(gas.sat_T)
        gas.sat_P = @. log10(p) - heat/(R_GAS*log(10.0))*(1/gas.sat_T - 1/t)
        gas.lat_H = fill(get(ratio, name, 1.0)*heat/gas.mmw, length(gas.lat_T))
        gas.sat_I = species._interpolator((gas.sat_T,), gas.sat_P)
        gas.lat_I = species._interpolator((gas.lat_T,), gas.lat_H)
    end
    return gases
end

# Molar heat capacity of the dry gases [J mol-1 K-1], for mole fractions `mix`
function _cp_dry(gases::Dict, mix::Dict, t::Float64)
    dry = [g for g in keys(mix) if g != "H2O"]
    return sum(mix[g] * species.get_Cp(gases[g], t) * gases[g].mmw for g in dry) /
            sum(mix[g] for g in dry)
end

# Temperature of a parcel at the pressures `p_out` [Pa, descending], from energy and H2O budgets
#    in small steps, for one mole of dry gas and `r` moles of vapour. No slope of the saturation
#    curve enters. The keywords make wrong budgets: heat of condensation [J mol-1], kept rain.
function _budget_path(gases::Dict, mix::Dict, t0::Float64, p0::Float64, p_out::Array;
                        L_const::Float64=NaN, retain::Bool=false, dlnp::Float64=2e-3)
    h2o  = gases["H2O"]
    r0   = mix["H2O"] / (1 - mix["H2O"])
    heat(t) = isnan(L_const) ? species.get_Lv(h2o, t) * h2o.mmw : L_const
    # moles of vapour, at saturation or all of the water
    function vapour(t, p)
        ps = species.get_Psat(h2o, t)
        return ps >= p ? r0 : min(r0, ps/(p - ps))
    end
    t = t0; p = p0; out = Float64[]
    for p1 in p_out
        n = max(1, ceil(Int, log(p/p1)/dlnp)); h = log(p/p1)/n
        for _ in 1:n
            p_new = p*exp(-h); r = vapour(t, p)
            # imbalance of a step to t_new [J], centred on the middle of the step
            function imbalance(t_new)
                r_new = vapour(t_new, p_new); tm = (t + t_new)/2; rm = (r + r_new)/2
                cp = _cp_dry(gases, mix, tm) + rm*species.get_Cp(h2o, tm)*h2o.mmw +
                        (retain ? (r0 - rm)*75.3 : 0.0)
                return cp*(t_new - t) + heat(tm)*(r_new - r) + (1 + rm)*R_GAS*tm*h
            end
            lo, hi = t*exp(-h), t   # bisection
            for _ in 1:50
                mid = (lo + hi)/2
                imbalance(mid) > 0 ? (hi = mid) : (lo = mid)
            end
            t = (lo + hi)/2; p = p_new
        end
        push!(out, t)
    end
    return out
end

# Gradient that `convection!` used at edge i, from the velocity which it stored. This also
#    returns the gradient that the flux needs to be positive.
function _used_gradient(atmos, i::Int)
    m1, m2 = atmos.layer_σ[i-1], atmos.layer_σ[i]
    Hp = (atmos.layer_Hp[i]*m2 + atmos.layer_Hp[i-1]*m1) / (m1+m2)
    ∇_pr = log(atmos.tmp[i-1]/atmos.tmp[i]) / log(atmos.p[i-1]/atmos.p[i])
    return ∇_pr - (atmos.w_conv[i]/atmos.λ_conv[i])^2 * Hp / atmos.gl[i]
end

# T(p) of the convection scheme alone. Each cell takes the temperature at which its edge
#    is neutral, from the bottom upwards. Its H2O rains out down to saturation.
function _neutral_profile!(atmos, mix::Dict, t_bot::Float64)
    fill!(atmos.tmp, t_bot)
    for i in atmos.nlev_c:-1:2
        for scale in (0.8, 0.999, 0.9999)
            atmos.tmp[1:i-1] .= atmos.tmp[i-1] * scale   # unstable edge
            x = min(atmos.gas_vmr["H2O"][i],
                        species.get_Psat(atmos.gas_dat["H2O"], atmos.tmp[i-1]) / atmos.p[i-1])
            for gas in keys(mix)
                atmos.gas_vmr[gas][i-1] = gas == "H2O" ? x : mix[gas]*(1-x)/(1-mix["H2O"])
            end
            atmosphere.calc_profile_mmw!(atmos)
            atmosphere.set_tmpl_from_tmp!(atmos)
            atmosphere.calc_layer_props!(atmos)
            energy.convection!(atmos) || error("Convection failed")
            atmos.mask_c[i] || error("Edge $i is stable")
            atmos.tmp[1:i-1] .= atmos.tmp[i] *
                                    exp(_used_gradient(atmos, i) * log(atmos.p[i-1]/atmos.p[i]))
        end
    end
    return atmos.tmp
end

# Temperature of a parcel from which several gases rain out: the budgets of `_budget_path`, with
#    the moles `r` of each vapour per mole of the gases that never condense.
function _budget_several(gases::Dict, mix::Dict, cond::Array{String,1}, t0::Float64, p0::Float64,
                            p_out::Array; dlnp::Float64=4e-3)
    dry = [g for g in keys(mix) if !(g in cond)]
    x_dry = sum(mix[g] for g in dry)
    function heat(c, t)         # [J mol-1], or from the Clausius-Clapeyron relation
        c in ("H2S", "S2") || return species.get_Lv(gases[c], t) * gases[c].mmw
        return R_GAS * t^2 * log(species.get_Psat(gases[c], t+0.5)/species.get_Psat(gases[c], t-0.5))
    end
    function vapour(r_old, t, p)
        r_sat = copy(r_old)
        for _ in 1:40, (j, c) in enumerate(cond)
            r_sat[j] = min(r_old[j], species.get_Psat(gases[c], t) / p * (1 + sum(r_sat)))
        end
        return r_sat
    end
    r = [mix[c]/x_dry for c in cond]; t = t0; p = p0; out = Float64[]
    for p1 in p_out
        n = ceil(Int, log(p/p1)/dlnp); h = log(p/p1)/n
        for _ in 1:n
            p_new = p*exp(-h)
            function imbalance(t_new)
                r_new = vapour(r, t_new, p_new); tm = (t + t_new)/2; rm = (r .+ r_new)./2
                cp = sum(mix[g]/x_dry * species.get_Cp(gases[g], tm)*gases[g].mmw for g in dry) +
                        sum(rm[j] * species.get_Cp(gases[c], tm)*gases[c].mmw for (j, c) in enumerate(cond))
                return cp*(t_new - t) + (1 + sum(rm))*R_GAS*tm*h +
                        sum(heat(c, tm)*(r_new[j] - r[j]) for (j, c) in enumerate(cond))
            end
            lo, hi = t*exp(-h), t
            for _ in 1:40
                mid = (lo + hi)/2
                imbalance(mid) > 0 ? (hi = mid) : (lo = mid)
            end
            t = (lo + hi)/2; p = p_new; r = vapour(r, t, p)
        end
        push!(out, t)
    end
    return out
end

# Hydrogen with 15 % of helium, as in Leconte et al. (2017), with a condensing gas
_in_h2_he(x::Dict) = merge(Dict("H2"=>0.85*(1 - sum(values(x))), "He"=>0.15*(1 - sum(values(x)))), x)

# Density of an ideal gas for the mole fractions `x` of `vaps`, in a dry gas of `mmw` [kg mol-1]
_rho_ideal(vaps::Vector, mmw::Float64) =
        (x, t, p) -> p*(sum(x[j]*v.mmw for (j, v) in enumerate(vaps)) + (1 - sum(x))*mmw)/(R_GAS*t)

# Saturated H2O in H2: where warm gas is denser, mixing carries the flux `load`*K*g, above that
#    the parcel rises. Each step of temperature gets its thickness from the energy across it.
#    Returns T at p1 and the lowest pressure with dense warm gas. `rain=false` is a wrong rule.
function _budget_layer(gases::Dict, ∇_dry::Float64, t0::Float64, p0::Float64, p1::Float64,
                        load::Float64; rain::Bool=true, dt::Float64=0.05)
    h2o = gases["H2O"]
    x(t, p) = species.get_Psat(h2o, t)/p
    mmw(t, p) = x(t, p)*h2o.mmw + (1 - x(t, p))*gases["H2"].mmw
    r(t, p) = x(t, p)/(1 - x(t, p))
    t = t0; p = p0; p_layer = p0
    while true
        heavy = mmw(t + 0.5, p)/(t + 0.5) > mmw(t - 0.5, p)/(t - 0.5)
        # imbalance of the energy for a step of s=ln(p/p_new), centred on its middle [J mol-1]
        function imbalance(s)
            tm = t - dt/2; pm = p*exp(-s/2); d = 1 - x(tm, pm)
            heat = R_GAS/∇_dry*dt + (rain ? d : d^2)*species.get_Lv(h2o, tm)*h2o.mmw *
                                        (r(t, p) - r(t - dt, p*exp(-s)))
            return heat - R_GAS*tm*s*(1 + heavy*load*R_GAS*tm/(pm*mmw(tm, pm)))
        end
        lo, hi = 0.0, 1.0
        for _ in 1:40
            mid = (lo + hi)/2
            imbalance(mid) > 0 ? (lo = mid) : (hi = mid)
        end
        s = (lo + hi)/2
        (p*exp(-s) < p1) && return t - dt*log(p/p1)/s, (heavy ? p1 : p_layer)
        t -= dt; p *= exp(-s)
        heavy && (p_layer = p)
    end
end

# Saturated parcel in small steps of ln(p), of at most `dt` in temperature, with the flux `load`*K*g
#    where warm gas is denser. This returns T at p1, for the parts with and without convection the
#    length and the mean expansion, the smallest expansion, and the mean flux factor (1 without convection).
function _fine_path(vaps::Vector, x0::Vector, rho, ∇_dry::Float64, t0::Float64, p0::Float64,
                        p1::Float64, load::Float64; n::Int=4000, dt::Float64=Inf)
    y = log(t0); s = 0.0; s1 = log(p0/p1); len = [0.0, 0.0]; δ_sum = [0.0, 0.0]; δ_min = 1.0; f_sum = 0.0
    function slope(y, s, heavy=nothing)         # `heavy`: does the step begin where warm gas is denser?
        ∇, f, wet = AGNI.moist.saturated_gradient(vaps, false, ∇_dry, exp(y), p0*exp(-s))
        δ = AGNI.moist.expansion(vaps, wet, x0, rho, exp(y), p0*exp(-s))
        x = [species.get_Psat(v, exp(y))/(p0*exp(-s)) for v in vaps]
        return ∇ + something(heavy, δ < 0.0)*load*∇_dry/(f*rho(x, exp(y), p0*exp(-s))), δ, f
    end
    while s1 - s > 1e-9*s1
        ∇, δ, _ = slope(y, s); h = min(s1/n, dt/(exp(y)*∇), s1 - s); j = δ < 0.0 ? 2 : 1
        ∇, δ, f = slope(y - ∇*h/2, s + h/2, j == 2)
        y -= ∇*h; s += h; len[j] += h; δ_sum[j] += δ*h; δ_min = min(δ, δ_min)
        f_sum += (j == 1)*(f - 1.0)*h
    end
    return exp(y), len, δ_sum ./ max.(len, 1e-99), δ_min, 1.0 + f_sum/s1
end

# Parcel in small steps, from its moles and its energy (heat capacity R/∇_dry per mole). No vapour can
#    gain moles. Where warm gas is denser, the flux is `load`*K*g. Returns T, moles, length in ln(p)
#    with dense warm gas, smallest expansion, and which vapours lose moles in the first step.
function _budget_moles(vaps::Vector, x0::Vector, mmw::Float64, ∇_dry::Float64, t0::Float64, p0::Float64,
                        p1::Float64; load::Float64=0.0, n::Int=2000, dry::Float64=max(1 - sum(x0), 1e-7))
    psat(t) = [species.get_Psat(v, t) for v in vaps]; m = [v.mmw for v in vaps]
    heat(v, t) = max(species.get_Lv(v, t)*v.mmw,
                        R_GAS*t^2*log(species.get_Psat(v, t+0.5)/species.get_Psat(v, t-0.5))*(v.formula in ("H2S", "S2")))
    function vapour(r, t, p)        # moles that stay in the gas
        x = psat(t)/p; sat = falses(length(r)); total = dry + sum(r)
        while true
            over = @. !sat && (r > x*total*(1 + 1e-14)); any(over) || return ifelse.(sat, x*total, r)
            sat[argmax(ifelse.(over, r ./ x, 0.0))] = true
            sum(x[sat]) < 1 || return r
            total = (dry + sum(r[.!sat]))/(1 - sum(x[sat]))
        end
    end
    t = t0; r = vapour(x0*(dry/max(1 - sum(x0), dry)), t0, p0); h = log(p0/p1)/n; len = 0.0; δ_min = 1.0; first = nothing
    for k in 1:n
        p = p0*exp(-(k-1)*h); total = dry + sum(r); rho = p*(dry*mmw + sum(r .* m))/(total*R_GAS*t)
        function step(load)         # T and moles after the step
            energy(t_new) = total*R_GAS/∇_dry*(t_new - t) + total*R_GAS*(t + t_new)/2*h*(1 + load/rho) +
                                sum(heat.(vaps, (t + t_new)/2) .* (vapour(r, t_new, p*exp(-h)) .- r))
            lo, hi = t*exp(-(1 + load/rho)*h), t
            for _ in 1:45
                mid = (lo + hi)/2
                energy(mid) > 0 ? (hi = mid) : (lo = mid)
            end
            return hi, vapour(r, hi, p*exp(-h))
        end
        t_new, r_new = step(0.0); act = r_new .< r .* (1 - 1e-12); isnothing(first) && (first = act)
        function ln_rho(dt)         # of saturated gas at t+dt; the other gases keep their proportions
            x = ifelse.(act, psat(t + dt)/p, 0.0); rest = (1 - sum(x))/(dry + sum(r[.!act]))
            return log((sum(ifelse.(act, x, r*rest) .* m) + dry*rest*mmw)/(t + dt))
        end
        δ = any(act) && (dry + sum(r[.!act]) > 1e-6) ? (ln_rho(-1.0) - ln_rho(1.0))/log((t + 1)/(t - 1)) : 1.0
        δ_min = min(δ, δ_min)
        if δ < 0.0
            len += h; (load > 0.0) && ((t_new, r_new) = step(load))
        end
        t, r = t_new, r_new
    end
    return t, r, len, δ_min, first
end

# Column of heavy vapour whose lowest cells are steeper than a moist parcel
function _heavy_column(mix::Dict, t_surf::Float64, p_surf::Float64, ∇::Float64; kwargs...)
    atmos = _moist_column(mix, t_surf, p_surf; kwargs...)
    atmos.tmp .= t_surf .* (atmos.p ./ atmos.p[end]) .^ ∇
    atmosphere.set_tmpl_from_tmp!(atmos)
    atmosphere.calc_layer_props!(atmos)
    energy.convection!(atmos) || error("Convection failed")
    return atmos
end

@testset "moist" begin

    # AGNI warns where two vapours are saturated below a stopped edge, and both keep a mole fraction of
    #    0.01 or more after the rain. Each column: amounts before the rain, condensates, temperature [K]
    #    and pressure [bar] of the lowest cell, and the gases in the message
    @testset "stopped_edges_with_two_saturated_vapours" begin
        diagnose = energy.convect._warn_multiple_vapours
        for (mix, names, tmp, p, gases) in (
                (Dict("CO2"=>0.3, "H2S"=>0.05, "H2"=>0.65), ["CO2", "H2S"], 180.0, 8.0, "CO2, H2S"),
                (Dict("CO2"=>0.3, "H2S"=>0.009, "H2"=>0.691), ["CO2", "H2S"], 180.0, 10.26, "CO2, H2S"),    # rain of CO2 enriches H2S
                (Dict("SO2"=>0.8, "CO2"=>0.021, "H2S"=>0.0021, "H2"=>0.1769), ["SO2", "CO2", "H2S"], 181.0, 12.0, "CO2, H2S"),  # SO2 first enriches CO2
                (Dict("SO2"=>0.8, "CO2"=>0.021, "H2S"=>0.0019, "H2"=>0.1771), ["SO2", "CO2", "H2S"], 181.0, 13.0, ""),          # then H2S rains to below 0.01
                (Dict("H2O"=>0.02, "NH3"=>0.1, "H2"=>0.88), ["H2O", "NH3"], 230.0, 10.0, ""),       # a trace of H2O is left
                (Dict("CO2"=>0.3, "H2S"=>0.001, "H2"=>0.699), ["CO2", "H2S"], 180.0, 8.0, ""))      # H2S stays below saturation
            a = _moist_column(mix, tmp, p; nlev=20, p_top=p/4, mlt_kstop=0.03, condensates=names)
            _simple_curves!(a.gas_dat)
            a.tmp .= tmp .* (a.p ./ a.p[end]) .^ 0.3
            atmosphere.set_tmpl_from_tmp!(a); atmosphere.calc_layer_props!(a)
            @test energy.convection!(a) && any(a.mask_stop)

            # Amounts from the balance x_H2 + sum(min(x_sat, r x_H2)) = 1, with r = x/x_H2 before the rain
            edges = filter(findall(a.mask_stop)) do i
                x_sat = [species.get_Psat(a.gas_dat[g], a.tmp[i])/a.p[i] for g in names]
                r = [mix[g]/mix["H2"] for g in names]
                lo, hi = 0.0, 1.0
                for _ in 1:60
                    mid = (lo + hi)/2
                    mid + sum(min.(x_sat, r .* mid)) < 1.0 ? (lo = mid) : (hi = mid)
                end
                count((r .* lo .>= x_sat) .& (x_sat .>= 0.01)) >= 2
            end
            @test isempty(edges) == isempty(gases)
            mask, flux = copy(a.mask_stop), copy(a.flux_cdry)
            logs, _ = Test.collect_test_logs(() -> diagnose(a))
            @test length(logs) == !isempty(gases)
            @test a.mask_stop == mask && isequal(a.flux_cdry, flux)
            isempty(logs) && continue
            text = logs[1].message
            @test startswith(text, "$(length(edges)) stopped edge") && occursin("highest $gases in", text)
            @test isapprox(parse(Float64, match(r"at (\S+) Pa", text)[1]), a.p[edges[1]]; rtol=1e-3)
        end

        # Without another gas, the vapours share the whole pressure: 26 % H2S, although Psat/p is 0.007.
        #    H2O has a share of 1e-6
        for (second, warns) in (("H2S", true), ("H2O", false))
            a = _moist_column(Dict("CO2"=>0.5, second=>0.5), 195.0, 50.0; nlev=20, p_top=25.0, mlt_kstop=0.03, condensates=["CO2", second])
            _simple_curves!(a.gas_dat)
            a.tmp .= 195.0
            a.mask_stop[end-1] = true
            @test species.get_Psat(a.gas_dat[second], 195.0)/a.p[end] < 0.01
            logs, _ = Test.collect_test_logs(() -> diagnose(a))
            @test length(logs) == warns && all(occursin(r"^1 stopped edge .* CO2, H2S in", l.message) for l in logs)
        end

        # Above a cold layer both vapours are far from saturation, unless the cold trap is off
        a = _moist_column(Dict("CO2"=>0.3, "H2S"=>0.05, "H2"=>0.65), 180.0, 8.0; nlev=20, p_top=2.0,
                            mlt_kstop=0.03, condensates=["CO2", "H2S"])
        _simple_curves!(a.gas_dat)
        a.tmp .= 180.0; a.tmp[end] = 150.0
        a.mask_stop[a.nlev_c-1] = true
        @test_logs diagnose(a)
        a.coldtrap = false
        @test_logs (:warn, r"^1 stopped edge ") diagnose(a)
    end

    # The solver gives this warning once, and only for a solve with convection
    @testset "solver_warns_once_about_two_saturated_vapours" begin
        for convect in (true, false)
            a = _moist_column(Dict("H2O"=>0.32, "NH3"=>0.16, "H2"=>0.52), 410.0, 50.0; nlev=30, p_top=1.0, s0=0.0,
                                mlt_kstop=0.0, condensates=["H2O", "NH3"], κ_grey_lw=1e-2, κ_grey_sw=1e-7)
            _simple_curves!(a.gas_dat)
            h2o, nh3 = a.gas_dat["H2O"], a.gas_dat["NH3"]     # both saturate at the same height
            nh3.sat_I = species._interpolator((h2o.sat_T,), h2o.sat_P .- log10(2.0))
            nh3.lat_I = species._interpolator((h2o.sat_T,), fill(4.8e4/nh3.mmw, length(h2o.sat_T)))
            a.tmp .= 410.0 .* (a.p ./ a.p[end]) .^ 0.3
            atmosphere.set_tmpl_from_tmp!(a)
            logs, _ = Test.collect_test_logs() do
                solver.solve_energy!(a; sol_type=1, convect=convect, latent=false, rainout=true, conduct=false,
                                        deep=false, oceans=false, modplot=0, save_frames=false, max_steps=3, dx_max=0.1)
            end
            @test count(l -> occursin("saturated vapours", string(l.message)), logs) == convect
            @test !convect || any(a.mask_stop)
        end
    end

    # Gas at the top of a layer without convection can get heavy again where it rises, and light again
    #    where it is mixed. It then follows the top of the layer. The reference changes between both
    #    motions in steps of 1 mK. Each state: gas, dry molar mass [kg mol-1], and the path.
    @testset "parcel_follows_the_top_of_a_layer" begin
        dir = AGNI.paths.get_dir("thermodynamics"); gas(name) = species.load_gas(dir, name, true, true)
        for (name, mass, x, ∇_dry, t0, p0, s1, load) in (
                ("H2O", 0.0107, 0.76, 0.2875, 274.2, 8451.26, 0.015, 2.0),          # next to melting ice
                ("H2O", 0.01567662, 0.48786524, 0.22418713, 299.144284, 8059.5014, 0.7963, 23.26385),   # well above the melting point
                ("CO2", 0.02511810, 0.25920984, 0.19319291, 258.409064, 8.9055248e6, 0.52666, 9899.682))   # the same for CO2
            v = [gas(name)]; @test !v[1].fail
            calls = Ref(0); rho = _rho_ideal(v, mass); p1 = p0*exp(-s1)
            counted = (x, t, p) -> (calls[] += 1; rho(x, t, p))
            t, f, δ, δ_min, stop = lift_parcel(v, false, [x], ∇_dry, t0, p0, p1; rho=counted, load=load)
            t_ref, len, _, low, f_ref = _fine_path(v, [x], rho, ∇_dry, t0, p0, p1, load; dt=1e-3)
            @test isapprox(t, t_ref; atol=2e-3) && isapprox(f, f_ref; rtol=5e-4)
            @test isapprox(stop*s1, len[2]; rtol=2e-3) && isapprox(δ_min, low; rtol=0.02)
            @test isapprox(δ, 4.9e-6; rtol=0.05)    # between the end of a layer (1e-5) and of `_rise` (-2e-7)
            @test 0 < calls[] < 6000            # the two motions one by one need 80,000 to 140,000
            # without mixing the parcel is warmer by much more than the tolerance
            @test lift_parcel(v, false, [x], ∇_dry, t0, p0, p1; rho=rho, load=0.0)[1] > t_ref + 0.02
        end

        # H2S begins to condense on the way along the top of a layer of CO2
        v = [gas("CO2"), gas("H2S")]; x = [0.53619544, 0.11544308]; mass = 0.0350893; p0 = 2.00601018e6; p1 = p0*exp(-0.0785)
        t, f, _, _, stop = lift_parcel(v, false, x, 0.18472653, 235.02422, p0, p1; rho=_rho_ideal(v, mass), load=2938.3954)
        t_ref, r_ref, len, _ = _budget_moles(v, x, mass, 0.18472653, 235.02422, p0, p1; load=2938.3954, n=40000)
        @test isapprox(t, t_ref; atol=2e-3) && isapprox(stop*0.0785, len; rtol=5e-3)
        # the same budget in 100,000 steps gives 14.159; smaller if H2S joins too late
        @test (r_ref[2] < 0.997*0.11544308) && isapprox(f, 14.159; rtol=1e-3)

        # A step does not jump over a narrow range in which warm gas is much lighter
        water = [gas("H2O")]; rho = _rho_ideal(water, 0.0107); p0 = 8451.26; p1 = p0*exp(-0.015)
        for t_mid in (271.59, 271.87, 272.80)
            rho_thin = (x, t, p) -> rho(x, t, p)*(1.0 + 0.005*exp(-((t - t_mid)/0.05)^6))
            t, _, δ, _, _ = lift_parcel(water, false, [0.76], 0.2875, 274.2, p0, p1; rho=rho_thin, load=100.0)
            t_ref, _, δ_ref, _ = _fine_path(water, [0.76], rho_thin, 0.2875, 274.2, p0, p1, 100.0; dt=1e-3)
            @test isapprox(t, t_ref; atol=2e-3) && isapprox(δ, δ_ref[1]; atol=5e-3) && (δ > 0.1)
        end

        # The same with the real density of water in H2, from the pressure at which a layer begins at 274 K
        h2o, h2 = gas("H2O"), gas("H2"); p0 = 97842.8; p1 = p0*exp(-0.03); x = species.get_Psat(h2o, 274.0)/p0
        real_gas(x, t, p) = AGNI.density.calc_rho_mix([h2o, h2], [x[1], 1 - x[1]], t, p, x[1]*h2o.mmw + (1 - x[1])*h2.mmw)
        calls = Ref(0); counted = (x, t, p) -> (calls[] += 1; real_gas(x, t, p))
        t, f, δ, _, stop = lift_parcel([h2o], false, [x], 0.28, 274.0, p0, p1; rho=counted, load=1000.0)
        t_ref, len, δ_ref, _, f_ref = _fine_path([h2o], [x], real_gas, 0.28, 274.0, p0, p1, 1000.0; dt=1e-3)
        @test isapprox(t, t_ref; atol=1e-3) && isapprox(f, f_ref; rtol=5e-4) && (0 < calls[] < 6000)
        @test isapprox(stop*0.03, len[2]; rtol=2e-3) && isapprox(δ, δ_ref[1]; rtol=3e-3)

        # A path can begin at the top of a layer, at the melting point, where the latent heat jumps
        rho = _rho_ideal(water, 0.0107); p0 = 8397.86498709043; x = species.get_Psat(water[1], 273.15)/p0
        @test isapprox(AGNI.moist.expansion(water, [true], [x], rho, 273.15, p0), AGNI.moist.LAYER_δ_OUT; atol=1e-8)
        for s1 in (4.785e-4, 5e-4)
            t, f, _, δ_min, stop = lift_parcel(water, false, [x], 0.2875, 273.15, p0, p0*exp(-s1); rho=rho, load=0.67585689)
            t_ref, len, _, _, f_ref = _fine_path(water, [x], rho, 0.2875, 273.15, p0, p0*exp(-s1), 0.67585689; dt=1e-4)
            @test (0.0 < stop < 1.0) && (δ_min < 0.0) && isapprox(stop*s1, len[2]; rtol=2e-3) && isapprox(f, f_ref; rtol=0.02)
            @test isapprox(t, t_ref; atol=2e-4)
        end
        p0 = 8416.817014; x = species.get_Psat(water[1], 273.5)/p0
        t, f, _, δ_min, stop = lift_parcel(water, false, [x], 0.2875, 273.5, p0, p0*exp(-0.015); rho=rho, load=2.0)
        t_ref, len, _, _, f_ref = _fine_path(water, [x], rho, 0.2875, 273.5, p0, p0*exp(-0.015), 2.0; dt=1e-3)
        @test isapprox(t, t_ref; atol=2e-3) && isapprox(f, f_ref; rtol=1e-3) && isapprox(stop*0.015, len[2]; rtol=5e-3) && (δ_min < 0.0)
        # ... but no layer begins on a path that ends before δ=0
        _, _, _, δ_min, stop = lift_parcel(water, false, [x], 0.2875, 273.5, p0, p0*exp(-1e-5); rho=rho, load=2.0)
        @test (δ_min > 0.0) && (stop == 0.0)

        # A gas at saturation that evaporates in the parcel ends this motion, at no extra cost
        v = [gas("SO2"), gas("NH3")]; calls = Ref(0); rho_2 = _rho_ideal(v, 0.028)
        counted = (x, t, p) -> (calls[] += 1; rho_2(x, t, p))
        t = lift_parcel(v, false, [0.0670777, 0.1840487], 0.1, 275.0, 2.49653e6, 2.49653e6*exp(-0.05); rho=counted, load=100.0)[1]
        t_ref = _budget_moles(v, [0.0670777, 0.1840487], 0.028, 0.1, 275.0, 2.49653e6, 2.49653e6*exp(-0.05); load=100.0, n=20000)[1]
        @test isapprox(t, t_ref; atol=0.02) && (0 < calls[] < 110000)

        # Most layers end where rising gas gets lighter: the path needs no trial steps along their top
        calls = Ref(0); rho_1 = _rho_ideal(water, 0.004848370553248977); counted = (x, t, p) -> (calls[] += 1; rho_1(x, t, p))
        stop = lift_parcel(water, false, [0.058303540196895376], 0.20801277536280496, 306.33551552675516, 87269.26482290836,
                            81159.47169715693; rho=counted, load=249.31759976407204)[5]
        @test (0.0 < stop < 1.0) && (0 < calls[] < 350)

        # NH3 stops condensing while the gas follows the top, where the thermal expansion jumps to -2.2
        x = [0.2962732, 0.6561078]; p0 = 1.431121e7; rho_2 = _rho_ideal(v, 0.0273301); load = 100*rho_2(x, 394.8062, p0)
        ends(s1) = lift_parcel(v, false, x, 0.1448119, 394.8062, p0, p0*exp(-s1); rho=rho_2, load=load)
        t_ref, _, len, _ = _budget_moles(v, x, 0.0273301, 0.1448119, 394.8062, p0, p0*exp(-0.0256825); load=load, n=20000)
        @test isapprox(ends(0.0256825)[1], t_ref; atol=0.03) && isapprox(ends(0.0256825)[5]*0.0256825, len; rtol=0.1)
        @test all(diff([ends(s1)[1] for s1 in range(0.025675, 0.025685; length=21)]) .< 0.0)

        # A path can end while the gas follows the top, and the cost is limited there too
        p0 = 8488.5; x = species.get_Psat(water[1], 310.73)/p0
        for s1 in (0.0055, 0.0057, 0.0058, 0.01)
            calls = Ref(0); counted = (x, t, p) -> (calls[] += 1; rho(x, t, p)); p1 = p0*exp(-s1)
            t, f, _, _, stop = lift_parcel(water, false, [x], 0.2875, 310.73, p0, p1; rho=counted, load=155720.0)
            t_ref, len, _, _, f_ref = _fine_path(water, [x], rho, 0.2875, 310.73, p0, p1, 155720.0; dt=1e-3)
            @test isapprox(t, t_ref; atol=2e-3) && (0 < calls[] < 2500)
            @test isapprox(f, f_ref; rtol=1e-4) && isapprox(stop*s1, len[2]; rtol=5e-3)
        end
    end

    # The solver differentiates the flux, so the result of a path must not jump where its start or its
    #    length changes. The path ends above a layer, or while the gas follows the top of a layer.
    @testset "end_of_a_path_along_a_layer_is_smooth" begin
        water = [species.load_gas(AGNI.paths.get_dir("thermodynamics"), "H2O", true, true)]
        rough(z) = maximum(abs, diff(diff(z)))
        path(mass, x, ∇_dry, t0, p0, s1, load) = lift_parcel(water, false, [x], ∇_dry, t0, p0, p0*exp(-s1);
                                                            rho=_rho_ideal(water, mass), load=load)
        by_start(t0) = path(0.01123679, 0.14189687, 0.18057729, t0, 11049.96, 1.165, 1.67955e6)
        by_length(s1) = path(0.01123679, 0.14189687, 0.18057729, 286.80254, 11049.96, s1, 1.67955e6)
        melting(t0, s1=0.7214) = path(0.0107, 0.76, 0.2875, t0, 8488.5, s1, 155720.0)
        ice(t0) = path(0.0107, 0.76, 0.2875, t0, 8451.26, 0.015, 2.0)
        for (fun, a, b) in ((ice, 274.15, 274.3), (by_start, 286.9, 287.5), (by_length, 0.86, 0.93), (melting, 310.95, 311.05),
                            (t0 -> melting(t0, 0.0057), 310.70, 310.76), (s1 -> melting(310.73, s1), 0.0054, 0.0062))
            o = fun.(range(a, b; length=41))
            @test rough(getindex.(o, 1)) < 5e-6         # T [K]
            @test rough(getindex.(o, 2)) < 1e-3*o[1][2] # flux factor
            @test rough(getindex.(o, 5)) < 1e-3*o[1][5] # part without convection
        end
        @test by_length(0.93)[1] < by_length(0.86)[1] - 1.0     # the scans cover a real change

        # Rounding does not decide how a path ends, where δ hardly changes along the path
        so2 = [species.load_gas(AGNI.paths.get_dir("thermodynamics"), "SO2", true, true)]; p0 = 3.5298878927127537e6
        ends = [lift_parcel(so2, false, [0.8272926358275361], 0.14428448523485898, 375.55206399305246 + e, p0,
                            p0*exp(-0.0671396745907347); rho=_rho_ideal(so2, 0.03211159549536155), load=20580.491788461695)
                for e in range(-5e-10, 5e-10; length=41)]
        @test maximum(first, ends) - minimum(first, ends) < 1e-8 && (0.4 < ends[1][5] < 0.6)
        # Gas leaves the top where δ changes too little per kelvin, and where mixing makes the gas heavier too
        for (names, x, ∇_dry, t0, p0, p1, mass, load) in (
                (["NH3"], [0.6701754098994179], 0.16006232142894986, 275.67364918144744, 703502.5611031501, 418955.88941786956, 0.011750483614418095, 812.3853920580666),
                (["H2O"], [0.4320719117334913], 0.29315518833445575, 280.8895305773991, 2439.510383664489, 1479.7470155732433, 0.015976956215611786, 0.1763387994100863),
                (["SO2", "CO2"], [0.5690774090167711, 0.38783033188490607], 0.15147538571713565, 318.82429691625873, 1.3081760267846598e6, 539433.8012496611, 0.008212634680399494, 148585.00061491106))
            v = [species.load_gas(AGNI.paths.get_dir("thermodynamics"), name, true, true) for name in names]
            t = [lift_parcel(v, false, x, ∇_dry, t0 + e, p0, p1; rho=_rho_ideal(v, mass), load=load)[1] for e in range(-2e-3, 2e-3; length=41)]
            @test rough(t) < 1e-7
        end

        # Flux [W m-2] and its differences in the steps of the solver, against the flux with the ascent in small steps
        s1 = 0.21976183259744062; p0 = 14894.880474465994; mass = 0.008316590559855095
        flux(lift) = AGNI.moist.stopped_flux(lift, 268.40372068238594, s1, 1e5, 8/101.88871919202917, 8.0)
        code(t0) = flux(l -> path(mass, 0.4338383688465713, 0.28867765499658415, t0, p0, s1, l))
        function fine(l)
            t, len, δ, low, f = _fine_path(water, [0.4338383688465713], _rho_ideal(water, mass), 0.28867765499658415,
                                            307.30327274778, p0, p0*exp(-s1), l; dt=1e-3, n=2000)
            return t, f, δ[1], low, len[2]/s1
        end
        @test isapprox(code(307.30327274778256), code(307.3032727477921); rtol=1e-8)
        slope = (code(307.35) - code(307.25))/0.1; h = AGNI.solver.solve_energy.FD_MOIST_REL
        @test all(t0 -> isapprox((code(t0*(1 + h)) - code(t0))/(h*t0), slope; rtol=0.5), range(307.25, 307.35; length=12))
        @test isapprox(code(307.30327274778256), flux(fine); rtol=0.01)
    end

    # A column that is neutral to moist convection follows the budget of a rising parcel within
    #    1 K at each level, at two resolutions. The paths are dry at first, and they cross the
    #    melting point. Wrong budgets must miss by more than 1 K.
    @testset "neutral_profile_closes_energy_and_water_budgets" begin
        for (mix, t_bot, p_surf) in values(MIXTURES), nlev in (50, 75)
            atmos = _moist_column(mix, t_bot, p_surf; nlev=nlev)
            tmp = _neutral_profile!(atmos, mix, t_bot)
            path(; kw...) = reverse(_budget_path(atmos.gas_dat, mix, t_bot, atmos.p[end],
                                                    reverse(atmos.p); kw...))
            worst(t) = maximum(abs, t .- tmp)

            @test worst(path()) < 1.0
            @test tmp[1] < 273.0 < t_bot
            nlev == 50 || continue
            @test worst(path(L_const=0.0)) > 20.0          # dry
            @test worst(path(L_const=45.05e3)) > 1.0       # latent heat fixed at 0 C
            @test worst(path(retain=true)) > 1.0           # rain stays in the parcel
        end
    end

    # The gradient of a saturated parcel is that of its budget over a short path, for steam
    #    that is not ideal. The square of L/(R T), as in the ideal formula, is wrong by over 5%.
    #    (the slope of the saturation curve varies within the last kelvin below its end)
    @testset "saturated_gradient_uses_slope_of_saturation_curve" begin
        mix = MIXTURES["steam in H2 and CO2, hot"][1]
        atmos = _moist_column(mix, 500.0, 40.0; nlev=16)
        h2o = atmos.gas_dat["H2O"]
        for t in (260.05, 350.05, 500.05, 600.05, 646.65)
            rtol = t > 640 ? 5e-3 : 1e-3
            p  = species.get_Psat(h2o, t) / 0.4
            cp = 0.6*_cp_dry(atmos.gas_dat, mix, t) + 0.4*species.get_Cp(h2o, t)*h2o.mmw
            ∇, f = AGNI.moist.saturated_gradient([h2o], false, R_GAS/cp, t, p)
            p_out = [p*exp(-1e-4)]
            ∇_ref = 1e4 * log(t / _budget_path(atmos.gas_dat, mix, t, p, p_out; dlnp=1e-4)[1])
            @test isapprox(∇, ∇_ref; rtol=rtol)

            # same formula, with the slope of an ideal vapour
            β  = species.get_Lv(h2o, t) * h2o.mmw / (R_GAS * t)
            ∇_ideal = (0.6 + 0.4*β) / (0.6*cp/R_GAS + 0.4*β^2)
            t > 400 && @test ∇_ideal > 1.05*∇_ref

            # heat carried by a saturated parcel: C dT + L dx/(1-x) at constant pressure
            x(tt) = species.get_Psat(h2o, tt) / p
            dxdt = (x(t + 0.02) - x(t - 0.02)) / 0.04
            @test isapprox(f, 1 + species.get_Lv(h2o, t)*h2o.mmw*dxdt/(0.6*cp); rtol=rtol)
            @test f > 1.5
        end
    end

    # Several gases condense from one parcel, each from its own level on. The start profile
    #    follows their joint budget, and the condensation of only one of them does not.
    @testset "several_gases_share_one_budget" begin
        for (mix, cond, t_surf, p_surf) in values(SEVERAL)
            atmos = _moist_column(mix, t_surf, p_surf; p_top=0.4, condensates=cond)
            @test setpt.request!(atmos, ["moist"])
            path = reverse(_budget_several(atmos.gas_dat, mix, cond, atmos.tmp[end],
                                            atmos.p[end], reverse(atmos.p)))
            @test maximum(abs, atmos.tmp .- path) < 0.5
            for c in cond
                one = _moist_column(mix, t_surf, p_surf; p_top=0.4, condensates=[c])
                @test setpt.request!(one, ["moist"])
                @test maximum(abs, one.tmp .- path) > 3.0
            end

            # one long path: in any order of the gases, and in many short ones
            vaps = [atmos.gas_dat[c] for c in cond]; x = [mix[c] for c in cond]
            p = p_surf * 1e5 .* exp.(-(0:40) .* 0.05)
            t1, f1 = lift_parcel(vaps, false, x, 0.27, t_surf, p[1], p[end])
            t2, f2 = lift_parcel(reverse(vaps), false, reverse(x), 0.27, t_surf, p[1], p[end])
            @test isapprox(t1, t2; rtol=1e-10) && isapprox(f1, f2; rtol=1e-8)
            t = t_surf; r = x ./ (1 - sum(x))       # moles per mole of dry gas
            for i in 1:40
                for _ in 1:40, j in eachindex(vaps)
                    r[j] = min(r[j], species.get_Psat(vaps[j], t)/p[i] * (1 + sum(r)))
                end
                t = lift_parcel(vaps, false, r ./ (1 + sum(r)), 0.27, t, p[i], p[i+1])[1]
            end
            @test isapprox(t1, t; atol=0.05)
        end
    end

    # Two saturated gases in a dry gas, against the derivatives of their amounts per mole of dry
    #    gas. Without the terms that couple the two gases, the result is wrong by over 1 %.
    @testset "saturated_gases_are_coupled" begin
        gases = _simple_curves!(_moist_column(SEVERAL["CO2 and H2S"][1], 230.0, 30.0; nlev=16, condensates=["CO2", "H2S"]).gas_dat;
                                 ratio=Dict("CO2"=>0.45))
        vaps = [gases[c] for c in ("CO2", "H2S")]; t = 170.05; ∇_dry = 0.25
        p = sum(species.get_Psat(v, t) for v in vaps)/0.75
        x(t, p) = [species.get_Psat(v, t)/p for v in vaps]
        r(t, p) = x(t, p) ./ (1 - sum(x(t, p)))         # moles per mole of dry gas
        _, β, γ = [getindex.(AGNI.moist.phase_change.(vaps, t), k) for k in 1:3]
        dr_dT = (r(t + 0.1, p) .- r(t - 0.1, p)) ./ log((t + 0.1)/(t - 0.1))
        dr_dp = (r(t, 1.001p) .- r(t, 0.999p)) ./ log(1.001/0.999)
        ∇, f, wet = AGNI.moist.saturated_gradient(vaps, false, ∇_dry, t, p)
        @test all(wet)
        @test isapprox(f, 1 + ∇_dry*0.25*sum(β .* dr_dT); rtol=5e-3)
        @test isapprox(∇, (1 - 0.25*sum(β .* dr_dp)) / (1/∇_dry + 0.25*sum(β .* dr_dT)); rtol=5e-3)
        Q = sum(x(t, p) .* β .* γ)
        @test !isapprox((0.25 + sum(x(t, p) .* β)) / (0.25/∇_dry + Q), ∇; rtol=0.01)
    end

    # Without any other gas, a parcel in which all vapours condense stays at the temperature where the
    #    saturation pressures add up to the total pressure. The heat of one vapour can keep the
    #    parcel warmer. Then the other one would evaporate, so it keeps its moles instead.
    @testset "vapours_without_other_gas" begin
        gases = _simple_curves!(merge(_moist_column(SEVERAL["CO2 and H2S"][1], 230.0, 30.0; nlev=16, condensates=["CO2", "H2S"]).gas_dat,
                                      _moist_column(Dict("H2O"=>0.4, "NH3"=>0.3, "SO2"=>0.3), 300.0, 1.0; nlev=16).gas_dat))
        for (names, t, ∇_dry, all_wet) in ((["H2O", "NH3"], 260.0, 0.27, true), (["H2O", "NH3"], 290.0, 0.27, true),
                    (["CO2", "H2S"], 190.3, 0.27, false), (["SO2", "NH3"], 250.0, 0.12, false),
                    (["SO2", "NH3"], 278.0, 0.11, false)), order in (names, reverse(names))
            vaps = [gases[c] for c in order]; ps = [species.get_Psat(v, t) for v in vaps]
            ∇_all = sum(ps)/sum(ps .* [AGNI.moist.phase_change(v, t)[3] for v in vaps])
            ∇, f, wet = AGNI.moist.saturated_gradient(vaps, true, ∇_dry, t, sum(ps))
            t_ref, _, _, _, wet_ref = _budget_moles(vaps, ps ./ sum(ps), 2e-3, ∇_dry, t, sum(ps), 0.9*sum(ps))
            @test (wet == wet_ref) && (all(wet) == all_wet)
            @test all_wet ? isapprox(∇, ∇_all; rtol=1e-9) && (f ≈ AGNI.moist.FLUX_FAC_MAX) :
                            (∇ < ∇_all) && (1.0 < f < 500.0)
            t1, f1 = lift_parcel(vaps, true, ps ./ sum(ps), ∇_dry, t, sum(ps), 0.9*sum(ps))
            @test isapprox(t1, t_ref; atol=0.01)
            @test isapprox(sum(species.get_Psat(v, t1) for v in vaps), 0.9*sum(ps); rtol=2e-4) == all_wet
            # a trace of another gas changes nothing
            @test isapprox(AGNI.moist.saturated_gradient(vaps, false, ∇_dry, t, sum(ps)*(1 + 1e-9))[1], ∇; rtol=1e-6)
        end

        # one vapour rains out of the parcel, and both do in a layer that carries heat by mixing
        vaps = [gases["SO2"], gases["NH3"]]; ps(t) = [species.get_Psat(v, t) for v in vaps]
        p0 = sum(ps(250.0)); p1 = p0*exp(-0.05)
        lift(load) = lift_parcel(vaps, true, ps(250.0) ./ p0, 0.12, 250.0, p0, p1; rho=_rho_ideal(vaps, 2e-3), load=load)
        @test all(l -> isapprox(lift(l)[5], 1.0; atol=1e-9), (0.0, 10.0, 1e2, 1e3))
        @test issorted([lift(l)[1] for l in (0.0, 10.0, 1e2, 1e3, 1e4)]; rev=true)
        @test sum(ps(lift(0.0)[1])) > 1.0002*p1 && isapprox(sum(ps(lift(1e2)[1])), p1; rtol=4e-3)
        @test isapprox(AGNI.moist.stopped_flux(lift, lift(1e2)[1], 0.05, 1e6, 0.3, 1.0), 0.3*1e2; rtol=1e-6)
    end

    # The factor of the flux jumps where NH3 stops to condense, but its mean over the path does not
    @testset "flux_is_continuous_where_a_gas_leaves" begin
        gases = _moist_column(Dict("NH3"=>0.2, "SO2"=>0.2, "H2O"=>0.1, "H2"=>0.5), 300.0, 1.0; nlev=16).gas_dat
        vaps = [gases["SO2"], gases["NH3"]]; p0 = 5.506e5
        f = [lift_parcel(vaps, false, [0.5, 0.499], 0.28, t, p0, p0*exp(-0.2))[2] for t in 275.15:0.01:275.35]
        @test maximum(abs, diff(f)) < 0.2*minimum(f)
    end

    # Every gas that the rain of another one saturates joins, and keeps its amount until then
    @testset "rain_of_one_gas_saturates_the_next" begin
        gases = _moist_column(Dict("H2O"=>0.4, "NH3"=>0.3, "SO2"=>0.2, "H2"=>0.1), 300.0, 1.0; nlev=16).gas_dat
        vaps = [gases[c] for c in ("H2O", "SO2", "NH3")]; t = 260.0
        q = [species.get_Psat(v, t) for v in vaps]; p = 1.05*sum(q); q ./= p
        # after the rain of water, SO2 is above saturation, and NH3 only after that of SO2
        x = [q[1], 1.5*q[2], q[3]*sqrt((1 - q[1] - 1.5*q[2])/(1 - q[1] - q[2]))]
        x[2:3] .*= (1 - 0.6)/(1 - q[1]); x[1] = 0.6
        path = AGNI.moist.Path_t(vaps, [true, false, false], false, x, 0.28, p, 1.0, nothing, 0.0)
        @test AGNI.moist._dryness(path, 0.0, log(t))[3] > 0.0
        AGNI.moist._regroup!(path, 0.0, log(t))
        @test all(AGNI.moist._dryness(path, 0.0, log(t)) .> -1e-9)

        # NH3 leaves a parcel in which SO2 releases much heat, with the amount that it has at that point
        path = AGNI.moist.Path_t(vaps[2:3], [true, true], false, [0.5, 0.4], 0.12, 1.05*sum(q[2:3])*p, 1.0, nothing, 0.0)
        AGNI.moist._regroup!(path, 0.0, log(t))
        @test (path.wet == [true, false]) && isapprox(path.x_vap, q[2:3] ./ (1.05*sum(q[2:3])); rtol=1e-12)

        # a trace that is left after the rain cannot be more than all of the gas
        for trace in (1e-9, 1e-14, 1e-17)
            x = AGNI.moist._mole_fractions(vaps[[1, 3]], [true, false], [1.0 - 2*trace, trace], 320.0, 1e6)
            @test (0.4 < x[2]) && (sum(x) <= 1.0 + 1e-12)
        end
    end

    # The root of a function that jumps lies within the tolerance
    @testset "root_of_a_function_that_jumps" begin
        for width in (1.0, 3.0, 256.0), at in 0.01:0.07:0.99, low in (1e-18, 1.0)
            @test isapprox(AGNI.moist._root(z -> z < at*width ? low : -1.0, 0.0, width, 1e-12), at*width; atol=1.1e-12)
        end
    end

    # The order of the gases does not matter, also where some of them would evaporate
    @testset "order_of_the_vapours_does_not_matter" begin
        gases = _moist_column(Dict("H2O"=>0.1, "NH3"=>0.3, "SO2"=>0.3, "CH4"=>0.1, "N2"=>0.2), 300.0, 1.0; nlev=16).gas_dat
        orders = (["H2O", "SO2", "NH3"], ["NH3", "H2O", "SO2"], ["SO2", "NH3", "H2O"], ["NH3", "SO2", "H2O"])
        n_wet = zeros(Int, 4)           # how often none, 1, 2 or 3 gases condense
        for t in 200.0:7.0:300.0, p_rel in (1.02, 1.3, 2.0, 5.0), ∇_dry in (0.1, 0.12, 0.16, 0.28)
            p = p_rel*sum(species.get_Psat(gases[c], t) for c in orders[1])
            out = [AGNI.moist.saturated_gradient([gases[c] for c in o], false, ∇_dry, t, p) for o in orders]
            @test all(isapprox(q[1], out[1][1]; rtol=1e-12) for q in out)
            wet = [sort(o[q[3]]) for (o, q) in zip(orders, out)]
            @test all(==(wet[1]), wet)
            n_wet[length(wet[1]) + 1] += 1
        end
        @test all(n_wet[2:4] .> 3)
    end

    # A gas in the list of condensates which the column does not contain changes nothing
    @testset "absent_vapour_changes_nothing" begin
        for (mix, t, p, ∇) in ((Dict("H2O"=>1.0, "NH3"=>0.0), 480.0, 17.0, 0.09),
                                (Dict("H2O"=>0.3, "NH3"=>0.0, "H2"=>0.7), 480.0, 50.0, 0.27)), K in (Inf, 0.03, 0.0)
            a, b = [_heavy_column(mix, t, p, ∇; nlev=30, p_top=0.5, mlt_kstop=K, condensates=c)
                    for c in (["H2O"], ["H2O", "NH3"])]
            @test maximum(a.flux_cdry) > 0.0
            @test isapprox(a.flux_cdry, b.flux_cdry; rtol=1e-12) && (a.mask_c == b.mask_c)
        end
    end

    # The rain of one gas enriches the others, so they condense earlier than their fraction in
    #    the unsaturated parcel suggests
    @testset "rain_enriches_the_other_vapours" begin
        gases = _simple_curves!(_moist_column(SEVERAL["CO2 and H2S"][1], 230.0, 30.0; nlev=16, condensates=["CO2", "H2S"]).gas_dat)
        vaps = [gases[c] for c in ("CO2", "H2S")]; t0 = 180.0; ∇_dry = 0.25
        p0 = species.get_Psat(vaps[1], t0)/0.14; x = [0.14, 0.98*species.get_Psat(vaps[2], t0)/p0]
        enriched(t, p) = x[2]*(1 - species.get_Psat(vaps[1], t)/p)/(1 - x[1])
        ratio(t, p) = enriched(t, p)*p/species.get_Psat(vaps[2], t)     # 1 at saturation
        for lnp in (0.05, 0.1, 0.2)
            p1 = p0*exp(-lnp)
            t_one = lift_parcel(vaps[1:1], false, x[1:1], ∇_dry, t0, p0, p1)[1]
            t_two = lift_parcel(vaps, false, x, ∇_dry, t0, p0, p1)[1]
            x[2]*p1 < species.get_Psat(vaps[2], t_one) || continue
            @test (ratio(t_one, p1) > 1.0) == (t_two > t_one)
        end
        @test ratio(lift_parcel(vaps[1:1], false, x[1:1], ∇_dry, t0, p0, 0.8p0)[1], 0.8p0) > 1.001

        # the parcel of `convection!` starts with the composition of its cell
        cond = ["H2O", "NH3"]; mix = Dict("H2O"=>0.5, "NH3"=>0.2, "H2"=>0.3); n_rich = 0
        a = _heavy_column(mix, 400.0, 10.0, 0.2; nlev=30, p_top=0.1, condensates=cond, evap_efficiency=0.0)
        @test chemistry.calc_composition!(a, false, false, true) == 0
        trap = [mix[c] for c in cond]; vaps = [a.gas_dat[c] for c in cond]
        for i in 30:-1:2
            _, x = AGNI.energy.convect._parcel!(trap, a, vaps, ["H2"], i, 0.25)
            x_sat = species.get_Psat(vaps[2], a.tmp[i])/a.p[i]
            @test isapprox(min(x[2], x_sat), min(a.gas_vmr["NH3"][i], x_sat); rtol=0.02)
            n_rich += a.gas_vmr["NH3"][i] > 0.25
        end
        @test n_rich > 3
    end

    # The latent heat of a gas without data is that of an ideal vapour. For S2 it is constant
    #    from 1262 K on, where the saturation curve fades out.
    @testset "latent_heat_without_data" begin
        gases = _moist_column(SEVERAL["S2 and H2O"][1], 720.0, 20.0; nlev=16).gas_dat
        for t in (400.3, 700.2, 1100.4)
            p_sat, β, γ = AGNI.moist.phase_change(gases["S2"], t)
            ps(tt) = species.get_Psat(gases["S2"], tt)
            @test isapprox(p_sat, ps(t); rtol=1e-12) && isapprox(β, γ; rtol=1e-12)
            @test isapprox(γ, t*log(ps(t+1)/ps(t-1))/2; rtol=1e-6)
        end
        heat(t) = AGNI.moist.phase_change(gases["S2"], t)[2] * R_GAS * t
        @test isapprox(heat(1262.5), heat(1262.0); rtol=1e-3)
        @test isapprox(heat(1300.0), heat(1262.0); rtol=1e-6)
        @test AGNI.moist.phase_change(gases["S2"], 1300.0)[3] > 50.0
    end

    # One path across a cell is as accurate as many short ones
    @testset "long_path_equals_many_short_paths" begin
        atmos = _moist_column(Dict("H2O"=>0.5, "N2"=>0.5), 315.0, 1.0; nlev=16)
        lift(t, p0, p1) = lift_parcel([atmos.gas_dat["H2O"]], false, [1.0], 0.25, t, p0, p1)[1]
        for t0 in (260.0, 400.0, 600.0)
            p = 3.0 * species.get_Psat(atmos.gas_dat["H2O"], t0) .* exp.(-(0:64) ./ 64)
            t = foldl((t, i) -> lift(t, p[i], p[i+1]), 1:64; init=t0)
            @test isapprox(lift(t0, p[1], p[end]), t; atol=1e-4)
        end
    end

    # Rain at the surface also lowers the H2O which the parcels carry
    @testset "surface_rain_lowers_the_water_of_parcels" begin
        atmos = _moist_column(Dict("H2O"=>0.5, "N2"=>0.5), 315.0, 1.0; nlev=16)
        @test AGNI.chemistry._sat_surf!(atmos)
        x_sat = species.get_Psat(atmos.gas_dat["H2O"], 315.0) / atmos.p_boa
        @test isapprox(atmos.gas_vmr["H2O"][end], x_sat; rtol=1e-6)
        @test all(isapprox(atmos.gas_cvmr[g], atmos.gas_vmr[g]) for g in ("H2O", "N2"))
    end

    # A parcel of pure steam stays on the saturation curve. It is dry above the critical point,
    #    where the saturation pressure is undefined, and passes through it without a failure.
    #    Steam that is compressed above the saturation pressure has the gradient of the curve.
    @testset "pure_steam_follows_the_saturation_curve" begin
        atmos = _moist_column(Dict("H2O"=>0.5, "N2"=>0.5), 400.0, 1.0; nlev=16)
        h2o = atmos.gas_dat["H2O"]
        for (t0, p0, p1) in ((400.0, species.get_Psat(h2o, 400.0), 1e5), (660.0, 240e5, 150e5))
            t1, f = lift_parcel([h2o], true, [1.0], 0.24, t0, p0, p1)
            @test isapprox(species.get_Psat(h2o, t1), p1; rtol=5e-3)
            @test 1.0 < f <= AGNI.moist.FLUX_FAC_MAX
        end
        t1, f = lift_parcel([h2o], true, [1.0], 0.24, 600.0, 500e5, 450e5)
        dlnp = log(species.get_Psat(h2o, 600.0) / species.get_Psat(h2o, t1))
        @test isapprox(dlnp, log(500/450); rtol=1e-2)
        #    (a saturation pressure above the total pressure counts as pure steam)
        slope = log(451/449) / log(species.get_Psat(h2o, 451.0) / species.get_Psat(h2o, 449.0))
        ∇, f = AGNI.moist.saturated_gradient([h2o], false, 0.24, 450.0,
                                                0.9*species.get_Psat(h2o, 450.0))
        @test isapprox(∇, slope; rtol=1e-3)
        @test isapprox(f, 1000.0; rtol=1e-12)
        #    (the gradient is dry above the critical point, and where the table is flat)
        for (t0, p0, p1) in ((800.0, 240e5, 150e5), (60.0, 1.5, 1.0))
            t1, f = lift_parcel([h2o], true, [1.0], 0.24, t0, p0, p1)
            @test isapprox(t1, t0 * (p1/p0)^0.24; rtol=1e-12)
            @test isapprox(f, 1.0; atol=1e-15)
        end
    end

    # Rain takes water out of a column of pure steam, but it leaves no other gas there
    @testset "pure_steam_stays_pure_after_rain" begin
        atmos = _moist_column(Dict("H2O"=>1.0), 500.0, 20.0; nlev=30, p_top=0.1)
        atmos.tmp .= 495.0 .* (atmos.p ./ atmos.p[end]) .^ 0.15
        atmosphere.set_tmpl_from_tmp!(atmos)
        @test chemistry.calc_composition!(atmos, false, false, true) == 0
        @test minimum(atmos.gas_vmr["H2O"]) < 0.5
        @test energy.convection!(atmos)
        @test all(atmos.mask_c[2:20])
        h2o = atmos.gas_dat["H2O"]
        for i in 2:20       # these cells are saturated
            dlnp = 2e-2     # slope of the saturation curve in the middle of the path
            t_mid = atmos.tmp[i] * (atmos.p[i-1]/atmos.p[i])^(_used_gradient(atmos, i)/2)
            ps(t) = species.get_Psat(h2o, t)
            slope = dlnp / log(ps(t_mid*exp(dlnp/2)) / ps(t_mid*exp(-dlnp/2)))
            @test isapprox(_used_gradient(atmos, i), slope; rtol=5e-2)
        end
    end

    # The solver needs a gradient that is continuous in temperature. The saturation table is
    #    linear between points at 0.1 K, so its local slope is a staircase. At the melting point
    #    the curve has a kink. (The gradient also does not jump at the critical point.)
    @testset "saturated_gradient_is_continuous" begin
        atmos = _moist_column(Dict("H2O"=>0.5, "N2"=>0.5), 400.0, 1.0; nlev=16)
        grad(t, p) = AGNI.moist.saturated_gradient([atmos.gas_dat["H2O"]], false, 0.25, t, p)[1]
        ∇ = grad.(380.0:0.02:382.0, 10e5)
        @test maximum(abs, diff(∇)) < 1.2 * abs(∇[end] - ∇[1]) / (length(∇) - 1)
        @test maximum(abs, diff(grad.(271.0:0.02:275.0, 1e4))) < 1e-3
        @test isapprox(grad(647.095, 400e5), grad(647.097, 400e5); atol=2e-3)
        #    (the table becomes flat at 80 K; condensation never makes the gradient steeper)
        for pure in (true, false), p in (2e-20, 1e-19)
            ∇ = [AGNI.moist.saturated_gradient([atmos.gas_dat["H2O"]], pure, 0.25, t, p)[1]
                    for t in 78.5:0.01:82.0]
            @test maximum(∇) <= 0.25 * (1 + 1e-12)
            @test maximum(abs, diff(∇)) < 0.02
        end
    end

    # Random parcels, from ice to steam above the critical point. Condensation only warms a
    #    parcel, and only where the dry parcel is saturated. The end of a path does not depend
    #    on a stop half way.
    @testset "random_parcels_are_warmed_only_by_condensation" begin
        rng = MersenneTwister(82)
        h2o = _moist_column(Dict("H2O"=>0.5, "N2"=>0.5), 400.0, 1.0; nlev=16).gas_dat["H2O"]
        n_wet = 0; ok = true; worst = 0.0; worst_crit = 0.0; worst_f = 0.0
        for k in 1:1000
            t0 = 150.0 + 800.0*rand(rng); p0 = 10.0^(1.0 + 7.5*rand(rng))
            pm = p0 * (0.8 + 0.2*rand(rng)); p1 = pm * (0.8 + 0.2*rand(rng))
            x0 = rand(rng, (0.0, 1e-6, 1.0, rand(rng)))
            x0 = min(x0, species.get_Psat(h2o, t0)/p0)
            ∇_dry = 0.15 + 0.25*rand(rng)
            lift(t, p, x, p_end) = lift_parcel([h2o], x0 > 1 - 1e-12, [x], ∇_dry, t, p, p_end)
            t1, f = lift(t0, p0, x0, p1)
            t_dry = t0 * (p1/p0)^∇_dry
            wet = x0*p1 > species.get_Psat(h2o, t_dry)
            ok &= isfinite(t1) && (t1 < t0) && (1.0 <= f <= AGNI.moist.FLUX_FAC_MAX)
            ok &= wet ? (t1 > t_dry - 1e-9) : isapprox(t1, t_dry; rtol=1e-12) && (f < 1 + 1e-12)
            tm, fa = lift(t0, p0, x0, pm)
            tb, fb = lift(tm, pm, min(x0, species.get_Psat(h2o, tm)/pm), p1)
            #    (the latent heat goes to zero steeply at the critical point)
            if wet && (t1 < h2o.T_crit < t0)
                worst_crit = max(worst_crit, abs(tb - t1))
            else
                worst = max(worst, abs(tb - t1))
            end
            #    (the flux factor is the mean over the path, of which a part can be dry)
            f_mean = (fa*log(p0/pm) + fb*log(pm/p1)) / log(p0/p1)
            worst_f = max(worst_f, abs(f_mean/f - 1.0))
            n_wet += wet
        end
        @test ok
        @test worst < 0.05
        @test 0.0 < worst_crit < 0.5
        @test worst_f < 0.01
        @test 100 < n_wet < 900   # both branches are sampled
    end

    # Velocity and flux of `convection!` against a calculation by hand from the dry scheme:
    #    w ~ s^(1/2) and F ~ f s^(3/2), where s is the excess of the gradient over neutral.
    #    The water at the ground, in the parcel, and in the cell are all different.
    @testset "convection_flux_matches_calculation_by_hand" begin
        mix = MIXTURES["steam in H2 and CO2"][1]
        for coldtrap in (true, false)
            a, b = [_moist_column(mix, 420.0, 10.0; nlev=16, p_top=2.0, mlt_moist=m,
                                    coldtrap=coldtrap, Kzz_type=3) for m in (true, false)]
            for atmos in (a, b)
                atmos.tmp .= 420.0 .* (atmos.p ./ atmos.p[end]) .^ 0.29
                atmos.tmp[end-5] -= 25.0        # dry air is stable below this cell
                atmos.gas_vmr["H2"] .= range(0.30, 0.45, length=16)
                atmos.gas_vmr["CO2"] .= 0.75 .- atmos.gas_vmr["H2"]
                atmosphere.set_tmpl_from_tmp!(atmos)
                atmosphere.calc_layer_props!(atmos)
                atmos.gas_cvmr["H2O"] .= range(0.05, 0.35, length=16)
                atmos.gas_cvmr["H2O"][end-2:end] .= [0.5, 0.35, 0.2]
                @test energy.convection!(atmos)
            end

            h2o = a.gas_dat["H2O"]
            x_low = a.gas_cvmr["H2O"][end]
            n_wet = 0
            for i in 16:-1:2
                x_sat = species.get_Psat(h2o, a.tmp[i]) / a.p[i]
                x_low = coldtrap ? min(x_low, x_sat) : x_sat
                b.mask_c[i] || continue
                lnp   = log(a.p[i]/a.p[i-1])
                ∇_pr  = log(a.tmp[i]/a.tmp[i-1]) / lnp
                s_dry = ∇_pr - _used_gradient(b, i)
                t1, f = lift_parcel([h2o], false, [min(x_low, a.gas_cvmr["H2O"][i])], ∇_pr - s_dry,
                                    a.tmp[i], a.p[i], a.p[i-1])
                s = max(0.0, ∇_pr - log(a.tmp[i]/t1)/lnp)
                @test isapprox(a.w_conv[i], b.w_conv[i]*(s/s_dry)^0.5; rtol=1e-6)
                @test isapprox(a.flux_cdry[i], b.flux_cdry[i]*f*(s/s_dry)^1.5; rtol=1e-6)
                @test isapprox(a.Kzz[i], b.Kzz[i]*(s/s_dry)^0.5; rtol=1e-6)
                n_wet += f > 1.5
            end
            @test n_wet > 5
        end
    end

    # The option changes nothing, to the last bit, where water does not condense
    @testset "no_condensation_is_dry" begin
        run(; mix=MIXTURES["steam in H2 and CO2"][1], tmp=420.0, kwargs...) = begin
            atmos = _moist_column(mix, tmp, 10.0; nlev=16, kwargs...)
            atmos.tmp .= tmp .* (atmos.p ./ atmos.p[end]) .^ 0.31
            tmp > 647.1 && clamp!(atmos.tmp, 648.0, Inf)
            atmosphere.set_tmpl_from_tmp!(atmos)
            atmosphere.calc_layer_props!(atmos)
            energy.convection!(atmos)
            (atmos.flux_cdry, atmos.w_conv, atmos.Kzz)
        end
        @test run(tmp=2000.0) == run(tmp=2000.0, mlt_moist=false)
        #    (a trace of water does condense, but it carries no heat)
        trace = Dict("H2O"=>1e-12, "H2"=>0.6, "CO2"=>0.4)
        for (a, b) in zip(run(mix=trace), run(mix=trace, mlt_moist=false))
            @test maximum(b) > 0.0
            @test isapprox(a, b; rtol=1e-6)
        end
        @test run() != run(mlt_moist=false)
        @test run(condensates=String[]) == run(condensates=String[], mlt_moist=false)
    end

    # Convection stops at the amount of vapour of Leconte et al. (2017): Equation 17 with the
    #    slope of AGNI's saturation curve, and their Table 1 with the slope of that table
    #    https://doi.org/10.1051/0004-6361/201629140
    @testset "critical_amount_of_heavy_vapour" begin
        for (gas, t, γ_table, q_table) in (("CH4", 80.0, 12.0, 0.10), ("NH3", 150.0, 19.0, 0.062),
                                            ("H2O", 300.0, 16.0, 0.070))
            gases = _moist_column(_in_h2_he(Dict(gas=>0.1)), 300.0, 1.0; nlev=16, condensates=[gas]).gas_dat
            vap = gases[gas]; m_dry = 0.85*gases["H2"].mmw + 0.15*gases["He"].mmw
            δ(x) = AGNI.moist.expansion([vap], [true], [x], _rho_ideal([vap], m_dry), t,
                                        species.get_Psat(vap, t)/x)
            @test (δ(1e-6) > 0.999) && (δ(0.05) < -1.0)
            lo, hi = 1e-6, 0.05     # mole fraction at which δ=0
            for _ in 1:60
                mid = (lo + hi)/2
                δ(mid) > 0 ? (lo = mid) : (hi = mid)
            end
            q = lo*vap.mmw / (lo*vap.mmw + (1 - lo)*m_dry)
            γ = AGNI.moist.phase_change(vap, t)[3]
            # (the slope over 2 K misses the formula by (γ K/T)^2/6 at most, which is 0.4 % for CH4)
            @test isapprox(q, 1/((1 - m_dry/vap.mmw)*γ); rtol=(γ/t)^2/6)
            @test isapprox(q*γ/γ_table, q_table; rtol=0.03)
        end
    end

    # Near a pure vapour, gas that is warmer than saturation would boil. The slope stays that of
    #    Equation 16 there.
    @testset "expansion_near_pure_vapour" begin
        for (vap, dry, t) in (("H2O", "H2", 300.0), ("H2O", "H2", 500.0), ("NH3", "CH4", 150.0))
            gases = _moist_column(Dict(vap=>0.5, dry=>0.5), 300.0, 1.0; nlev=16, condensates=[vap]).gas_dat
            v = gases[vap]; m = gases[dry].mmw; γ = AGNI.moist.phase_change(v, t)[3]
            for x in (0.5, 0.9, 0.96, 0.99, 0.999)
                δ = AGNI.moist.expansion([v], [true], [x], _rho_ideal([v], m), t, species.get_Psat(v, t)/x)
                # (the slope is taken over 1 K below the boiling point)
                @test isapprox(1 - δ, x*γ*(v.mmw - m)/(x*v.mmw + (1 - x)*m); rtol=0.01 + 0.6*γ/t)
            end
            for x in (1.0, 1.0 + 1e-12)         # at the boiling point
                @test AGNI.moist.expansion([v], [true], [1.0], _rho_ideal([v], m), t, species.get_Psat(v, t)/x) < 0.0
            end
        end
    end

    # The thermal expansion follows AGNI's own density, also where the gas is not ideal
    @testset "expansion_of_a_real_gas" begin
        a, b = [_moist_column(Dict("H2O"=>0.3, "H2"=>0.7), 600.0, 400.0; nlev=16, p_top=300.0, real_gas=r) for r in (true, false)]
        gases = [a.gas_dat[g] for g in ("H2O", "H2")]; t = 600.0; p = species.get_Psat(gases[1], t)/0.3
        function rho(t)
            x = [species.get_Psat(gases[1], t)/p, 1 - species.get_Psat(gases[1], t)/p]
            return AGNI.density.calc_rho_mix(gases, x, t, p, sum(x .* [g.mmw for g in gases]))
        end
        δ_ref = -log(rho(t + 1)/rho(t - 1))/log((t + 1)/(t - 1))
        δ(c) = AGNI.moist.expansion([c.gas_dat["H2O"]], [true], [0.3], AGNI.energy.convect._density(c, ["H2"], 16), t, p)
        @test isapprox(δ(a), δ_ref; rtol=1e-3)
        @test abs(δ(b) - δ_ref) > 0.05*abs(δ_ref)
    end

    # The density table of H2 begins at 101 K. Colder gas with only a trace of water convects as
    #    without the stop of convection, and at 1 bar it stays close to an ideal gas.
    @testset "traces_of_vapour_do_not_stop_convection_in_cold_gas" begin
        for t in (80.0, 99.0, 130.0), p in (1e-3, 1.0)
            a, b, c = [_heavy_column(Dict("H2O"=>0.05, "H2"=>0.95), t, p, 0.45; nlev=16, p_top=p/20,
                                        real_gas=true, mlt_kstop=K) for K in (Inf, 0.03, 0.0)]
            @test a.tmp[1] < 101.0 && any(a.flux_cdry .> 0.0)
            for d in (b, c)
                @test !any(d.mask_stop) && isapprox(d.flux_cdry, a.flux_cdry; rtol=0.02)
            end
        end
    end

    # The solver tries cells at its lowest temperature of 3 K, and a parcel that rises there gets below 1 K
    @testset "cells_at_the_lowest_temperature_have_finite_fluxes" begin
        gases = _moist_column(_in_h2_he(Dict("SO2"=>0.005)), 300.0, 1.0; nlev=16, condensates=["SO2"]).gas_dat
        vaps = [gases["SO2"]]; rho = _rho_ideal(vaps, 0.85*gases["H2"].mmw + 0.15*gases["He"].mmw)
        for t in (0.4, 0.97, 1.0, 3.0)      # without vapour it is ideal gas
            @test isapprox(AGNI.moist.expansion(vaps, [false], [0.0], rho, t, 10.0), 1.0; rtol=1e-9)
        end
        for real_gas in (false, true)
            atmos = _heavy_column(_in_h2_he(Dict("SO2"=>0.005)), 150.0, 1.0, 0.2; nlev=16, p_top=1e-4,
                                    condensates=["SO2"], real_gas=real_gas, mlt_kstop=0.3)
            tmp = copy(atmos.tmp)
            for i in 1:15
                atmos.tmp .= tmp; atmos.tmp[i:i+1] .= 3.0
                atmosphere.calc_layer_props!(atmos)
                @test energy.convection!(atmos) && all(isfinite, atmos.flux_cdry)
            end
        end
    end

    # The effects of 2 heavy vapours add up: each alone lets convection go on, but not both
    @testset "heavy_vapours_add_up" begin
        cond = ["CO2", "H2S"]
        gases = _moist_column(_in_h2_he(Dict("CO2"=>0.1, "H2S"=>0.1)), 300.0, 1.0; nlev=16,
                                condensates=cond).gas_dat
        vaps = [gases[c] for c in cond]; m_dry = 0.85*gases["H2"].mmw + 0.15*gases["He"].mmw
        δ(on, t, p) = AGNI.moist.expansion(vaps[on], [true for _ in on], ones(length(on)),
                                            _rho_ideal(vaps[on], m_dry), t, p)
        # (the slopes are taken over 2 K, in which the vapour changes by 20 %)
        for on in ([1], [2], [1, 2]), t in (156.0, 170.0), p in (8e5, 5e6)
            x = [species.get_Psat(v, t)/p for v in vaps[on]]
            γ = [AGNI.moist.phase_change(v, t)[3] for v in vaps[on]]
            m = [v.mmw - m_dry for v in vaps[on]]
            @test isapprox(δ(on, t, p), 1 - sum(x .* γ .* m)/(m_dry + sum(x .* m)); rtol=1e-3, atol=2e-3)
        end
        @test (δ([1], 156.0, 8e5) > 0.1) && (δ([2], 156.0, 8e5) > 0.1) && (δ([1, 2], 156.0, 8e5) < -0.1)
    end

    # NH3 has the flatter saturation curve. Next to enough SO2 it would evaporate in a rising
    #    parcel, so that it is not one of the vapours which set the density of the parcel.
    @testset "vapour_that_would_evaporate_does_not_count" begin
        cond = ["SO2", "NH3"]
        gases = _moist_column(Dict("SO2"=>0.2, "NH3"=>0.4, "N2"=>0.4), 235.0, 1.0; nlev=16,
                                condensates=cond).gas_dat
        vaps = [gases[c] for c in cond]; m_dry = gases["N2"].mmw; rho = _rho_ideal(vaps, m_dry); n = zeros(Int, 3); n_edge = 0
        for t in 240.0:2.0:278.0, p_rel in 1.05:0.2:2.95, ∇_dry in (0.12, 0.15, 0.2, 0.28)
            p = p_rel * sum(species.get_Psat(v, t) for v in vaps); p1 = p*(1 - 1e-4)
            x = [species.get_Psat(v, t)/p for v in vaps] .* [1.0, 1.0 - 1e-12]    # round-off in NH3
            # not within 0.1 % of the limit of evaporation, where the finite path of the reference counts
            wet_near = [AGNI.moist.saturated_gradient(vaps, false, ∇_dry*e, t, p)[3] for e in (0.999, 1.001)]
            wet_near[1] == wet_near[2] || (n_edge += 1; continue)
            _, _, δ, δ_min, stop = lift_parcel(vaps, false, x, ∇_dry, t, p, p1; rho=rho)
            _, _, _, δ_ref, wet = _budget_moles(vaps, x, m_dry, ∇_dry, t, p, p1; n=1)
            @test wet_near[1] == wet
            @test isapprox(δ_min, δ_ref; rtol=0.02, atol=5e-3) && (stop ≈ (δ_ref < 0.0))
            @test (δ_ref < 0.0) || isapprox(δ, δ_ref; rtol=0.02, atol=5e-3)
            δ_all = AGNI.moist.expansion(vaps, [true, true], x, rho, t, p)
            n .+= (wet == [true, false], all(wet), (wet == [true, false]) && (δ_ref < 0.0 < δ_all))
        end
        @test all(n .> 5) && (n_edge < 10)
    end

    # A vapour that stops to condense keeps its moles, until it is saturated again. NH3 does so
    #    near its critical point, and next to the heat of SO2. The rain of one gas can also saturate
    #    the next ones at once, or where the critical point of a gas is on the path.
    @testset "vapours_leave_and_join_on_the_way_up" begin
        gases = merge(_moist_column(Dict("H2O"=>0.1, "NH3"=>0.2, "SO2"=>0.2, "H2"=>0.5), 300.0, 1.0; nlev=16).gas_dat,
                      _moist_column(Dict("CO2"=>0.2, "N2"=>0.8), 300.0, 1.0; nlev=16, condensates=["CO2"]).gas_dat)
        ps(c, t) = species.get_Psat(gases[c], t)
        for (names, x, dry, ∇_dry, t0, p0, s1, atol) in (
                (["NH3"], [0.1], "H2", 0.28, 404.0, ps("NH3", 404.0)/0.1, 0.6, 0.02),
                (["SO2"], [0.1], "H2", 0.28, 429.0, ps("SO2", 429.0)/0.1, 0.6, 0.02),
                (["SO2", "NH3"], [0.3, 0.6], "N2", 0.12, 245.0, 1.2e5, 0.4, 0.02),
                (["H2O", "SO2", "NH3"], [0.55, 0.12, 0.11], "H2", 0.25, 260.0, 4*ps("NH3", 260.0), 0.2, 0.02),
                (["H2O", "CO2"], [0.02, 0.98*ps("CO2", 295.65)/(5e7*exp(-0.125))], "H2", 0.28, 306.18, 5e7, 0.25, 0.05))
            vaps = [gases[c] for c in names]; p1 = p0*exp(-s1)
            t_ref, r_ref, len, δ_ref, _ = _budget_moles(vaps, x, gases[dry].mmw, ∇_dry, t0, p0, p1)
            for light in (true, false), order in (1:length(x), length(x):-1:1)
                r = light ? nothing : _rho_ideal(vaps[order], gases[dry].mmw)
                t1, _, _, δ_min, stop = lift_parcel(vaps[order], false, x[order], ∇_dry, t0, p0, p1; rho=r)
                @test isapprox(t1, t_ref; atol=atol)
                light || @test isapprox(stop*s1, len; atol=2e-3) && ((δ_min < 0.0) == (δ_ref < 0.0))
            end
        end
    end

    # The saturation curve of S2 is numerical from 1263 K on. It must not stop convection there.
    @testset "numerical_curve_of_s2_does_not_stop_convection" begin
        s2 = _moist_column(Dict("S2"=>0.1, "H2"=>0.9), 1000.0, 1.0; nlev=16, condensates=["S2"]).gas_dat["S2"]
        δ(t) = AGNI.moist.expansion([s2], [true], [0.1], _rho_ideal([s2], 2.016e-3), t,
                                    species.get_Psat(s2, t)/0.1)
        @test maximum(δ, 600.0:50.0:1250.0) < -5.0
        @test all(isapprox.(δ.(1262.0:3.0:1312.0), 1.0; atol=1e-3))
        @test maximum(abs, diff(δ.(1245.0:0.1:1265.0))) < 0.15      # no jump
        # finite where S2 alone would boil
        @test all(x -> isfinite(AGNI.moist.expansion([s2], [true], [1.0], _rho_ideal([s2], 2.016e-3), 1265.0,
                                                    species.get_Psat(s2, 1265.0)/x)), (1.0 - 1e-12, 1.0, 1.0 + 1e-12))
    end

    # A layer without convection has the thickness and the temperature at its top which follow
    #    from the energy that mixing carries. Without rain, the vapour would carry less.
    @testset "mixing_carries_the_flux_through_a_stopped_layer" begin
        gases = _moist_column(Dict("H2O"=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16).gas_dat
        h2o = gases["H2O"]; rho = _rho_ideal([h2o], gases["H2"].mmw)
        for (t0, x0, p_rel, load) in ((550.0, 0.3, 0.2, 2e3), (550.0, 0.3, 0.8, 3e4), (550.0, 0.3, 0.8, 50.0),
                                        (360.0, 0.1, 0.5, 100.0), (600.0, 0.6, 0.3, 1e4), (300.0, 0.004, 0.5, 10.0))
            p0 = species.get_Psat(h2o, t0)/x0; p1 = p_rel*p0
            lift(l) = lift_parcel([h2o], false, [x0], 0.28, t0, p0, p1; rho=rho, load=l)
            t1, _, δ, δ_min, stop = lift(load)
            t1_ref, p_ref = _budget_layer(gases, 0.28, t0, p0, p1, load)
            @test isapprox(t1, t1_ref; atol=0.5)
            @test isapprox(stop, log(p0/p_ref)/log(p0/p1); rtol=0.03)
            @test (δ_min < 0.0) == (stop > 0.0) == (x0 > 0.01)
            @test 0.0 <= δ <= 1.0
            if x0 > 0.2
                t1_no, p_no = _budget_layer(gases, 0.28, t0, p0, p1, load; rain=false)
                @test (abs(t1 - t1_no) > 1.0) || !isapprox(stop, log(p0/p_no)/log(p0/p1); rtol=0.1)
            end

            # without a flux, the gas in the layer follows the moist gradient
            @test isapprox(lift(1e-9)[1], lift(0.0)[1]; atol=1e-3)

            # the search for the flux finds the one that was put in
            conv = 1e6; mix = 0.3
            part = 1.0 - stop
            excess = part > 0.0 ? part*(load*mix/(conv*(1.0 + (lift(load)[2] - 1.0)/part)*sqrt(δ)))^(2/3) : 0.0
            t_up = t1*exp(-excess*log(p0/p1))
            δ_conv = _fine_path([h2o], [x0], rho, 0.28, t0, p0, p1, load; n=80000)[3][1]
            @test (part < 0.02) || isapprox(δ, δ_conv; atol=0.01)
            for guess in (1e-3, 1e3, 1e9)
                stop > 0.0 || continue
                @test isapprox(AGNI.moist.stopped_flux(lift, t_up, log(p0/p1), conv, mix, guess), load*mix; rtol=1e-6)
            end
        end
    end

    # The layer without convection can start inside of a cell, as for S2 below the end of its curve.
    #    The path is that of small steps.
    @testset "stopped_layer_starts_inside_a_cell" begin
        # the response of S2 sets in below 1262 K; its curve has a kink there, worth 1 K
        gases = _moist_column(Dict("S2"=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16, condensates=["S2"]).gas_dat
        v = [gases["S2"]]; rho = _rho_ideal(v, gases["H2"].mmw)
        for (t0, x0, lnp, load) in ((1264.0, 0.1, 0.3, 30.0), (1264.0, 0.05, 0.3, 30.0), (1262.0, 0.1, 0.2, 1e3))
            p0 = species.get_Psat(v[1], t0)/x0
            lift(l; s=lnp) = lift_parcel(v, false, [x0], 0.28, t0, p0, p0*exp(-s); rho=rho, load=l)
            t_ref, len, δ_ref = _fine_path(v, [x0], rho, 0.28, t0, p0, p0*exp(-lnp), load; n=40000)
            t1, _, δ, δ_min, stop = lift(load)
            @test (0.02 < len[1]) && (0.02 < len[2])
            @test isapprox(t1, t_ref; atol=1.5) && isapprox(stop, len[2]/lnp; atol=0.03)
            @test isapprox(δ, δ_ref[1]; atol=0.03)
            @test t1 < lift(0.0)[1] - 1.0
            # the layer counts as soon as it reaches into the path
            load < 100.0 || continue
            for s in len[1] .* (0.8, 1.2)
                @test (lift(0.0; s=s)[4] < 0.0) == (lift(load; s=s)[5] > 0.0) == (s > len[1])
            end
        end
    end

    # A layer without convection can be much thinner than a cell: S2 at the end of its curve, and H2O
    #    around its melting point. A longer path never misses what a shorter one finds.
    @testset "thin_layers_inside_a_cell" begin
        for (name, t0, x0, p0, s_all) in (("S2", 1271.0, 0.0086, 0.0, (0.15, 0.25, 0.5)), ("S2", 1265.0, 0.005, 0.0, (0.5, 1.0)),
                                            ("H2O", 274.2, 0.006568, 100403.434, (0.043, 0.12, 0.45)))
            gases = _moist_column(Dict(name=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16, condensates=[name]).gas_dat
            v = [gases[name]]; rho = _rho_ideal(v, gases["H2"].mmw); (p0 > 0.0) || (p0 = species.get_Psat(v[1], t0)/x0)
            paths = [lift_parcel(v, false, [x0], 0.28, t0, p0, p0*exp(-s); rho=rho) for s in s_all]
            @test all(diff([q[4] for q in paths]) .< 1e-3)
            for (q, s) in zip(paths, s_all)
                t_ref, len, _ = _fine_path(v, [x0], rho, 0.28, t0, p0, p0*exp(-s), 0.0; n=20000)
                # (a kink of the curve in one of the 8 steps of the path is worth 1 K)
                @test isapprox(q[1], t_ref; atol=1.2) && isapprox(q[5]*s, len[2]; rtol=0.3)
                @test (0.005 < len[2] < 0.014) && (q[4] < 0.0)
            end
        end
        # the thickness of a layer does not depend on the length of the path above it
        gases = _moist_column(Dict("H2O"=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16).gas_dat
        v = [gases["H2O"]]; rho = _rho_ideal(v, gases["H2"].mmw); x0 = [0.006568]
        for p0 in (100450.0, 100500.0, 100550.0)
            len = [s*lift_parcel(v, false, x0, 0.28, 274.2, p0, p0*exp(-s); rho=rho)[5] for s in (0.043, 0.12, 0.45)]
            @test all(isapprox.(len, len[1]; atol=2e-3)) && (minimum(len) > 1e-4) && (0.001 < len[1] < 0.005)
        end
    end

    # Where ice melts, a parcel in the layer without convection gets lighter, and outside of the layer
    #    heavier. It then stays at δ=0, and its gradient hardly depends on the flux.

    @testset "lowest_expansion_on_the_path" begin
        # it sets the speed without mixing, and can lie at a kink of the saturation curve
        gases = _moist_column(Dict("S2"=>0.1, "CO2"=>0.1, "H2"=>0.8), 300.0, 1.0; nlev=16, condensates=["S2", "CO2"]).gas_dat
        for (name, t0, x0) in (("S2", 1266.0, 0.005), ("CO2", 230.0, 0.004))
            v = [gases[name]]; rho = _rho_ideal(v, gases["H2"].mmw); p0 = species.get_Psat(v[1], t0)/x0
            δ_ref = _fine_path(v, [x0], rho, 0.28, t0, p0, p0*exp(-1.0), 0.0; n=20000)[4]
            @test isapprox(lift_parcel(v, false, [x0], 0.28, t0, p0, p0*exp(-1.0); rho=rho)[4], δ_ref; atol=0.003)
        end
    end

    @testset "parcel_stays_at_the_edge_of_a_layer" begin
        gases = _moist_column(Dict("H2O"=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16).gas_dat
        v = [gases["H2O"]]; rho = _rho_ideal(v, gases["H2"].mmw); p0 = 100403.434; p1 = p0*exp(-0.12)
        lift(l) = lift_parcel(v, false, [0.006568], 0.28, 274.2, p0, p1; rho=rho, load=l)
        for load in (0.1, 1.0, 10.0)
            @test isapprox(lift(load)[1], _fine_path(v, [0.006568], rho, 0.28, 274.2, p0, p1, load; n=100000)[1]; atol=0.02)
        end
        @test isapprox(lift(1e3)[1], lift(10.0)[1]; atol=0.01) && (lift(1e3)[1] < lift(0.0)[1] - 0.05)
    end

    # Below its triple point, the saturation curve is steeper. A layer without convection can then
    #    end just above this point, and the gas would get heavy again below it.
    @testset "layer_ends_above_the_triple_point" begin
        gases = _simple_curves!(_moist_column(Dict("CO2"=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16, condensates=["CO2"]).gas_dat)
        co2 = gases["CO2"]; rho = _rho_ideal([co2], gases["H2"].mmw); t0 = 230.0; sp = AGNI.species
        curve = co2.sat_P .+ 9.0 .* log10.(min.(co2.sat_T ./ 216.6, 1.0))
        co2.sat_I = sp.extrapolate(sp.interpolate((co2.sat_T,), curve, sp.Gridded(sp.Linear())), sp.Flat())
        δ(t, p) = AGNI.moist.expansion([co2], [true], [species.get_Psat(co2, t)/p], rho, t, p)
        for (δ_max, part) in ((0.015, 20.0), (0.015, 200.0), (0.004, 200.0), (0.001, 200.0))    # gradient of the layer
            lo, hi = 1e6, 1e10      # pressure at which δ=δ_max at 217.6 K, where it is largest
            for _ in 1:60
                mid = sqrt(lo*hi)
                δ(217.6, mid) > δ_max ? (hi = mid) : (lo = mid)
            end
            @test (δ(220.0, hi) < 0.0 < δ(217.6, hi)) && (δ(215.0, hi) < -0.1)
            x0 = [species.get_Psat(co2, t0)/hi]
            s1 = 0.8/part; load = part*rho(x0, t0, hi)
            t1, _, _, _, stop = lift_parcel([co2], false, x0, 0.28, t0, hi, hi*exp(-s1); rho=rho, load=load)
            t_ref, len, _ = _fine_path([co2], x0, rho, 0.28, t0, hi, hi*exp(-s1), load; n=32000)
            @test isapprox(t1, t_ref; atol=0.05) && isapprox(stop*s1, len[2]; rtol=2e-3)
            @test (δ_max < 0.01) || ((t1 > 217.0) == (part > 100.0))
        end

        # H2S has such a range, 0.3 K wide, where the parts of its curve join
        gases = _moist_column(Dict("H2S"=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16, condensates=["H2S"]).gas_dat
        h2s = [gases["H2S"]]; rho = _rho_ideal(h2s, gases["H2"].mmw); p0 = 1.623e7; p1 = p0*exp(-0.00126)
        x0 = [species.get_Psat(h2s[1], 226.0)/p0]
        t1, _, _, _, stop = lift_parcel(h2s, false, x0, 0.28, 226.0, p0, p1; rho=rho, load=4128.562)
        t_ref, len, _ = _fine_path(h2s, x0, rho, 0.28, 226.0, p0, p1, 4128.562; n=64000)
        @test isapprox(t1, t_ref; atol=0.02) && isapprox(stop*0.00126, len[2]; rtol=2e-3)
    end

    # The gradient in a layer without convection is steeper than that of a rising parcel. A gas that
    #    would evaporate in the parcel can rain out there, and it then carries heat as the others do.
    @testset "all_gases_that_rain_out_carry_the_flux" begin
        gases = _simple_curves!(_moist_column(Dict("CO2"=>0.2, "H2S"=>0.2, "SO2"=>0.1, "NH3"=>0.1, "H2"=>0.3, "N2"=>0.1), 300.0, 1.0; nlev=16,
                                condensates=["CO2", "H2S", "SO2", "NH3"]).gas_dat); n = 0
        for (names, dry, ∇_dry, t0, x_rel, p0, load) in ((["CO2", "H2S", "SO2"], "H2", 0.15, 266.0, [0.9, 1.0, 1.0], 9e6, 900.0),
                                                    (["SO2", "NH3"], "N2", 0.12, 260.0, [1.0, 0.95], 6e5, 100.0),
                                                    (["SO2", "NH3"], "N2", 0.12, 260.0, [1.0, 1.0], 6e5, 10.0))
            v = [gases[c] for c in names]; rho = _rho_ideal(v, gases[dry].mmw); m = gases[dry].mmw
            x0 = x_rel .* [species.get_Psat(q, t0) for q in v] ./ p0; p1 = p0*exp(-0.05)
            t1, _, _, _, stop = lift_parcel(v, false, x0, ∇_dry, t0, p0, p1; rho=rho, load=load)
            t_ref, r, len, _, wet = _budget_moles(v, x0, m, ∇_dry, t0, p0, p1; load=load, n=4000)
            @test isapprox(t1, t_ref; atol=0.1) && isapprox(stop*0.05, len; atol=2e-3)
            n += any(.!wet .& (r .< 0.999*x0))      # would evaporate in the parcel, and rains out here
        end
        @test n > 0
    end

    # With very weak mixing, the layer without convection is thinner than the round-off of the path
    @testset "very_weak_mixing" begin
        gases = _moist_column(Dict("SO2"=>0.2, "NH3"=>0.4, "H2O"=>0.1, "N2"=>0.2, "H2"=>0.1), 300.0, 1.0; nlev=16,
                                condensates=["SO2", "NH3", "H2O"]).gas_dat
        for (names, dry, t0, x_rel, p_rel, ∇_dry, t1) in ((["H2O"], "H2", 500.0, 1.0, 1/0.3, 0.28, 250.0),
                                                            (["SO2", "NH3"], "N2", 260.0, 0.9, 1.6, 0.12, 200.0))
            v = [gases[c] for c in names]; rho = _rho_ideal(v, gases[dry].mmw)
            p_sat = [species.get_Psat(q, t0) for q in v]; p0 = p_rel*sum(p_sat)
            lift(l) = lift_parcel(v, false, x_rel .* p_sat ./ p0, ∇_dry, t0, p0, p0*exp(-0.5); rho=rho, load=l)
            flux = [AGNI.moist.stopped_flux(lift, t1, 0.5, 1e8, 10*K, 1.0) for K in (1e-8, 1e-6, 1e-4, 1.0)]
            @test all(isapprox.(flux[1:3], flux[1]; rtol=1e-6)) && (0.0 < flux[1] < flux[4] < 1.01*flux[1])
        end
    end

    # The flux through a stopped layer goes to zero with the excess of the gradient, also where
    #    ice melts on the path
    @testset "flux_goes_to_zero_with_the_excess" begin
        gases = _moist_column(Dict("H2O"=>0.1, "H2"=>0.9), 300.0, 1.0; nlev=16).gas_dat
        h2o = gases["H2O"]; rho = _rho_ideal([h2o], gases["H2"].mmw)
        for t0 in (270.0, 274.0, 274.9, 276.0, 278.0, 480.0), x0 in (0.1, 0.3)
            p0 = species.get_Psat(h2o, t0)/x0; s1 = 0.25
            lift(l) = lift_parcel([h2o], false, [x0], 0.28, t0, p0, p0*exp(-s1); rho=rho, load=l)
            t1 = lift(0.0)[1]
            @test isapprox(lift(1e-12)[1], t1; rtol=1e-10)
            flux = [AGNI.moist.stopped_flux(lift, t1*(1 - e), s1, 1e6, 0.3, 1.0) for e in (1e-6, 1e-7)]
            @test isapprox(flux[1]/flux[2], 10.0; rtol=0.01) && (flux[2] > 0.0)
        end
    end

    # In a column, the edges with heavy vapour carry heat by mixing only. The flux lies between
    #    no convection and a convection that never stops, and it follows from the layer.
    @testset "column_with_heavy_vapour" begin
        mix = Dict("H2O"=>0.3, "H2"=>0.7); opts = (nlev=40, p_top=0.5, Kzz_type=2)
        a, b, c = [_heavy_column(mix, 480.0, 50.0, 0.27; mlt_kstop=K, opts...) for K in (Inf, 0.03, 0.0)]
        h2o = a.gas_dat["H2O"]; m_dry = a.gas_dat["H2"].mmw; n_stop = 0; n_slow = 0
        for i in 40:-1:2
            a.mask_c[i] || continue
            x_sat = species.get_Psat(h2o, a.tmp[i])/a.p[i]
            δ = x_sat > 0.3 ? 1.0 : AGNI.moist.expansion([h2o], [true], [x_sat], _rho_ideal([h2o], m_dry),
                                                            a.tmp[i], a.p[i])
            if δ < 0.0
                n_stop += 1
                @test !b.mask_c[i] && !c.mask_c[i] && (b.w_conv[i] == c.w_conv[i] == c.flux_cdry[i] == 0.0)
                @test (0.0 < b.flux_cdry[i] < a.flux_cdry[i]) && (b.Kzz[i] == 0.03)
            elseif x_sat < 0.3
                n_slow += 1
                @test b.mask_c[i] && (0.0 < c.w_conv[i] <= b.w_conv[i] < a.w_conv[i])
                @test isapprox((c.w_conv[i]/a.w_conv[i])^2, δ; atol=0.02)
                @test δ - 0.01 < (b.w_conv[i]/a.w_conv[i])^2 < δ + 0.2
                @test isapprox(b.flux_cdry[i]/a.flux_cdry[i], b.w_conv[i]/a.w_conv[i]; rtol=1e-9)
            end
        end
        @test (n_stop > 3) && (n_slow > 3)
    end

    # In the order of the solver: rain first, then the fluxes. A change of the temperatures by the
    #    step of the finite differences changes the flux smoothly.
    @testset "column_after_rain_with_heavy_vapour" begin
        function flux(scale; K=0.03)
            a = _heavy_column(Dict("H2O"=>0.2, "NH3"=>0.05, "H2"=>0.75), 480.0, 50.0, 0.27; nlev=30, p_top=0.5,
                                mlt_kstop=K, condensates=["H2O", "NH3"])
            a.tmp .*= scale
            atmosphere.set_tmpl_from_tmp!(a)
            chemistry.calc_composition!(a, false, false, true) == 0 || error("Composition failed")
            energy.convection!(a) || error("Convection failed")
            return a.flux_cdry[2:end-1], a.mask_c[2:end-1]
        end
        (f, conv), (f_free, conv_free) = flux(1.0), flux(1.0; K=Inf)
        @test sum(conv_free .& .!conv) > 3
        @test all(0.0 .< f[conv_free] .<= f_free[conv_free]) && (sum(f_free) > 1.5*sum(f))
        slopes = [(flux(1 + e)[1] .- flux(1 - e)[1]) ./ (2e*maximum(f)) for e in (1e-6, 1e-7)]
        @test maximum(abs, slopes[1] .- slopes[2]) < 0.02*maximum(abs, slopes[1])
    end

    # Outside of the convecting gas, Kzz continues from there. A layer without convection keeps
    #    its own mixing and does not change that.
    @testset "stopped_layer_keeps_its_mixing" begin
        for K in (0.03, 0.0)
            a = _heavy_column(Dict("H2O"=>0.3, "H2"=>0.7), 480.0, 50.0, 0.27; nlev=40, p_top=0.5, Kzz_type=2, mlt_kstop=K)
            free = _heavy_column(Dict("H2O"=>0.3, "H2"=>0.7), 480.0, 50.0, 0.27; nlev=40, p_top=0.5, Kzz_type=2)
            stopped = free.mask_c .& .!a.mask_c; top = findfirst(a.mask_c)
            @test energy.fill_Kzz!(a)
            @test (sum(stopped) > 3) && all(isapprox.(a.Kzz[stopped], K; atol=1e-12))
            above = [i for i in 1:top-1 if !stopped[i]]
            @test all(isapprox.(a.Kzz[above], a.Kzz[top] .* (a.pl[above] ./ a.pl[top]) .^ a.Kzz_power; rtol=1e-9))
            a.Kzz_floor = 0.5       # the smallest mixing that the user accepts
            @test energy.convection!(a) && energy.fill_Kzz!(a) && all(isapprox.(a.Kzz[stopped], 0.5; rtol=1e-12))
            a.num_heavy = 3
            energy.reset_fluxes!(a)
            @test !any(a.mask_stop) && (a.num_heavy == 0)
        end
    end

    # The search for the flux through a stopped layer runs again only if one of its inputs has
    #    changed. A column that it has seen before must get the flux of a new column, to the last bit.
    @testset "stopped_layer_remembers_its_flux" begin
        mix = Dict("H2O"=>0.3, "NH3"=>0.1, "H2"=>0.4, "He"=>0.2)    # NH3 does not condense, but it has weight
        a = _heavy_column(mix, 480.0, 50.0, 0.27; nlev=40, p_top=0.5, mlt_kstop=0.03, condensates=["H2O", "NH3"])
        i = findlast(a.mask_stop); f = copy(a.flux_cdry)
        a.stop_mem[i] = (a.stop_mem[i][1], 2.0*f[i])
        @test energy.convection!(a) && (a.flux_cdry[i] == 2.0*f[i]) && (a.flux_cdry[1:i-1] == f[1:i-1])

        changes = [a -> a.tmp[i] += 1e-5, a -> a.tmp[i-1] -= 1e-5, a -> a.p[i] *= 1 + 1e-7, a -> a.p[i-1] *= 1 - 1e-7,
                    a -> a.layer_cp[i] *= 1 + 1e-7, a -> a.layer_ρ[i] *= 1 + 1e-7, a -> a.gl[i] *= 1 + 1e-7,
                    a -> a.mlt_kstop *= 1 + 1e-7, a -> a.gas_cvmr["H2O"][i:end] .*= 1 - 1e-4,
                    a -> a.gas_cvmr["NH3"][i] -= 1e-4,
                    a -> (a.gas_cvmr["H2"][i] += 1e-4; a.gas_cvmr["He"][i] -= 1e-4)]
        for change! in changes
            energy.convection!(a); old = a.flux_cdry[i]
            change!(a)
            energy.convection!(a); f .= a.flux_cdry
            a.stop_mem .= Ref((Float64[], 0.0))
            energy.convection!(a)
            @test (a.flux_cdry == f) && (f[i] != old)
        end
    end

    # The option changes nothing, to the last bit, where the vapour is light, in dry gas, and
    #    in pure steam
    @testset "light_vapour_never_stops_convection" begin
        for (mix, t_surf, p_surf, ∇) in ((Dict("H2O"=>0.3, "N2"=>0.7), 480.0, 50.0, 0.27),
                                            (Dict("H2O"=>0.3, "CO2"=>0.7), 480.0, 50.0, 0.27),
                                            (Dict("H2O"=>0.3, "H2"=>0.7), 2000.0, 50.0, 0.31),
                                            (Dict("H2O"=>1.0), 480.0, 17.0, 0.09))
            a, b, c = [_heavy_column(mix, t_surf, p_surf, ∇; nlev=30, p_top=0.5, Kzz_type=3, mlt_kstop=K)
                        for K in (Inf, 0.03, 0.0)]
            @test maximum(a.flux_cdry) > 0.0
            for x in (b, c)
                @test (x.flux_cdry == a.flux_cdry) && (x.w_conv == a.w_conv) && (x.Kzz == a.Kzz)
            end
        end
    end

    # Convection fades out towards the critical amount of vapour, and the flux does not jump
    #    where the first layer without convection appears
    @testset "stop_of_convection_is_continuous" begin
        a = _heavy_column(Dict("H2O"=>0.1, "H2"=>0.9), 400.0, 217.0, 0.27; nlev=16, p_top=50.0)
        shape = copy(a.tmp) ./ a.tmp[end]
        function edge(t, K)
            a.mlt_kstop = K
            a.tmp .= t .* shape
            energy.convection!(a)
            return a.flux_cdry[end-1], a.w_conv[end-1]
        end
        for K in (0.0, 0.03, 10.0)
            lo, hi = 385.0, 420.0       # lowest cell with little vapour, and with much
            @test (edge(lo, K)[2] > 0.0) && (edge(hi, K)[2] == 0.0)
            for _ in 1:40
                mid = (lo + hi)/2
                edge(mid, K)[2] > 0.0 ? (lo = mid) : (hi = mid)
            end
            f_lo, f_hi = edge(lo, K)[1], edge(hi, K)[1]
            @test K > 0.0 ? isapprox(f_lo, f_hi; rtol=1e-3) : (f_hi == 0.0 && f_lo < 0.02*edge(385.0, K)[1])
        end
    end

    # Any mixture: the thermal expansion is finite, no convection where it is negative, mixing
    #    never carries heat into warmer gas, and the flux rises with the mixing
    @testset "random_columns_with_heavy_vapour" begin
        rng = MersenneTwister(7); n_stop = 0; n_stable = 0
        for k in 1:30
            x = Dict(g => 10.0^(-3 + 2.8*rand(rng)) for g in ("H2O", "NH3", "CO2", "S2") if rand(rng) > 0.4)
            mix = merge(x, Dict("H2"=>0.5, "N2"=>rand(rng, (0.0, 0.1))))
            mix = Dict(g => v/sum(values(mix)) for (g, v) in mix)
            t = 250.0 + 500*rand(rng); p = 10.0^(3*rand(rng)); ∇ = 0.05 + 0.35*rand(rng)
            a = _heavy_column(mix, t, p, ∇; nlev=20, p_top=p/50, condensates=collect(keys(x)))
            flux, w = [zeros(4, 21) for _ in 1:2]
            for (j, K) in enumerate((0.0, 0.01, 1.0, Inf))
                a.mlt_kstop = K
                @test energy.convection!(a)
                @test (a.w_conv .> 0.0) == a.mask_c
                flux[j,:] .= a.flux_cdry; w[j,:] .= a.w_conv
            end
            stopped = (flux[4,:] .> 0.0) .& (w[1,:] .== 0.0)
            @test all(isfinite, flux) && all(issorted, eachcol(flux)) && all(flux .>= 0.0)
            @test (flux[2,:] .> 0.0) == (flux[4,:] .> 0.0)
            @test (w[2,:] .== 0.0) == (stopped .| (flux[4,:] .== 0.0))
            n_stop += sum(stopped); n_stable += sum(flux[4,:] .== 0.0)
        end
        @test (n_stop > 30) && (n_stable > 30)
    end

    # Saturated gas with heavy vapour that is less steep than a parcel does not convect. The
    #    criterion of Leconte et al. (2017) has the opposite sign there, so AGNI counts it.
    @testset "heavy_vapour_below_the_moist_gradient" begin
        column(∇; kwargs...) = _heavy_column(Dict("H2O"=>0.3, "H2"=>0.7), 480.0, 60.0, ∇;
                                                nlev=20, p_top=30.0, kwargs...)
        for (∇, num) in ((0.0, 0), (0.09, 0), (0.108, 19), (0.13, 0))
            a = column(∇; mlt_kstop=0.03)
            @test a.num_heavy == num
            @test (maximum(a.flux_cdry) > 0.0) == (∇ > 0.12)
        end
        @test column(0.108).num_heavy == 0
        #    (sulfur that condenses in the same gas is too little to count)
        a = _heavy_column(Dict("H2O"=>0.3, "H2"=>0.699, "S2"=>0.001), 400.0, 60.0, 0.04; nlev=20, p_top=30.0,
                            mlt_kstop=0.03, condensates=["H2O", "S2"])
        @test a.num_heavy == 0
        # gas after rain is exactly at saturation, and vapours alone have no lighter gas to mix with
        a = column(0.108; mlt_kstop=0.03)
        @test (chemistry.calc_composition!(a, false, false, true) == 0) && energy.convection!(a) && (a.num_heavy == 19)
        for i in 1:a.nlev_c
            a.gas_cvmr["H2O"][i] = species.get_Psat(a.gas_dat["H2O"], a.tmp[i])/a.p[i]
            a.gas_cvmr["H2"][i] = 1.0 - a.gas_cvmr["H2O"][i]
        end
        @test energy.convection!(a) && (a.num_heavy == 19)
        a = _heavy_column(Dict("NH3"=>0.5, "SO2"=>0.5), 270.0, 6.0, 0.03; nlev=20, p_top=3.0, mlt_kstop=0.03,
                            condensates=["NH3", "SO2"])
        @test (a.num_heavy == 0)
    end

    # In a prescribed profile, the heat of condensation is part of the convective flux only
    @testset "prescribed_profile_counts_latent_heat_once" begin
        for moist in (true, false)
            atmos = _moist_column(MIXTURES["steam in N2"][1], 315.0, 1.0; nlev=16, mlt_moist=moist)
            atmos.cond_yield["H2O"] .= 1e-3
            @test solver.solve_prescribed!(atmos; sol_type=1, atm_type=1)
            @test (maximum(abs, atmos.flux_l) > 0.0) == !moist
        end
    end

    # Gas above saturation condenses at the start of its path. A parcel with a trace of dry gas, below the
    #    round-off of the sum of the mole fractions, is that of the pure vapours.
    @testset "parcel_starts_at_saturation" begin
        gases = _moist_column(Dict("H2O"=>0.5, "NH3"=>0.3, "H2"=>0.2), 300.0, 1.0; nlev=16, condensates=["H2O", "NH3"]).gas_dat
        v = [gases["H2O"], gases["NH3"]]; t0 = 320.0; p0 = 1e6; x_w = species.get_Psat(v[1], t0)/p0
        x_a = 0.3*(1 - x_w)/0.5     # NH3 after the rain of H2O
        for rho in (nothing, _rho_ideal(v, gases["H2"].mmw)), load in (0.0, 100.0)
            a, b = [lift_parcel(v, false, x, 0.28, t0, p0, 0.5*p0; rho=rho, load=load) for x in ([0.5, 0.3], [x_w, x_a])]
            @test all(isapprox.(a, b; rtol=1e-6))
        end
        flux = [_heavy_column(Dict("H2O"=>1.0 - 2x, "NH3"=>x, "H2"=>x), 450.0, 60.0, 0.2; nlev=16, p_top=6.0,
                                condensates=["H2O", "NH3"], mlt_kstop=0.03).flux_cdry for x in (1e-17, 1e-14, 1e-9)]
        @test (maximum(flux[1]) > 0.0) && all(isapprox.(flux[2], flux[1]; rtol=1e-3)) && all(isapprox.(flux[3], flux[1]; rtol=1e-3))
    end

    # Settings which cannot be combined are rejected
    @testset "rejects_incompatible_settings" begin
        mix = MIXTURES["steam in N2"][1]
        @test_throws ErrorException _moist_column(mix, 315.0, 1.0; nlev=16, mlt_criterion='l')
        @test_throws ErrorException _moist_column(mix, 315.0, 1.0; nlev=16, demixing=true)
        for cond in (["H2O", "H2O"], ["H2O", "CO"], ["water"])      # twice, or not in the mixture
            @test_throws ErrorException _moist_column(mix, 315.0, 1.0; nlev=16, condensates=cond)
        end
        for (K, moist) in ((-1.0, true), (NaN, true), (-Inf, true), (true, true), (1e-9, true), (1e9, true),
                            (0.03, false), (0.0, false))
            @test_throws ErrorException _moist_column(mix, 315.0, 1.0; nlev=16, mlt_kstop=K, mlt_moist=moist)
        end
        @test !atmosphere.CFG_mlt_moist && atmosphere.CFG_mlt_kstop == Inf  # both are off by default
        @test_logs (:warn, r"no effect") match_mode=:any _moist_column(mix, 315.0, 1.0;
                            nlev=16, condensates=String[])
        atmos = _moist_column(mix, 315.0, 1.0; nlev=16)
        opts = (sol_type=1, conduct=false, modplot=0, save_frames=false, max_steps=1)
        @test !solver.solve_energy!(atmos; latent=true, rainout=true, opts...)
        @test !solver.solve_energy!(atmos; latent=false, rainout=false, opts...)
        @test !atmos.is_solved

        # from a configuration file: the first two cases are rejected there, the third by
        #    `setup!`, and the last one is accepted
        cfg = AGNI.open_config(joinpath(ROOT_DIR, "res/config/physics/greygas.toml"))
        cfg["physics"]["convection_moist"] = true
        cfg["execution"]["solver"] = "none"     # only calculates the fluxes
        cfg["composition"]["vmr_dict"] = Dict("H2O"=>0.1, "H2"=>0.9)
        cfg["composition"]["condensates"] = ["H2O"]
        cfg["planet"]["surface_material"] = "greybody"
        for (rainout, latent, crit, msg) in ((true, true, "s", "`convection_moist` requires"),
                                             (false, false, "s", "`convection_moist` requires"),
                                             (true, false, "l", "Moist convection requires"),
                                             (true, false, "s", ""))
            cfg["physics"]["rainout"] = rainout
            cfg["physics"]["latent_heat"] = latent
            cfg["physics"]["convection_crit"] = crit
            logs, solved = Test.collect_test_logs() do
                AGNI.run_from_config(cfg)
            end
            found = filter(l -> occursin(r"convection_moist|Moist convection", string(l.message)), logs)
            @test isempty(msg) ? isempty(found) : occursin(msg, string(only(found).message))
            @test solved == isempty(msg)
        end

        # mixing in m2/s where heavy vapour stops convection: numbers from zero on
        for (K, ok) in ((0, true), (0.03, true), (1e8, true), (1e-8, true), (Inf, true), (-0.03, false), (NaN, false),
                        (1e300, false), (5e-324, false), (-Inf, false), (true, false), ("0.03", false), ([0.03], false))
            cfg["physics"]["convection_kstop"] = K
            logs, solved = Test.collect_test_logs() do
                AGNI.run_from_config(cfg)
            end
            @test solved == ok
            @test any(l -> occursin(r"kstop", string(l.message)), logs) == !ok
        end
    end

    # The start profile "moist" is the path of a parcel that rises from the lowest cell. It
    #    is the dry adiabat when nothing condenses.
    @testset "moist_start_follows_the_moist_budget" begin
        for (mix, t_surf, p_surf) in values(MIXTURES)
            atmos = _moist_column(mix, t_surf, p_surf)
            @test setpt.request!(atmos, ["moist"])
            path = reverse(_budget_path(atmos.gas_dat, mix, atmos.tmp[end], atmos.p[end],
                                        reverse(atmos.p)))
            @test maximum(abs, atmos.tmp .- path) < 1.0
            @test isapprox(atmos.tmpl[end], t_surf)
            @test all(atmos.tmp[1:end-1] .< atmos.tmpl[2:end-1] .< atmos.tmp[2:end])
        end
        # the path does not depend on the rain that fell before in the same column
        for (mix, t_surf, p_surf) in ((Dict("H2O"=>1.0), 500.0, 20.0),
                                      (Dict("H2O"=>0.8, "He"=>0.2), 600.0, 50.0))
            new, used = [_moist_column(mix, t_surf, p_surf) for _ in 1:2]
            for t_cold in (t_surf, 380.0)   # rain evaporates in the lowest cell, or falls from it
                used.tmp .= t_cold .* (used.p ./ used.p[end]) .^ 0.35
                @test chemistry.calc_composition!(used, false, false, true) == 0
                @test setpt.request!(new, ["moist"]) && setpt.request!(used, ["moist"])
                @test maximum(abs, used.tmp .- new.tmp) < 0.01
            end
        end
        # a trace of dry gas gives the path of the pure vapour
        a, b = [_moist_column(Dict("H2O"=>1.0 - x, "He"=>x), 500.0, 20.0; nlev=16) for x in (1e-10, 2e-9)]
        @test setpt.request!(a, ["moist"]) && setpt.request!(b, ["moist"]) && (maximum(abs, a.tmp .- b.tmp) < 0.01)
        a, b = [_moist_column(Dict("H2O"=>0.5, "NH3"=>0.5, "He"=>x), 440.0, 100.0; nlev=16, condensates=["H2O", "NH3"])
                for x in (0.0, 1e-10)]
        @test setpt.request!(a, ["moist"]) && setpt.request!(b, ["moist"]) && (maximum(abs, a.tmp .- b.tmp) < 0.01)
        # mole fractions count relative to their sum
        a, b = [_moist_column(Dict("H2O"=>x, "N2"=>x), 400.0, 5.0; nlev=16) for x in (0.4, 0.5)]
        @test (a.gas_cvmr["H2O"] ≈ b.gas_cvmr["H2O"]) && (a.gas_ovmr["H2O"] ≈ b.gas_ovmr["H2O"])
        @test setpt.request!(a, ["moist"]) && setpt.request!(b, ["moist"]) && (a.tmp ≈ b.tmp)
        # one cell without any dry gas does not spoil the path above it
        a, b = [_moist_column(Dict("H2O"=>0.5, "He"=>0.5), 500.0, 30.0; nlev=16) for _ in 1:2]
        for x in (b.gas_vmr, b.gas_cvmr)
            x["H2O"][10] = 1.0; x["He"][10] = 0.0
        end
        @test setpt.request!(a, ["moist"]) && setpt.request!(b, ["moist"])
        @test all(isfinite, b.tmp) && (maximum(abs, a.tmp .- b.tmp) < 5.0)
        # the path stays finite in thick cells at very low pressure, where it gets very cold
        mix = Dict("H2O"=>0.11, "H2"=>0.06, "CO2"=>0.11, "N2"=>0.15, "He"=>0.35, "CO"=>0.22)
        for nlev in (30, 50)
            atmos = _moist_column(mix, 1729.0, 331.0; nlev=nlev, p_top=1e-10)
            @test setpt.request!(atmos, ["moist"])
            @test all(isfinite, atmos.tmp) && all(isfinite, atmos.tmpl)
            @test issorted(atmos.tmp) && atmos.tmp[1] >= atmos.tmp_floor
        end
        for (mix, cond) in ((Dict("H2O"=>1e-9, "N2"=>1.0), ["H2O"]), (Dict("N2"=>1.0), String[]),
                            (Dict("H2O"=>0.5, "N2"=>0.5), String[]))
            a, b = [_moist_column(mix, 400.0, 1.0; p_top=0.1, condensates=cond) for _ in 1:2]
            @test setpt.request!(a, ["moist"]) && setpt.request!(b, ["dry"])
            @test isapprox(a.tmp, b.tmp; rtol=2e-3)
        end
        cold = _moist_column(Dict("H2O"=>0.01, "N2"=>0.99), 300.0, 1.0; p_top=1e-9)
        @test setpt.moist_adiabat!(cold)
        @test isapprox(cold.tmp[1], cold.tmp_floor)
        atmos = atmosphere.Atmos_t()
        atmos.is_param = atmos.is_alloc = false
        @test !setpt.moist_adiabat!(atmos)
    end

    # The Jacobian resolves the flux of moist convection, which grows from zero to its full size
    #    over 1e-4 of the temperature. All other fluxes keep the requested width.
    @testset "jacobian_differentiates_moist_convection_with_narrow_differences" begin
        atmos = _moist_column(MIXTURES["steam in H2 and CO2"]...; nlev=16, p_top=1e-2, s0=100.0)
        @test setpt.request!(atmos, ["moist"])
        se = solver.solve_energy; n = atmos.nlev_c
        x0 = [atmos.tmp .* (atmos.p ./ atmos.p[end]) .^ 1e-5; atmos.tmp_surf]   # slightly steeper than neutral
        function jac(type, central, order, convect; scale=1.0)
            m = type > 1 ? n+1 : n; x = x0[1:m]; b = zeros(m, m)
            @test se._calc_jac_res!(atmos, x, b, zeros(m), central, order, fill(true, m), type,
                                    false, false, true, false, convect, true, true, false, scale, 5.0,
                                    Ref(true), Ref(se.CODE_99), 1e-4, 1e-5, false)
            return b
        end
        function flux(i, dt)            # convective flux with cell i warmer by dt
            atmos.tmp .= x0[1:n]; atmos.tmp[i] += dt
            atmosphere.set_tmpl_from_tmp!(atmos); atmosphere.calc_layer_props!(atmos)
            @test energy.convection!(atmos)
            return copy(atmos.flux_cdry)
        end
        slope(dt) = reduce(hcat, [diff(flux(i, dt) .- flux(i, -dt)) ./ (2*dt) for i in 1:n])
        ref = slope(1e-5)
        @test maximum(abs, ref) > 10.0                                  # W m-2 K-1
        @test !isapprox(slope(1e-4 * atmos.tmp_surf), ref; rtol=0.1)    # too wide
        for type in 1:4, (central, order) in ((true, 2), (true, 4), (false, 2), (false, 4))
            conv = jac(type, central, order, true) .- jac(type, central, order, false)
            @test isapprox(conv[1:n,1:n], ref; rtol=1e-3)
            # the other fluxes keep their derivative to the last bit where convection has none
            central && @test any(iszero, ref) && all(iszero, conv[1:n,1:n][iszero.(ref)])
            @test maximum(abs, [conv[n+1:end,:]; conv[:,n+1:end]']; init=0.0) < 1e-6   # ground
        end
        conv = jac(3, true, 2, true; scale=0.1) .- jac(3, true, 2, false; scale=0.1)
        @test isapprox(conv[1:n,1:n], 0.1 .* ref; rtol=1e-3)

        atmos.Kzz_type = 9      # not a type: the calculation of convection fails
        done = Ref(true)
        se._convective_dif!(atmos, x0[1:n], 1, 1.0, done)
        @test !done[]
    end

    # A solved column: the flux is constant with height, and the convecting layers follow the
    #    budget of a rising parcel. The start is a dry adiabat, which is 100 K colder.
    @testset "solved_column_follows_the_moist_budget" begin
        mix, t_surf, p_surf = MIXTURES["steam in H2 and CO2"]
        atmos = _moist_column(mix, t_surf, p_surf; nlev=30, s0=0.0, p_top=1e-4,
                                κ_grey_lw=1e-2, κ_grey_sw=1e-7)
        setpt.dry_adiabat!(atmos)
        setpt.stratosphere!(atmos, 200.0)
        atmosphere.set_tmpl_from_tmp!(atmos)
        @test solver.solve_energy!(atmos; sol_type=1, latent=false, rainout=true, conduct=false,
                                    deep=false, oceans=false, modplot=0, save_frames=false,
                                    dx_max=30.0, max_steps=60,
                                    conv_atol=1e-2, conv_rtol=1e-4)
        @test maximum(atmos.flux_tot) - minimum(atmos.flux_tot) < 1.0
        top = findfirst(atmos.p .> 1e3)     # cells top to bot convect
        bot = top + findfirst(.!atmos.mask_c[top:end]) - 2
        @test atmos.p[bot] > 100 * atmos.p[top]
        path = reverse(_budget_path(atmos.gas_dat, mix, atmos.tmp[bot], atmos.p[bot],
                                    reverse(atmos.p[top:bot])))
        @test maximum(abs, atmos.tmp[top:bot] .- path) < 1.0
        @test maximum(atmos.flux_cdry) > 0.3 * atmos.flux_tot[1]
    end

end
