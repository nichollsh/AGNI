# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0

"""
**Module containing the temperature gradient of a parcel of gas that rises and condenses.**

Any number of gases can condense (`vaps`), and all gases are ideal. The condensate leaves the
parcel as soon as it forms, so the ascent is pseudoadiabatic.
"""
module moist

    import ..consts: R_gas
    import ..species: Gas_t, get_Psat, get_Lv, TMP_FADE_S2

    # Constants
    const SLOPE_DT::Float64    = 1.0     # half-width for the slope of the saturation curve [K]
    const FLUX_FAC_MAX::Float64 = 1.0e3  # largest flux factor; it diverges in a pure vapour
    const LIFT_STEPS::Int64    = 8       # RK4 steps along the saturated part of a path
    const LCL_ITERS::Int64     = 60      # bisections to find the first condensation level
    const ROOT_ITERS::Int64    = 100     # largest number of iterations to find a root
    const LOWEST_ITERS::Int64  = 24      # iterations to find the lowest value of a function
    const LAYER_DLNT::Float64  = 0.02    # step in ln(T) through a layer without convection
    const LAYER_δ_MIN::Float64 = 1.0e-7  # thermal expansion that counts as zero
    const LAYER_δ_OUT::Float64 = 1.0e-5  # thermal expansion at the top of a layer without convection
    const LAYER_δ_LOOK::Float64 = 0.3    # thermal expansion below which thin layers are searched
    const NEUTRAL_DT::Float64  = 0.25    # longest step along the top of a layer without convection [K]
    const NEUTRAL_DT_MIN::Float64 = NEUTRAL_DT / 2^26    # shortest such step [K]
    const NEUTRAL_LOOK::Float64 = NEUTRAL_DT / 2^17      # distance to find out if the gas stays there [K]
    const NEUTRAL_SLOPE::Float64 = 1e-6     # smallest change of the thermal expansion that keeps it there [K-1]
    const FADE_DT_S2::Float64  = 10.0    # range in which S2 loses its effect on δ [K]

    """
    **Phase change of one gas: saturation pressure, latent heat, and slope of the curve.**

    The table of the saturation curve is linear between its points (0.1 K apart), so the slope
    over one interval is a staircase. It is taken over `2*SLOPE_DT` instead, because the solver
    needs a continuous gradient. This also smooths the kink of the curve at the melting point.

    A gas without data for its latent heat (e.g. S2, H2S) takes it from the Clausius-Clapeyron
    relation of an ideal vapour, `β = γ`. It is constant where the curve of S2 is numerical.

    Arguments:
    - `vap::Gas_t`          gas that condenses
    - `t::Float64`          temperature [K]

    Returns:
    - `p_sat::Float64`      saturation pressure [Pa]
    - `β::Float64`          latent heat divided by `R*T`
    - `γ::Float64`          slope of the saturation curve, dln(p_sat)/dln(T)
    """
    function phase_change(vap::Gas_t, t::Float64)::Tuple{Float64,Float64,Float64}

        # Stay just below the critical point, where the saturation curve ends and L=0
        t = min(t, vap.T_crit - 1e-3)

        γ::Float64 = _slope(vap, t)
        β::Float64 = get_Lv(vap, t) * vap.mmw / (R_gas * t)
        if β <= 0.0
            t_lat = vap.formula == "S2" ? min(t, TMP_FADE_S2 - SLOPE_DT) : t
            β = _slope(vap, t_lat) * t_lat / t
        end
        return get_Psat(vap, t), β, γ
    end

    # Slope dln(p_sat)/dln(T). The table covers the whole width of the slope.
    function _slope(vap::Gas_t, t::Float64)::Float64
        t_mid::Float64 = min(t, vap.T_crit - SLOPE_DT)
        return t_mid * log(10.0) *
                    (vap.sat_I(t_mid + SLOPE_DT) - vap.sat_I(t_mid - SLOPE_DT)) / (2*SLOPE_DT)
    end

    """
    **Temperature gradient of a rising parcel that is saturated with vapours.**

    Equation 1 of Graham et al. (2021) without retained condensate, for the gases `vaps`:
        `∇ = (d + Σ x β) / (d/∇_dry + Q)`
        `Q = Σ_i x_i β_i γ_i + Σ_ij x_i x_j β_i (γ_j - γ_i)`
    https://doi.org/10.3847/PSJ/ac214c

    Where `x = p_sat/p` is the mole fraction of a vapour, `d = 1 - Σ x` is that of the other
    gases, `β = L/(R T)`, and `1/∇_dry = C/R` is the molar heat capacity of the mixture. The
    paper has `β` in place of `γ`. The two are equal only for an ideal vapour. Here
    `γ = dln(p_sat)/dln(T)` is the slope of the tabulated saturation curve, so that the energy
    budget closes.

    A saturated parcel that is warmer than its surroundings also contains more vapour. At
    constant pressure this multiplies the heat which it carries by:
        `f = 1 + Q ∇_dry / d`

    A gas does not count as condensing where it would have to evaporate on the way up, because
    its rain has left the parcel. This is where the energy and the moles of the parcel give
        `(d + Σ x β) γ_i + Σ x γ - Σ x β γ < 1/∇_dry`
    The gradient is continuous there.

    If the gas does not rise, but mixing carries heat through it, its gradient is steeper. The heat
    flux relative to `K g ρ` then adds the term `mix ∇_dry / f` to `∇`, and the term
    `(d γ_i + Σ x γ) mix` to the left side of the condition.

    Arguments:
    - `vaps::Vector{Gas_t}` gases that condense
    - `pure::Bool`          the parcel contains no other gas, so that `Σ x = 1`
    - `∇_dry::Float64`      gradient dln(T)/dln(p) of the mixture without condensation
    - `t::Float64`          temperature [K]
    - `p::Float64`          total pressure [Pa]
    - `mix::Float64`        heat flux of mixing, divided by `K g ρ`

    Returns:
    - `∇::Float64`          gradient dln(T)/dln(p) of the parcel
    - `f::Float64`          factor applied to the convective heat flux
    - `wet::Vector{Bool}`   which of `vaps` condense
    """
    function saturated_gradient(vaps::Vector{Gas_t}, pure::Bool, ∇_dry::Float64,
                                    t::Float64, p::Float64; mix::Float64=0.0
                                    )::Tuple{Float64,Float64,Vector{Bool}}

        # Mole fraction, latent heat, and slope of the saturation curve
        n::Int64 = length(vaps)
        x = zeros(Float64, n); β = zeros(Float64, n); γ = zeros(Float64, n)
        for i in 1:n
            p_sat, β[i], γ[i] = phase_change(vaps[i], t)
            x[i] = p_sat / p
        end
        if pure || (sum(x) > 1.0)
            x ./= max(sum(x), 1e-99)
        end

        wet::Vector{Bool} = β .> 0.0

        while any(wet)
            X = 0.0; B = 0.0; G = 0.0; S = 0.0; Q = 0.0
            for i in 1:n
                wet[i] || continue
                X += x[i]
                B += x[i]*β[i]
                G += x[i]*γ[i]
                S += x[i]*β[i]*γ[i]
                for j in 1:n
                    (wet[j] && (i != j)) && (Q += x[i]*x[j]*β[i]*(γ[j] - γ[i]))
                end
            end
            d::Float64 = max(1.0 - X, 0.0)
            Q += S

            # Would a gas evaporate? That with the flattest curve does so first.
            i_dry = argmin(@. ifelse(wet, γ, Inf))
            if (d + B)*γ[i_dry] + G - S + (d*γ[i_dry] + G)*mix > 1.0/∇_dry
                f::Float64 = min(1.0 + Q*∇_dry/d, FLUX_FAC_MAX)
                return (d + B)/(d/∇_dry + Q) + mix*∇_dry/f, f, wet
            end
            wet[i_dry] = false
        end

        return ∇_dry * (1.0 + mix), 1.0, wet
    end

    """
    **Thermal expansion of a saturated gas at constant pressure.**

    This is `δ = -dln(ρ)/dln(T)`, which is 1 for an ideal gas of constant composition. Saturated
    gas takes up vapour when it warms. If the vapour is heavy, warm gas can be denser (`δ < 0`),
    and then it does not rise. For ideal gases `δ = 1 - Σ x γ (M_vap - M_dry)/M`, so this is
    Equation 16 of Leconte et al. (2017) for any number of vapours.
    https://doi.org/10.1051/0004-6361/201629140

    Arguments:
    - `vaps::Vector{Gas_t}`     gases that can condense
    - `wet::Vector{Bool}`       which of them are saturated
    - `x_vap::Vector{Float64}`  mole fractions of `vaps` where none of `wet` has condensed yet
    - `rho::Function`           density `rho(x, t, p)` for the mole fractions `x` of `vaps`
    - `t::Float64`              temperature [K]
    - `p::Float64`              total pressure [Pa]

    Returns:
    - `δ::Float64`              thermal expansion
    """
    function expansion(vaps::Vector{Gas_t}, wet::Vector{Bool}, x_vap::Vector{Float64},
                        rho::Function, t::Float64, p::Float64)::Float64
        x_wet(dt) = sum(_saturated(vaps, wet, t, p; dt=dt))
        ln_rho(dt) = log(rho(_mole_fractions(vaps, wet, x_vap, t, p; dt=dt), t + dt, p))

        # Warmer gas than that in which the vapours reach the total pressure would boil
        x_0::Float64 = min(x_wet(0.0), 1.0); x_up::Float64 = x_wet(SLOPE_DT)
        dt_up::Float64 = x_up > 1.0 ? SLOPE_DT * log(1.0/x_0) / log(x_up/x_0) : SLOPE_DT
        dt_dn::Float64 = min(SLOPE_DT, t/2)     # stay above 0 K
        δ::Float64 = (ln_rho(-dt_dn) - ln_rho(dt_up)) / log((t + dt_up)/(t - dt_dn))
        isfinite(δ) || error("Thermal expansion is not finite at $t K and $p Pa")
        return δ
    end

    # Ratio of saturation pressure to pressure at the temperature t+dt, for the gases in `wet`. The
    #    saturation curve of S2 is numerical from TMP_FADE_S2 on, so its response to dt fades out
    #    below this temperature.
    function _saturated(vaps::Vector{Gas_t}, wet::Vector{Bool}, t::Float64, p::Float64;
                            dt::Float64=0.0)::Vector{Float64}
        x = zeros(Float64, length(vaps))
        for (i, vap) in enumerate(vaps)
            wet[i] || continue
            t_mid = min(t, vap.T_crit - SLOPE_DT)
            fade = vap.formula == "S2" ?
                        clamp((TMP_FADE_S2 - SLOPE_DT - t)/FADE_DT_S2, 0.0, 1.0) : 1.0
            x[i] = get_Psat(vap, min(t, vap.T_crit - 1e-3)) / p *
                        (get_Psat(vap, t_mid + dt) / get_Psat(vap, t_mid))^fade
        end
        return x
    end

    # Mole fractions of `vaps` at the temperature t+dt, where those in `wet` are saturated. The
    #    other gases share the rest as they did before.
    function _mole_fractions(vaps::Vector{Gas_t}, wet::Vector{Bool}, x_vap::Vector{Float64},
                                t::Float64, p::Float64; dt::Float64=0.0)::Vector{Float64}
        x = _saturated(vaps, wet, t, p; dt=dt)
        x ./= max(sum(x), 1.0)
        any(!, wet) && (x[.!wet] .= x_vap[.!wet] .*
                    ((1.0 - sum(x)) / max(1.0 - sum(x_vap[wet]), sum(x_vap[.!wet]), 1e-99)))
        return x
    end

    """
    **Mole fractions of vapours after rain.**

    The gases that do not rain share the rest as they did before.

    Arguments:
    - `x::Vector{Float64}`      mole fractions of the vapours before the rain
    - `x_max::Vector{Float64}`  largest mole fractions, e.g. at saturation
    - `x_dry::Float64`          mole fraction of all other gases before the rain

    Returns:
    - `x_vap::Vector{Float64}`  mole fractions of the vapours after the rain
    """
    function rain_out(x::Vector{Float64}, x_max::Vector{Float64}, x_dry::Float64)::Vector{Float64}
        x_vap = min.(x, x_max)
        rain = x_vap .< x
        if any(rain) && !all(rain)
            x_vap[.!rain] .*= (1.0 - sum(x_vap[rain])) / max(x_dry + sum(x[.!rain]), 1e-99)
        end
        return x_vap
    end

    """
    **Lift a parcel of gas from one pressure to another, with condensation.**

    The parcel follows the dry gradient `∇_dry` up to its first condensation level, and then the
    gradient from `saturated_gradient`. The rain of one gas enriches the others, and each of them
    joins where it reaches saturation. A gas that would evaporate leaves, and keeps its amount.

    With the density `rho`, this also returns the thermal expansion `δ` along the path. Where
    `δ < 0`, convection stops. Such a layer carries the flux `F` by mixing with a coefficient
    `K`, for `load = F/(K g)`. Its gradient is then steeper than `∇`, by `load / (ρ f / ∇_dry)`,
    where both `∇` and `f` count the gases that rain out at this gradient. The path continues
    above it on the gradient `∇`. Where the gas gets heavy again on `∇`, and light again on the
    gradient of the layer, the path follows the top of the layer (`δ = LAYER_δ_OUT`) between both.

    Arguments:
    - `vaps::Vector{Gas_t}`     gases that can condense
    - `pure::Bool`              the parcel contains no other gas
    - `x_vap::Vector{Float64}`  mole fractions of `vaps` in the parcel at the start
    - `∇_dry::Float64`          gradient dln(T)/dln(p) without condensation
    - `t0::Float64`             temperature at the start [K]
    - `p0::Float64`             pressure at the start [Pa]
    - `p1::Float64`             pressure at the end [Pa], less than `p0`
    - `rho`                     density `rho(x, t, p)` for the mole fractions `x` of `vaps`
    - `load::Float64`           flux through layers without convection, over `K g` [kg m-3]

    Returns:
    - `t1::Float64`             temperature at the end [K]
    - `f::Float64`              factor applied to the convective heat flux (1 where the gas is
                                dry or does not convect)
    - `δ::Float64`              mean thermal expansion where the gas convects (1 if dry)
    - `δ_min::Float64`          smallest thermal expansion up to the first layer without convection
                                and between such layers (1 if dry)
    - `stop::Float64`           part of the path in ln(p) without convection
    """
    function lift_parcel(vaps::Vector{Gas_t}, pure::Bool, x_vap::Vector{Float64},
                            ∇_dry::Float64, t0::Float64, p0::Float64, p1::Float64;
                            rho::Union{Function,Nothing}=nothing, load::Float64=0.0
                            )::NTuple{5,Float64}

        # Path coordinate s = ln(p0/p), from 0 to s1
        s1::Float64 = log(p0 / p1)
        t_dry(s) = t0 * exp(-∇_dry * s)

        # Is a gas saturated on the dry path?
        is_wet(i, s) = (x_vap[i] > 0.0) && (x_vap[i] * p0 * exp(-s) >= get_Psat(vaps[i], t_dry(s)))
        any_wet(s) = any(i -> is_wet(i, s), eachindex(vaps))
        (any_wet(0.0) || any_wet(s1)) || return t_dry(s1), 1.0, 1.0, 1.0, 0.0

        # First condensation level
        s::Float64 = _first(any_wet, 0.0, s1)
        wet::Vector{Bool} = [is_wet(i, s) for i in eachindex(vaps)]
        path = Path_t(vaps, wet, pure, copy(x_vap), ∇_dry, p0, s1, rho, load)
        y::Float64 = log(t_dry(s))
        f::Float64 = 1.0    # mean over the path, of which only the saturated part condenses
        δ_sum::Float64 = 0.0; δ_min::Float64 = 1.0; stop::Float64 = 0.0

        # From one condensation level, or edge of a layer without convection, to the next
        while s1 - s > 1e-10
            _regroup!(path, s, y)
            δ::Float64 = _expansion(path, s, y)
            δ_min = min(δ, δ_min)
            if (δ_min < 0.0) && (abs(δ - LAYER_δ_OUT) < LAYER_δ_MIN)     # at the top of a layer
                s_new, y, f, δ_sum, stop = _follow_top(path, s, y, f, δ_sum, stop)
                (s_new > s) && (s = s_new; continue)
            end
            if δ < -LAYER_δ_MIN
                s_new, y_new = _cross_layer(path, s, y)
                stop += (s_new - s) / s1
            else
                s_new, y_new, f, δ_sum, δ_min = _rise(path, s, y, _next_level(path, s, y), f, δ_sum, δ_min)
            end
            # a layer can be thinner than the round-off of s
            (s_new > s) || (y_new < y) || error("The path of the parcel ends at $(exp(y)) K")
            s, y = s_new, y_new
        end

        return exp(y), f, (stop < 1.0 - 1e-9 ? 1.0 + δ_sum/(s1*(1.0 - stop)) : 1.0), δ_min, stop
    end

    # Path of a parcel, see `lift_parcel`
    struct Path_t{R}
        vaps::Vector{Gas_t}
        wet::Vector{Bool}           # which gases condense, updated on the way up
        pure::Bool
        x_vap::Vector{Float64}      # mole fractions before any of the gases `wet` condensed
        ∇_dry::Float64
        p0::Float64
        s1::Float64
        rho::R
        load::Float64
    end

    # Do all gases in the parcel condense, if those in `wet` do?
    _all_wet(path::Path_t, wet::Vector{Bool}) = path.pure && all(@. wet || (path.x_vap <= 0.0))

    # Follow the top of a layer without convection, where δ = `LAYER_δ_OUT`, as far as the gas stays
    #    there. Returns the new s and y, and `f`, `δ_sum` and `stop` with this part of the path added.
    function _follow_top(path::Path_t, s::Float64, y::Float64, f::Float64, δ_sum::Float64,
                            stop::Float64)::NTuple{5,Float64}
        # A gas at saturation that evaporates in the parcel could rain out with mixing: not covered
        (any(_dryness(path, s, y) .< 1e-9) || !_stays_at_top(path, s, y)) && return s, y, f, δ_sum, stop

        s_0::Float64 = s; mixed::Float64 = 0.0; f_sum::Float64 = 0.0; dt::Float64 = NEUTRAL_DT
        while (dt >= NEUTRAL_DT_MIN) && (path.s1 - s > 1e-10)
            step = _neutral_step(path, s, y, dt*exp(-y))
            if isnothing(step)
                dt /= 2
            else
                ds, dy, ds_mixed, df_sum = step
                s += ds; y -= dy; mixed += ds_mixed; f_sum += df_sum
                dt = min(2*dt, NEUTRAL_DT)
            end
        end
        # δ is the mean between the end of a layer and that of `_rise`
        δ::Float64 = (LAYER_δ_OUT - 2*LAYER_δ_MIN) / 2
        δ_sum += (s - s_0 - mixed)*(δ - 1.0)
        return s, y, f + f_sum/path.s1, δ_sum, stop + mixed/path.s1
    end

    # Does the gas get heavy again where it rises, and light again where it is mixed? Equations 2.8 to
    #    2.10 of Dieci & Lopez (2009), https://doi.org/10.1137/080724599. Round-off would decide the sign
    #    of a smaller change, and the gas then goes a long way in each of the two motions.
    function _stays_at_top(path::Path_t, s::Float64, y::Float64)::Bool
        look = NEUTRAL_LOOK*exp(-y); least = NEUTRAL_SLOPE*NEUTRAL_LOOK
        ∇_rise, _, ∇_mix = _both_gradients(path, s, y); δ = _expansion(path, s, y)
        return _expansion(path, s + look/∇_rise, y - look) < δ - least &&
                _expansion(path, s + look/∇_mix, y - look) > δ + least
    end

    # One step for the decrease h of y=ln(T), or less at the end of the path. Returns the changes of s
    #    and y, the length that is mixed, and what the rest adds to the integral of the flux factor.
    #    Returns nothing if the gas does not stay at the top, or if the step is too long.
    function _neutral_step(path::Path_t, s::Float64, y::Float64, h::Float64)
        margin(ds, h) = _expansion(path, s + ds, y - h) - LAYER_δ_OUT
        ∇_rise, _, ∇_mix = _both_gradients(path, s, y)

        # The step ends at the top, between that of gas which is only mixed (u=0) or only rises (u=1)
        h_mix = min(h, ∇_mix*(path.s1 - s)); ds_mix = h_mix/∇_mix
        ds_rise = min(h_mix/∇_rise, path.s1 - s); h_rise = ∇_rise*ds_rise
        end_at(u) = (ds_mix + u*(ds_rise - ds_mix), h_mix + u*(h_rise - h_mix))
        margin(end_at(0.0)...) > 0.0 > margin(end_at(1.0)...) || return nothing
        ds, h = end_at(_root(u -> margin(end_at(u)...), 0.0, 1.0, 1e-11))

        # Is the middle of the step also at the top? Do the same gases condense at the end, and stay there?
        abs(margin(ds/2, h/2)) < LAYER_δ_OUT/2 || return nothing
        any(_dryness(path, s + ds, y - h) .< 1e-9) && return nothing
        _gradient(path, s + ds, y - h)[3] == path.wet && _stays_at_top(path, s + ds, y - h) || return nothing

        # Both motions together cool the gas by h. No solution where the gradients jump inside of the step.
        ∇_rise, f, ∇_mix = _both_gradients(path, s + ds/2, y - h/2)
        mixed = (h - ∇_rise*ds) / (∇_mix - ∇_rise)
        return 0.0 <= mixed <= ds ? (ds, h, mixed, (ds - mixed)*(f - 1.0)) : nothing
    end

    # Gradient and flux factor of a rising parcel, and the gradient of gas that is only mixed
    function _both_gradients(path::Path_t, s::Float64, y::Float64)::NTuple{3,Float64}
        ∇, f, _ = _gradient(path, s, y)
        return ∇, f, _mixed_gradient(path, s, y)[1]
    end

    # Gradient in a layer that carries its flux by mixing, and which gases condense there
    function _mixed_gradient(path::Path_t, s::Float64, y::Float64)::Tuple{Float64,Vector{Bool}}
        p = path.p0*exp(-s)
        x = _mole_fractions(path.vaps, path.wet, path.x_vap, exp(y), p)
        ∇, _, wet = _gradient(path, s, y; mix=path.load/path.rho(x, exp(y), p))
        return ∇, wet
    end

    # Gradient and flux factor at s for y=ln(T), and which gases condense there
    function _gradient(path::Path_t, s::Float64, y::Float64;
                        mix::Float64=0.0)::Tuple{Float64,Float64,Vector{Bool}}
        ∇, f, condenses = saturated_gradient(path.vaps[path.wet], _all_wet(path, path.wet), path.∇_dry,
                                                exp(y), path.p0*exp(-s); mix=mix)
        wet::Vector{Bool} = copy(path.wet)
        wet[path.wet] = condenses
        return ∇, f, wet
    end

    # Thermal expansion at s for y=ln(T), if the gases `wet` condense and the others keep their
    #    proportions. Vapours without any other gas have no lighter gas to mix with.
    function _expansion(path::Path_t, s::Float64, y::Float64,
                        wet::Union{Vector{Bool},Nothing}=nothing)::Float64
        isnothing(path.rho) && return 1.0
        isnothing(wet) && (wet = _gradient(path, s, y)[3])
        _all_wet(path, wet) && return 1.0
        x = _mole_fractions(path.vaps, path.wet, path.x_vap, exp(y), path.p0*exp(-s))
        return expansion(path.vaps, wet, x, path.rho, exp(y), path.p0*exp(-s))
    end

    # Relative distance from saturation, p_sat/(x p) - 1, of each of the other gases at s for y=ln(T)
    function _dryness(path::Path_t, s::Float64, y::Float64)::Vector{Float64}
        all(path.wet) && return fill(Inf, length(path.wet))
        t = exp(y); p = path.p0*exp(-s)
        x = _mole_fractions(path.vaps, path.wet, path.x_vap, t, p)
        return [path.wet[i] || (x[i] <= 0.0) ? Inf : get_Psat(path.vaps[i], t)/(x[i]*p) - 1.0
                    for i in eachindex(x)]
    end

    # Update which gases condense from s on: those at saturation, unless they would evaporate. Such a
    #    gas keeps the amount that it has here.
    function _regroup!(path::Path_t, s::Float64, y::Float64)
        while true                  # the rain of one gas can saturate the next
            joins = _dryness(path, s, y) .< 1e-9
            any(joins) || break
            path.wet .|= joins
        end
        wet = _gradient(path, s, y)[3]
        wet == path.wet && return
        path.x_vap .= _mole_fractions(path.vaps, path.wet, path.x_vap, exp(y), path.p0*exp(-s))
        path.wet .= wet
        return
    end

    # One step of y=ln(T) along the gradient of a saturated parcel (RK4), with the flux factor, the
    #    temperature and the condensing gases in the middle of the step, and those at its end
    function _step(path::Path_t, s::Float64, y::Float64, h::Float64)
        k1, _ = _gradient(path, s, y)
        k2, _ = _gradient(path, s + h/2, y - k1*h/2)
        k3, f, wet = _gradient(path, s + h/2, y - k2*h/2)
        k4, _, wet_end = _gradient(path, s + h, y - k3*h)
        return y - (k1 + 2*k2 + 2*k3 + k4) * h/6, f, y - k2*h/2, wet, wet_end
    end

    # Follow the gradient of a saturated parcel from s to s_b, or up to where warm gas becomes the
    #    denser one or a gas stops to condense. Adds to the means of the flux factor and of the
    #    thermal expansion.
    function _rise(path::Path_t, s::Float64, y::Float64, s_b::Float64,
                    f::Float64, δ_sum::Float64, δ_min::Float64)::NTuple{5,Float64}
        s_a::Float64 = s; h::Float64 = (s_b - s_a) / LIFT_STEPS
        δ_a::Float64 = _expansion(path, s, y)
        for i in 1:LIFT_STEPS
            s = s_a + (i-1)*h
            # negative where a layer without convection begins
            margin(z) = _expansion(path, s + z, _step(path, s, y, z)[1]) + 2*LAYER_δ_MIN
            z::Float64 = h
            if !isnothing(path.rho)
                z_i = [0.0, h/2, h]; δ_i = margin.(z_i)
                if minimum(δ_i) < LAYER_δ_LOOK
                    # a thin layer can hide in the step: look at least every 0.5 K, and closer
                    #    at the start, which can be the top of a layer
                    n = 4*ceil(Int, (exp(y) - exp(_step(path, s, y, h)[1])) / SLOPE_DT)
                    z_i = [h*(j/n)^2 for j in 0:n]; δ_i = margin.(z_i)
                    # ... and at the lowest value between these places
                    low = [j for j in 2:n+1 if 0.0 < δ_i[j] <= min(δ_i[j-1], δ_i[min(j+1, n+1)], LAYER_δ_LOOK)]
                    append!(z_i, [_lowest(margin, z_i[j-1], z_i[min(j+1, n+1)]) for j in low])
                    sort!(z_i)
                    isempty(low) || (δ_i = margin.(z_i))
                end
                j = findnext(<(0.0), δ_i, 2)
                isnothing(j) || (z = _root(margin, z_i[j-1], z_i[j], 1e-12))
                δ_min = min(δ_min, minimum(isnothing(j) ? δ_i : δ_i[1:j-1]))
            end
            y_new, f_mid, y_mid, wet, wet_end = _step(path, s, y, z)
            if (wet != path.wet) || (wet_end != path.wet)   # end there, as the flux factor jumps
                changed(z) = _gradient(path, s + z, _step(path, s, y, z)[1])[3] != path.wet
                z = _first(changed, 0.0, z)
                y_new, f_mid, y_mid, wet, _ = _step(path, s, y, z)
            end
            δ = _expansion(path, s + z/2, y_mid, wet)
            δ_b = _expansion(path, s + z, y_new)
            δ_sum += ((δ_a + 4*δ + δ_b)/6 - 1.0) * z
            δ_min = min(δ, δ_b, δ_min)
            δ_a = δ_b
            f += (f_mid - 1.0) * z / path.s1
            y = y_new
            (z < h || wet_end != path.wet) && return s + z, y, f, δ_sum, δ_min
        end
        return s_b, y, f, δ_sum, δ_min
    end

    # Next condensation level above s_a, or the end of the path
    function _next_level(path::Path_t, s_a::Float64, y_a::Float64)::Float64
        function dryness(s)
            h = (s - s_a) / LIFT_STEPS; y = y_a
            for i in 1:LIFT_STEPS
                y = _step(path, s_a + (i-1)*h, y, h)[1]
            end
            return minimum(_dryness(path, s, y))
        end
        (all(path.wet) || (dryness(path.s1) >= 0.0)) && return path.s1
        # a gas that has just stopped to condense starts at saturation
        s_b = minimum(_dryness(path, s_a, y_a)) < 1e-9 ? min(s_a + path.s1/64, path.s1) : s_a
        return dryness(s_b) < 0.0 ? s_b : _root(dryness, s_b, path.s1, 1e-12)
    end

    # Cross a layer without convection, in steps of y=ln(T): up to where warm gas is lighter
    #    again, where the gases that rain out change, or to the end of the path. Its flux is
    #    F = ρ K c_p (T/H) f (∇_T - ∇) = K g ρ f/∇_dry (∇_T - ∇), and ds/dy = -1/∇_T.
    function _cross_layer(path::Path_t, s::Float64, y::Float64)::Tuple{Float64,Float64}
        ds_dy(s, y) = -1.0 / _mixed_gradient(path, s, y)[1]
        function step(h)
            k1 = ds_dy(s, y)
            k2 = ds_dy(s - k1*h/2, y - h/2)
            k3 = ds_dy(s - k2*h/2, y - h/2)
            k4 = ds_dy(s - k3*h, y - h)
            return s - (k1 + 2*k2 + 2*k3 + k4) * h/6
        end
        # A gas at saturation that would evaporate in the parcel can rain out in the layer
        saturated(s, y) = _dryness(path, s, y) .< 1e-9
        path.wet .|= saturated(s, y)
        path.wet .= _mixed_gradient(path, s, y)[2]
        others::Vector{Bool} = .!saturated(s, y)    # gases that can reach saturation

        # positive inside of the layer, which ends a little above δ=0, so that it does not begin
        #    again at once
        inside(s, y) = min(path.s1 - s, LAYER_δ_OUT - _expansion(path, s, y),
                            minimum(_dryness(path, s, y)[others]; init=Inf))

        edge(h) = inside(step(h), y - h)
        heavy(h) = LAYER_δ_OUT - _expansion(path, step(h), y - h)
        h::Float64 = LAYER_DLNT; rises::Bool = true         # does δ rise at the end of a step?
        while true
            # Steps of 1 K near δ=0, as the gas can be light in a narrow range above a melting point
            near = _expansion(path, s, y) > -LAYER_δ_LOOK
            h = near ? SLOPE_DT * exp(-y) : LAYER_DLNT
            if near
                rose = rises; rises = heavy(0.99h) > heavy(h)
                top = rose && !rises ? _lowest(heavy, 0.0, h) : h
                (top < h) && (edge(top) <= 0.0) && (h = top; break)
            end
            edge(h) > 0.0 || break
            s, y = step(h), y - h
            _mixed_gradient(path, s, y)[2] == path.wet || return s, y
            others .= .!saturated(s, y)
        end
        h = _root(edge, 0.0, h, 1e-12)
        s_new = step(h)
        return (path.s1 - s_new < 1e-10 ? path.s1 : s_new), y - h
    end

    """
    **Convective flux between two cells, if convection stops on a part of the way.**

    The layer without convection carries the flux by mixing, and the rest of the path carries it
    by convection. Both parts share the excess of the temperature gradient. The thickness of the
    layer follows from the flux, so it can be much thinner than a cell.

    Arguments:
    - `lift::Function`      `lift_parcel` as a function of `load`
    - `t1::Float64`         temperature of the upper cell [K]
    - `s1::Float64`         ln(p0/p1) between the cells
    - `conv::Float64`       convective flux of dry gas for an excess gradient of 1 [W m-2]
    - `mix::Float64`        `K g` of the mixing [m3 s-3]
    - `guess::Float64`      flux at which the search starts [W m-2]

    Returns:
    - `flux::Float64`       heat flux [W m-2]
    """
    function stopped_flux(lift::Function, t1::Float64, s1::Float64, conv::Float64,
                            mix::Float64, guess::Float64)::Float64
        # Excess gradient that is left for a flux exp(q), scaled to less than 1
        function excess(q)
            t, f, δ, _, stop = lift(exp(q) / mix)
            part = 1.0 - stop
            left = log(t / t1) / s1
            if part > 1e-9
                f_part = 1.0 + (f - 1.0)/part       # mean over the part that convects
                left -= part * (exp(q)/(conv*f_part*sqrt(clamp(δ, LAYER_δ_MIN, 1.0))))^(2/3)
            end
            return left / (1.0 + abs(left))
        end

        # Bracket of the root in q=ln(F), as the excess decreases with the flux
        q::Float64 = log(guess)
        step::Float64 = excess(q) > 0.0 ? 0.5 : -0.5
        while excess(q + step) * step > 0.0
            step > -300.0 || return 0.0         # no excess, apart from round-off
            q += step
            step *= 2.0
        end
        return exp(_root(excess, q, q + step, 1e-10))
    end

    # Root of a function between a and b, where it has opposite signs (Illinois algorithm, and
    #    bisection in every second step, as the function can jump). It lies within `tol` of the
    #    result, at which the function is not positive.
    function _root(fun::Function, a::Float64, b::Float64, tol::Float64)::Float64
        f_a::Float64 = fun(a); f_b::Float64 = fun(b)
        for k in 1:ROOT_ITERS
            ((f_b == 0.0) || (abs(a - b) < tol)) && break
            c = iseven(k) ? (a + b)/2 : b + (a - b) * f_b / (f_b - f_a)
            abs(c - b) < tol/2 && (c = b + copysign(tol/2, a - b))
            f_c = fun(c)
            (f_c > 0.0) == (f_b > 0.0) ? (f_a /= 2) : ((a, f_a) = (b, f_b))
            b, f_b = c, f_c
        end
        return f_b <= 0.0 ? b : a
    end

    # Place of the lowest value of a function between a and b (golden-section search), or a place where
    #    it is negative
    function _lowest(fun::Function, a::Float64, b::Float64)::Float64
        r::Float64 = (sqrt(5.0) - 1.0)/2
        c::Float64 = b - r*(b - a); d::Float64 = a + r*(b - a); f_c::Float64 = fun(c); f_d::Float64 = fun(d)
        for _ in 1:LOWEST_ITERS
            min(f_c, f_d) < 0.0 && break
            if f_c < f_d
                b, d, f_d = d, c, f_c; c = b - r*(b - a); f_c = fun(c)
            else
                a, c, f_c = c, d, f_d; d = a + r*(b - a); f_d = fun(d)
            end
        end
        return f_c < f_d ? c : d
    end

    # First place between s_lo and s_hi where a condition holds, by bisection
    function _first(cond::Function, s_lo::Float64, s_hi::Float64)::Float64
        cond(s_lo) && return s_lo
        for _ in 1:LCL_ITERS
            s_mid = 0.5 * (s_lo + s_hi)
            cond(s_mid) ? (s_hi = s_mid) : (s_lo = s_mid)
        end
        return s_hi
    end

    export saturated_gradient, lift_parcel, stopped_flux, rain_out

end # end module
