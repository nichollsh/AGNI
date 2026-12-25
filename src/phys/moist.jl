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
    const LCL_ITERS::Int64     = 60      # bisections to find the condensation level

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
    its rain has left the parcel. The gradient is continuous there.

    Arguments:
    - `vaps::Vector{Gas_t}` gases that condense
    - `pure::Bool`          the parcel contains no other gas, so that `Σ x = 1`
    - `∇_dry::Float64`      gradient dln(T)/dln(p) of the mixture without condensation
    - `t::Float64`          temperature [K]
    - `p::Float64`          total pressure [Pa]

    Returns:
    - `∇::Float64`          gradient dln(T)/dln(p) of the parcel
    - `f::Float64`          factor applied to the convective heat flux
    """
    function saturated_gradient(vaps::Vector{Gas_t}, pure::Bool, ∇_dry::Float64,
                                    t::Float64, p::Float64)::Tuple{Float64,Float64}

        # Mole fraction, latent heat, and slope of the saturation curve
        n::Int64 = length(vaps)
        x = zeros(Float64, n); β = zeros(Float64, n); γ = zeros(Float64, n)
        for i in 1:n
            p_sat, β[i], γ[i] = phase_change(vaps[i], t)
            x[i] = min(p_sat / p, 1.0)
        end
        if pure || (sum(x) > 1.0)
            x ./= sum(x)
        end

        # A flat saturation curve (at very low temperatures) would evaporate rain
        wet::Vector{Bool} = @. (β > 0.0) && (γ * ∇_dry > 1.0)

        while any(wet)
            X = 0.0; B = 0.0; G = 0.0; Q = 0.0
            for i in 1:n
                wet[i] || continue
                X += x[i]
                B += x[i]*β[i]
                G += x[i]*γ[i]
                Q += x[i]*β[i]*γ[i]
                for j in 1:n
                    (wet[j] && (i != j)) && (Q += x[i]*x[j]*β[i]*(γ[j] - γ[i]))
                end
            end
            d::Float64 = 1.0 - X
            ∇::Float64 = (d + B) / (d/∇_dry + Q)

            # Would one of several gases evaporate?
            i_dry::Int64 = 0
            for i in 1:n
                (wet[i] && (count(wet) > 1) && (d*γ[i] + G)*∇ < 1.0) && (i_dry = i)
            end
            i_dry == 0 && return ∇, min(1.0 + Q*∇_dry/d, FLUX_FAC_MAX)
            wet[i_dry] = false
        end

        return ∇_dry, 1.0
    end

    """
    **Lift a parcel of gas from one pressure to another, with condensation.**

    The parcel follows the dry gradient `∇_dry` up to its first condensation level, and then the
    gradient from `saturated_gradient`. Each other gas joins where its mole fraction at the start
    reaches saturation, as in `chemistry._sat_aloft!`. A gas that is saturated at the start
    condenses along the whole path.

    Arguments:
    - `vaps::Vector{Gas_t}`     gases that can condense
    - `pure::Bool`              the parcel contains no other gas
    - `x_vap::Vector{Float64}`  mole fractions of `vaps` in the parcel at the start
    - `∇_dry::Float64`          gradient dln(T)/dln(p) without condensation
    - `t0::Float64`             temperature at the start [K]
    - `p0::Float64`             pressure at the start [Pa]
    - `p1::Float64`             pressure at the end [Pa], less than `p0`

    Returns:
    - `t1::Float64`             temperature at the end [K]
    - `f::Float64`              factor applied to the convective heat flux (1 if dry)
    """
    function lift_parcel(vaps::Vector{Gas_t}, pure::Bool, x_vap::Vector{Float64},
                            ∇_dry::Float64, t0::Float64, p0::Float64,
                            p1::Float64)::Tuple{Float64,Float64}

        # Path coordinate s = ln(p0/p), from 0 to s1
        s1::Float64 = log(p0 / p1)
        t_dry(s) = t0 * exp(-∇_dry * s)

        # Is a gas saturated on the dry path?
        is_wet(i, s) = (x_vap[i] > 0.0) && (x_vap[i] * p0 * exp(-s) >= get_Psat(vaps[i], t_dry(s)))
        any_wet(s) = any(i -> is_wet(i, s), eachindex(vaps))
        any_wet(s1) || return t_dry(s1), 1.0

        # First condensation level
        s_wet::Float64 = _first(any_wet, 0.0, s1)
        wet::Vector{Bool} = [is_wet(i, s_wet) for i in eachindex(vaps)]
        y::Float64 = log(t_dry(s_wet))
        f::Float64 = 1.0    # mean over the path, of which only the saturated part condenses

        # Condensation levels of the other gases
        while !all(wet)
            s_new, new = _next_level(vaps, wet, x_vap, ∇_dry, s_wet, y, s1, p0)
            any(new) || break
            y, f = _rise(vaps[wet], false, ∇_dry, s_wet, y, s_new, p0, s1, f)
            s_wet = s_new
            wet = wet .| new
        end

        y, f = _rise(vaps[wet], pure && all(wet), ∇_dry, s_wet, y, s1, p0, s1, f)
        return exp(y), f
    end

    # Integrate y=ln(T) of a saturated parcel from s_a to s_b (RK4), and add to the mean of f
    function _rise(vaps::Vector{Gas_t}, pure::Bool, ∇_dry::Float64, s_a::Float64, y::Float64,
                    s_b::Float64, p0::Float64, s1::Float64, f::Float64)::Tuple{Float64,Float64}
        grad(s, y) = saturated_gradient(vaps, pure, ∇_dry, exp(y), p0*exp(-s))
        h::Float64 = (s_b - s_a) / LIFT_STEPS
        for i in 1:LIFT_STEPS
            s  = s_a + (i-1)*h
            k1, _ = grad(s, y)
            k2, _ = grad(s + h/2, y - k1*h/2)
            k3, f_mid = grad(s + h/2, y - k2*h/2)
            k4, _ = grad(s + h, y - k3*h)
            y -= (k1 + 2*k2 + 2*k3 + k4) * h/6
            f += (f_mid - 1.0) * h / s1
        end
        return y, f
    end

    # Next condensation level on the path of a parcel that is saturated with `vaps[wet]`, and
    #    the gases that condense from there on
    function _next_level(vaps::Vector{Gas_t}, wet::Vector{Bool}, x_vap::Vector{Float64},
                            ∇_dry::Float64, s_a::Float64, y_a::Float64, s1::Float64, p0::Float64)
        function new(s)
            t = exp(_rise(vaps[wet], false, ∇_dry, s_a, y_a, s, p0, s1, 1.0)[1])
            return [!wet[i] && (x_vap[i] > 0.0) && (x_vap[i]*p0*exp(-s) >= get_Psat(vaps[i], t))
                    for i in eachindex(vaps)]
        end
        any(new(s1)) || return s1, falses(length(vaps))
        s_new = _first(s -> any(new(s)), s_a, s1)
        return s_new, new(s_new)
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

    export saturated_gradient, lift_parcel

end # end module
