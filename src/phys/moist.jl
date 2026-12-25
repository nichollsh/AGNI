# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0

"""
**Module containing the temperature gradient of a parcel of gas that rises and condenses.**

One gas (`vap`) condenses, and all gases are ideal. The condensate leaves the parcel as soon as
it forms, so the ascent is pseudoadiabatic.
"""
module moist

    import ..consts: R_gas
    import ..species: Gas_t, get_Psat, get_Lv

    # Constants
    const SLOPE_DT::Float64    = 1.0     # half-width for the slope of the saturation curve [K]
    const FLUX_FAC_MAX::Float64 = 1.0e3  # largest flux factor; it diverges in a pure vapour
    const LIFT_STEPS::Int64    = 8       # RK4 steps along the saturated part of a path
    const LCL_ITERS::Int64     = 60      # bisections to find the condensation level

    """
    **Temperature gradient of a rising parcel that is saturated with vapour.**

    Equation 1 of Graham et al. (2021) for one condensable gas and no retained condensate:
        `∇ = (d + x β) / (d/∇_dry + x β γ)`
    https://doi.org/10.3847/PSJ/ac214c

    Where `x = p_sat/p` is the mole fraction of the vapour, `d = 1-x` is that of the other
    gases, `β = L/(R T)`, and `1/∇_dry = C/R` is the molar heat capacity of the mixture. The
    paper has `β^2` in place of `β γ`. The two are equal only for an ideal vapour. Here
    `γ = dln(p_sat)/dln(T)` is the slope of the tabulated saturation curve, so that the energy
    budget closes. The table is linear between its points (0.1 K apart), so the slope over one
    interval is a staircase. It is taken over `2*SLOPE_DT` instead, because the solver needs a
    continuous gradient. This also smooths the kink of the curve at the melting point.

    A saturated parcel that is warmer than its surroundings also contains more vapour. At
    constant pressure this multiplies the heat which it carries by:
        `f = 1 + x β γ ∇_dry / d`

    Arguments:
    - `vap::Gas_t`          gas that condenses
    - `pure::Bool`          the parcel contains no other gas, so that x=1
    - `∇_dry::Float64`      gradient dln(T)/dln(p) of the mixture without condensation
    - `t::Float64`          temperature [K]
    - `p::Float64`          total pressure [Pa]

    Returns:
    - `∇::Float64`          gradient dln(T)/dln(p) of the parcel
    - `f::Float64`          factor applied to the convective heat flux
    """
    function saturated_gradient(vap::Gas_t, pure::Bool, ∇_dry::Float64,
                                    t::Float64, p::Float64)::Tuple{Float64,Float64}

        # Stay just below the critical point, where the saturation curve ends and L=0
        t = min(t, vap.T_crit - 1e-3)

        # Mole fractions
        x::Float64 = pure ? 1.0 : min(get_Psat(vap, t) / p, 1.0)
        d::Float64 = 1.0 - x

        # Phase change (the table of the saturation curve covers the whole width of the slope)
        β::Float64 = get_Lv(vap, t) * vap.mmw / (R_gas * t)
        t_mid::Float64 = min(t, vap.T_crit - SLOPE_DT)
        γ::Float64 = t_mid * log(10.0) *
                        (vap.sat_I(t_mid + SLOPE_DT) - vap.sat_I(t_mid - SLOPE_DT)) / (2*SLOPE_DT)

        # A flat table (at very low temperatures) would evaporate rain, which has left the parcel
        (β > 0.0 && γ * ∇_dry > 1.0) || return ∇_dry, 1.0

        return (d + x*β) / (d/∇_dry + x*β*γ), min(1.0 + x*β*γ*∇_dry/d, FLUX_FAC_MAX)
    end

    """
    **Lift a parcel of gas from one pressure to another, with condensation.**

    The parcel follows the dry gradient `∇_dry` up to its condensation level, and then the
    gradient from `saturated_gradient`. A parcel that is saturated at the start condenses along
    the whole path.

    Arguments:
    - `vap::Gas_t`          gas that condenses
    - `pure::Bool`          the parcel contains no other gas
    - `x_vap::Float64`      mole fraction of the vapour in the parcel at the start
    - `∇_dry::Float64`      gradient dln(T)/dln(p) without condensation
    - `t0::Float64`         temperature at the start [K]
    - `p0::Float64`         pressure at the start [Pa]
    - `p1::Float64`         pressure at the end [Pa], less than `p0`

    Returns:
    - `t1::Float64`         temperature at the end [K]
    - `f::Float64`          factor applied to the convective heat flux (1 if dry)
    """
    function lift_parcel(vap::Gas_t, pure::Bool, x_vap::Float64, ∇_dry::Float64,
                            t0::Float64, p0::Float64, p1::Float64)::Tuple{Float64,Float64}

        # Path coordinate s = ln(p0/p), from 0 to s1
        s1::Float64 = log(p0 / p1)
        t_dry(s) = t0 * exp(-∇_dry * s)

        # Does the vapour condense before the end of the path?
        saturated(s) = x_vap * p0 * exp(-s) >= get_Psat(vap, t_dry(s))
        if (x_vap <= 0.0) || !saturated(s1)
            return t_dry(s1), 1.0
        end

        # Find the condensation level by bisection
        s_lo::Float64 = 0.0
        s_hi::Float64 = saturated(0.0) ? 0.0 : s1
        for _ in 1:LCL_ITERS
            s_mid = 0.5 * (s_lo + s_hi)
            saturated(s_mid) ? (s_hi = s_mid) : (s_lo = s_mid)
        end

        # Integrate ln(T) from there to the end of the path (RK4)
        grad(s, y) = saturated_gradient(vap, pure, ∇_dry, exp(y), p0*exp(-s))
        h::Float64 = (s1 - s_hi) / LIFT_STEPS
        y::Float64 = log(t_dry(s_hi))
        f::Float64 = 1.0    # mean over the path, of which only the saturated part condenses
        for i in 1:LIFT_STEPS
            s  = s_hi + (i-1)*h
            k1, _ = grad(s, y)
            k2, _ = grad(s + h/2, y - k1*h/2)
            k3, f_mid = grad(s + h/2, y - k2*h/2)
            k4, _ = grad(s + h, y - k3*h)
            y -= (k1 + 2*k2 + 2*k3 + k4) * h/6
            f += (f_mid - 1.0) * h / s1
        end

        return exp(y), f
    end

    export saturated_gradient, lift_parcel

end # end module
