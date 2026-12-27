# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0

"""
**Sulfur vapour in chemical equilibrium between S2 and S8.**

AGNI stores all sulfur vapour as the gas S2. In this module `x` is the mole fraction of S2 in
the model gas, with the atoms of all molecules S2 to S8 counted as S2.

A molecule with `k` atoms has the partial pressure `p_k = K_k(T) p_2^(k/2)`. The constants
`K_k` come from the heat capacities, enthalpies and entropies of Rau et al. (1973). They are fits
to vapour densities at 1273 K and below. The gas is an ideal mixture.

- Rau, Kutty & Guedes de Carvalho (1973), https://doi.org/10.1016/S0021-9614(73)80045-X
- Peng & Zhao (2001), https://doi.org/10.1006/jcht.2001.0835
- Zahnle et al. (2016), https://doi.org/10.3847/0004-637X/824/2/137
"""
module sulfur

    # Local files
    import ..consts: R_gas
    import ..species: TMP_FADE_S2, TMP_CRIT_S2, LOGP_CRIT_S2

    const N_S2::NTuple{7,Float64} = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0) # k/2: moles of S2 that make 1 mole of S2 to S8

    # Rau et al. (1973) at 1 atm: Cp = a + b T + c / T^2 [J K-1 mol-1] from Table 1,
    #    enthalpy [J mol-1] and entropy [J K-1 mol-1] at 298.15 K from Table 2
    const CAL::Float64 = 4.184      # thermochemical calorie [J]
    const T_REF::Float64 = 298.15   # [K]
    const P_REF::Float64 = 101325.0 # [Pa]
    const RAU_A::NTuple{7,Float64} = CAL .* (8.54, 12.854, 19.092, 25.558, 31.580, 37.038, 42.670)
    const RAU_B::NTuple{7,Float64} = 1e-3CAL .* (0.28, 1.04, 0.783, 0.253, 0.120, 0.613, 0.860)
    const RAU_C::NTuple{7,Float64} = -1e5CAL .* (0.79, 1.554, 2.820, 3.771, 4.400, 4.723, 5.110)
    const RAU_H::NTuple{7,Float64} = 1e3CAL .* (31.20, 33.81, 34.84, 26.14, 24.36, 27.17, 24.32)
    const RAU_S::NTuple{7,Float64} = CAL .* (54.40, 64.39, 74.22, 73.74, 84.60, 97.41, 102.76)
    const TMP_MIN::Float64 = 200.0  # below this the fits lose their meaning, and all vapour is S8 [K]

    # Vapour pressure of sulfur
    const PRS_CRIT::Float64 = 179.7 * P_REF     # critical pressure [Pa], Peng & Zhao (2001)
    const TMP_SOLID::Float64 = 389.5            # sulfur is solid below this temperature [K]
    const SLOPE_SOLID::Float64 = 11800.0        # slope of ln p of the solid [K], Zahnle et al. (2016) Eq. 4

    """
    **Heat capacity, enthalpy, and equilibrium constant of S2 to S8.**

    Arguments:
    - `T::Float64`      temperature [K]

    Returns:
    - `cp`              heat capacities [J K-1 mol-1]
    - `h`               enthalpies [J mol-1]
    - `lnK`             logarithms of `K_k` for pressures in Pa
    """
    function _thermo(T::Float64)::NTuple{3,NTuple{7,Float64}}
        cp = @. RAU_A + RAU_B * T + RAU_C / T^2
        h  = @. RAU_H + RAU_A * (T - T_REF) + RAU_B / 2 * (T^2 - T_REF^2) - RAU_C * (1/T - 1/T_REF)
        s  = @. RAU_S + RAU_A * log(T / T_REF) + RAU_B * (T - T_REF) - RAU_C / 2 * (1/T^2 - 1/T_REF^2)
        g  = @. h - T * s
        lnK = @. (N_S2 * g[1] - g) / (R_gas * T) + (1 - N_S2) * log(P_REF)
        return (cp, h, lnK)
    end

    """
    **Partial pressures of S2 to S8 that satisfy `sum(w_k p_k) = P`.**

    The logarithm of the sum is convex in `ln(p_2)`, so Newton's method converges from any start.

    Arguments:
    - `lnK`             logarithms of the equilibrium constants for pressures in Pa
    - `w`               weights `w_k`, with `w_2 >= 1`
    - `P::Float64`      target of the sum [Pa]

    Returns:
    - `p`               partial pressures [Pa]
    """
    function _solve_pressures(lnK::NTuple{7,Float64}, w::NTuple{7,Float64}, P::Float64)::NTuple{7,Float64}
        lnw = @. lnK + log(w)
        y::Float64 = log(P) # ln(p_2)
        for _ in 1:60
            q = @. lnw + N_S2 * y
            q_max = maximum(q)
            e = @. exp(q - q_max)
            dy = (q_max + log(sum(e)) - log(P)) * sum(e) / sum(N_S2 .* e)
            y -= dy
            abs(dy) < 1e-13 * max(1.0, abs(y)) && break
        end
        return @. exp(lnK + N_S2 * y)
    end

    """
    **Split the sulfur vapour of a gas mixture into S2 to S8.**

    Arguments:
    - `T::Float64`      temperature [K]
    - `P::Float64`      total pressure [Pa]
    - `x::Float64`      mole fraction of S2 in the model gas, all sulfur atoms counted as S2

    Returns:
    - `n::Float64`      moles of true gas per mole of model gas
    - `share::Float64`  share of the sulfur atoms that is in S2
    - `δ::Float64`      `1 + dln(n)/dln(T)` at constant pressure
    - `C_S::Float64`    heat capacity of the sulfur vapour per mole of model gas, with the
                        heat of the reactions between S2 and S8 [J K-1 mol-1]
    """
    function sulfur_split(T::Float64, P::Float64, x::Float64)::NTuple{4,Float64}
        x < 1e-300 && return (1.0, 1.0, 1.0, 0.0) # 1/x must be finite
        x = min(x, 1.0)
        T = max(T, TMP_MIN)
        cp, h, lnK = _thermo(T)

        # The other gases have (1-x)/x moles per mole of S2 equivalents
        w = @. 1 + N_S2 * (1 - x) / x
        p = _solve_pressures(lnK, w, P)
        A = sum(N_S2 .* p)

        # dlnp_k = dln(p_k)/dln(T) at constant P and x, from the derivative of the solved sum
        Δh = @. (h - N_S2 * h[1]) / (R_gas * T) # heat of the reaction k/2 S2 = S_k, over R T
        dlnp_2 = -sum(w .* p .* Δh) / sum(w .* p .* N_S2)
        dlnp = @. Δh + N_S2 * dlnp_2
        dlnA = sum(N_S2 .* p .* dlnp) / A

        # C_S = dH/dT with H = x / A * sum(p_k h_k); n = P x / A gives δ = 1 - dln(A)/dln(T)
        C_S = x / A * (sum(@. p * (cp + h * dlnp / T)) - sum(p .* h) * dlnA / T)
        return (min(P * x / A, 1.0), p[1] / A, 1 - dlnA, C_S)
    end

    """
    **True pressure of sulfur vapour from its S2-equivalent pressure.**

    Arguments:
    - `T::Float64`      temperature [K]
    - `E::Float64`      pressure if all sulfur atoms of this vapour were S2 [Pa]

    Returns:
    - `p::Float64`      sum of the partial pressures of S2 to S8 [Pa]
    """
    function sulfur_pressure(T::Float64, E::Float64)::Float64
        E <= 0.0 && return 0.0
        return sum(_solve_pressures(_thermo(max(T, TMP_MIN))[3], N_S2, E))
    end

    """
    **Fugacity coefficient of pure saturated sulfur vapour.**

    From the equation of state of Peng & Robinson (1976), https://doi.org/10.1021/i160057a011.

    Arguments:
    - `T::Float64`      temperature [K]
    - `P::Float64`      saturation pressure [Pa]

    Returns:
    - `ϕ::Float64`      fugacity coefficient
    """
    function _fugacity_coeff(T::Float64, P::Float64)::Float64
        T_r, P_r = T / TMP_CRIT_S2, P / PRS_CRIT
        # acentric factor
        ω = -1 - log10(_psat_liquid(0.7 * TMP_CRIT_S2) / PRS_CRIT)
        α = (1 + (0.37464 + 1.54226ω - 0.26992ω^2) * (1 - sqrt(T_r)))^2
        a = 0.45724α * P_r / T_r^2
        b = 0.07780P_r / T_r

        # largest root of the cubic equation, approached from the ideal gas (z = 1)
        z::Float64 = 1.0
        for _ in 1:100
            f = z^3 + (b - 1) * z^2 + (a - 3b^2 - 2b) * z - (a * b - b^2 - b^3)
            dz = f / (3z^2 + 2 * (b - 1) * z + a - 3b^2 - 2b)
            z -= dz
            abs(dz) < 1e-14 && break
        end
        return exp(z - 1 - log(z - b) - a / (sqrt(8) * b) * log((z + (1 + sqrt(2)) * b) / (z + (1 - sqrt(2)) * b)))
    end

    """
    **Total vapour pressure over liquid sulfur, Peng & Zhao (2001) Eq. 11 [Pa].**
    """
    function _psat_liquid(T::Float64)::Float64
        τ = 1 - T / TMP_CRIT_S2
        return PRS_CRIT * exp((-7.245867τ + 0.187391τ^1.5 + 5.271390τ^3 - 12.128352τ^6) * TMP_CRIT_S2 / T)
    end

    """
    **Saturation of sulfur vapour over liquid or solid sulfur.**

    `B` is the measured vapour pressure of pure sulfur, times its fugacity coefficient because the
    gas here is an ideal mixture. Over the solid it follows the slope of Zahnle et al. (2016).
    `A` counts the atoms of the same vapour as S2.

    Between `TMP_FADE_S2` and the critical temperature `A` rises to 10000 bar, so that the
    condensation of sulfur fades out as in `species.fade_sat_S2!`. This is a numerical rule.

    Arguments:
    - `T::Float64`      temperature [K], at most `TMP_CRIT_S2`

    Returns:
    - `A::Float64`      S2-equivalent pressure of the saturated vapour [Pa]
    - `B::Float64`      true pressure of the saturated vapour [Pa]
    """
    function sulfur_saturation(T::Float64)::NTuple{2,Float64}
        T = clamp(T, TMP_MIN, TMP_CRIT_S2)
        T_liq = max(T, TMP_SOLID)
        p_liq = _psat_liquid(T_liq)
        B = p_liq * _fugacity_coeff(T_liq, p_liq) * exp(-SLOPE_SOLID * (1/T - 1/T_liq))

        if T > TMP_FADE_S2
            loga = log10(sulfur_saturation(TMP_FADE_S2)[1])
            loga += (LOGP_CRIT_S2 - loga) * (T - TMP_FADE_S2) / (TMP_CRIT_S2 - TMP_FADE_S2)
            return (10^loga, B)
        end

        p = _solve_pressures(_thermo(T)[3], ntuple(_ -> 1.0, 7), B)
        return (sum(N_S2 .* p), B)
    end

    """
    **Largest mole fraction of S2 in the model gas before sulfur condenses.**

    The other gases keep the pressure that the saturated vapour leaves: `x = A / (P - B + A)`.

    Arguments:
    - `T::Float64`      temperature [K]
    - `P::Float64`      total pressure [Pa]

    Returns:
    - `x::Float64`      mole fraction, 1 where sulfur does not condense
    """
    function sulfur_max_vmr(T::Float64, P::Float64)::Float64
        T <= TMP_CRIT_S2 || return 1.0
        A, B = sulfur_saturation(T)
        return P > B ? A / (P - B + A) : 1.0
    end

    """
    **Temperature at which sulfur begins to condense.**

    Arguments:
    - `P::Float64`      total pressure [Pa]
    - `x::Float64`      mole fraction of S2 in the model gas

    Returns:
    - `T::Float64`      dew temperature [K], between `TMP_MIN` and `TMP_CRIT_S2`
    """
    function sulfur_dew_temperature(P::Float64, x::Float64)::Float64
        lo, hi = TMP_MIN, TMP_CRIT_S2
        for _ in 1:40
            mid = (lo + hi) / 2
            sulfur_max_vmr(mid, P) >= min(x, 1.0) ? (hi = mid) : (lo = mid)
        end
        return hi
    end

end # end module
