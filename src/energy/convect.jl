# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0

"""
**Convection and Kzz submodule of `energy`.**
"""
module convect

    # System libraries
    using Logging
    using Printf

    # Local files
    import ..atmosphere
    import ..phys
    import ..density: calc_rho_mix
    import ..moist: lift_parcel, stopped_flux, expansion, rain_out
    import ..species: get_Psat, EOS_IDEAL

    # Constants
    const CONVECT_MIN_PRESSURE::Float64   = 1e-9      # lowest pressure at which convection is allowed [bar]
    const CONVECT_REAL_GAS::Bool          = false     # use real gas EOS in convection scheme, if RG EOS enabled
    const VAPOUR_WARN_VMR::Float64        = 0.01      # warn about two saturated vapours from this mole fraction, not for traces

    """
    **Calculate convective fluxes using mixing length theory.**

    Convective energy transport fluxes are calculated at every level edge, just
    like the radiative fluxes. By using MLT to parameterise convection, we can also
    calculate Kzz directly.

    Convection is dry unless `atmos.mlt_moist=true`. A parcel that rises from the cell below
    an edge then releases the heat of condensation (see `moist.lift_parcel`). Its
    gradient replaces `∇_ad`, and the flux includes the heat of the vapour that it carries.
    The parcel starts with the vapours which reach its cell from below: the mixing ratios before
    rainout and re-evaporation, limited by saturation at the present temperature.

    If `atmos.mlt_kstop` is set, convection also stops where saturated gas gets denser when it
    warms, because its vapour is heavy (thermal expansion `δ < 0`). Mixing with the coefficient
    `mlt_kstop` carries the heat there (see `moist.stopped_flux`), as part of `flux_cdry`. The
    velocity of the convection above and below such a layer is multiplied by `δ^0.5`, with the
    mean of `δ` along the path of the parcel. For `mlt_kstop=0` it is the smallest `δ`, so that
    the flux fades out before it stops.

    Uses the mixing length formulation outlined by Joyce & Tayar (2023), which
    was also implemented in Lee et al. (2024), and also partially outlined in the review by
    Robinson & Marley (2014).
    https://arxiv.org/abs/2303.09596
    https://doi.org/10.1093/mnras/stae537
    https://ui.adsabs.harvard.edu/abs/1962JGR....67.3095B/abstract

     The adiabatic lapse rate is formulated as:
        `∇_ad = dln(T)/dln(P) = (P/T)*(dT/dP) = (P/T)*(1/[ρ c_p])`
    for an ideal gas, this becomes:
        `∇_ad = R / (μ c_p)`

    The mixing length is set to asymptotically approach H (for z>>H) or z (for
    z<H) as per Blackadar (1962). Alternatively, it can be set equal to H.
    https://doi.org/10.1029/JZ067i008p03095

    The scale height is formulated as:
        `Hp = P / (ρ g)`
    Where ρ is obtained from the equation of state.

    To account for convective stability due to compositional gradients, we can use the
    Ledoux criterion rather than the Schwarzschild criterion. This is described nicely in
    Gabriel et al. (2014), as well as Salaris & Cassisi (2017).
    http://dx.doi.org/10.1051/0004-6361/201423442
    https://doi.org/10.1098/rsos.170192

    In the ideal gas regime, the Ledoux criterion can be simply written as:
        `∇_ld = ∇_ad + dln(μ)/dln(P)`
    Using Equation (10) of Gabriel+14. Taking β=Pg/P=1 means the gas pressure equals the
    total pressure, neglecting pressure contributions from ions and electrons.

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be used.

    Returns:
    - `Bool`                    whether the calculation succeeded
    """
    function convection!(atmos::atmosphere.Atmos_t)::Bool

        # Reset arrays
        fill!(atmos.mask_c,     false)
        fill!(atmos.mask_stop,  false)
        fill!(atmos.flux_cdry,  0.0)
        fill!(atmos.Kzz,        0.0)
        fill!(atmos.λ_conv,     0.0)
        fill!(atmos.w_conv,     0.0)

        # Work variables
        Hp::Float64 = 0.0; hgt::Float64 = 0.0
        m1::Float64 = 0.0; m2::Float64 = 0.0; mt::Float64 = 0.0
        mu::Float64 = 0.0; c_p::Float64 = 0.0; rho::Float64 = 0.0
        ∇_ad::Float64 = 0.0; ∇_pr::Float64 = 0.0; ∇_μ::Float64 = 0.0; staby::Float64 = 0.0

        # Moist convection
        f_moist::Float64 = 1.0; tmp_par::Float64 = 0.0
        moist::Bool = atmos.mlt_moist && !isempty(atmos.condensates)
        vaps = [atmos.gas_dat[c] for c in atmos.condensates]
        x_trap = [atmos.gas_cvmr[c][end] for c in atmos.condensates] # cold trap, from below
        dry = [g for g in atmos.gas_names if !(g in atmos.condensates)]

        # Layers without convection, because of heavy vapour
        δ::Float64 = 1.0; δ_min::Float64 = 1.0; stop::Float64 = 0.0
        atmos.num_heavy = 0

        # Loop from bottom upwards (over cell-edges)
        for i in range(start=atmos.nlev_l-1, step=-1, stop=2)

            # Optionally skip low pressures
            if atmos.pl[i] <= CONVECT_MIN_PRESSURE * 1.0e5  # convert bar to Pa
                break
            end

            # Profile lapse rate: d(ln T)/d(ln P) = (P/T)*(dT/dP)
            ∇_pr = log(atmos.tmp[i-1]/atmos.tmp[i]) / log(atmos.p[i-1]/atmos.p[i])

            # Mass weights
            m1 = atmos.layer_σ[i-1]
            m2 = atmos.layer_σ[i]
            mt = m1+m2

            # Normalise weights
            m1 = m1/mt
            m2 = m2/mt

            # Properties interpolated to layer edge
            mu   = atmos.layer_μ[i]    * m2 + atmos.layer_μ[i-1]    * m1
            c_p  = atmos.layer_cp[i]   * m2 + atmos.layer_cp[i-1]   * m1
            rho  = atmos.layer_ρ[i]    * m2 + atmos.layer_ρ[i-1]    * m1
            Hp   = atmos.layer_Hp[i]   * m2 + atmos.layer_Hp[i-1]   * m1

            # Dry convective lapse rate
            if atmos.real_gas && CONVECT_REAL_GAS
                # general solution
                ∇_ad = atmos.pl[i] / (atmos.tmpl[i] * rho * c_p)
            else
                # ideal gas solution
                ∇_ad = (phys.R_gas / mu) / c_p
            end

            # Moist convective lapse rate, for a parcel which rises from the cell below
            f_moist = 1.0
            if moist
                ∇_dry = ∇_ad
                lift, x_vap, pure, dens = _parcel!(x_trap, atmos, vaps, dry, i, ∇_dry)
                tmp_par, f_moist, δ, δ_min, stop = lift(0.0)
                # Keep ∇_ad if nothing condensed, without the round-off of log(exp(∇))
                if (f_moist > 1.0) || (stop > 0.0)
                    ∇_ad = log(atmos.tmp[i]/tmp_par) / log(atmos.p[i]/atmos.p[i-1])
                end
            end

            # Calculate lapse rate deviation from stability
            if atmos.mlt_criterion == 's'
                # Schwarzschild
                staby = ∇_pr - ∇_ad
            else
                # Ledoux is the only other option, for now
                ∇_μ = log(atmos.layer_μ[i-1]/atmos.layer_μ[i]) / log(atmos.p[i-1]/atmos.p[i])
                staby = ∇_pr - ∇_ad - ∇_μ
            end

            # Saturated gas with heavy vapour that is less steep than the moist gradient
            if (δ_min < 0.0) && (staby < 0.0)
                wet = [get_Psat(v, atmos.tmp[i-1]) <= x*atmos.p[i-1]*(1 + 1e-9) for (v, x) in zip(vaps, x_vap)]
                atmos.num_heavy += any(wet) && !(pure && all(wet)) &&
                            (expansion(vaps, wet, x_vap, dens, atmos.tmp[i-1], atmos.p[i-1]) < 0.0)
            end

            # Check instability
            if (staby > 0) && (δ_min <= 0.0) && (atmos.mlt_kstop == 0.0)
                atmos.mask_stop[i] = true
            elseif staby > 0

                # Calculate the mixing length
                if !atmos.mlt_asymptotic
                    # Fixed
                    atmos.λ_conv[i] = phys.αMLT * Hp
                else
                    # Asymptotic
                    hgt = atmos.rl[i] - atmos.rp # height above the ground
                    atmos.λ_conv[i] = phys.k_vk * hgt / (1 + phys.k_vk * hgt/(phys.αMLT*Hp))
                end

                # Heavy vapour stops convection on a part of the way, which mixing has to cross
                if δ_min < 0.0
                    conv = 0.5*rho*c_p*atmos.tmpl[i] * sqrt(atmos.gl[i]/Hp) * atmos.λ_conv[i]^2/Hp
                    mix  = atmos.mlt_kstop * atmos.gl[i]
                    heat = mix*rho*f_moist*staby/∇_dry
                    # The Jacobian changes 1 cell at a time, which leaves most edges as they were.
                    #    The gas data are not among the inputs: they are fixed after `allocate!`.
                    inputs = vcat(atmos.tmp[i-1:i], atmos.p[i-1:i], ∇_dry, conv, mix, heat, x_vap,
                                    [atmos.gas_cvmr[g][i] for g in dry])
                    if inputs != atmos.stop_mem[i][1]
                        atmos.stop_mem[i] = (inputs, stopped_flux(lift, atmos.tmp[i-1], log(atmos.p[i]/atmos.p[i-1]),
                                                                    conv, mix, heat))
                    end
                    atmos.flux_cdry[i] = atmos.stop_mem[i][2]
                    atmos.Kzz[i] = atmos.mlt_kstop
                    atmos.mask_stop[i] = true
                    continue
                end
                atmos.mask_c[i] = true

                # Characteristic velocity (from Brunt-Vasalla frequency of parcel)
                #    If heavy vapour stops all heat transport, it must fade out towards that
                δ = clamp(atmos.mlt_kstop > 0.0 ? δ : δ_min, 0.0, 1.0)
                atmos.w_conv[i] = atmos.λ_conv[i] * sqrt(atmos.gl[i]/Hp * staby * δ)

                # Convective flux
                atmos.flux_cdry[i] = 0.5*rho*c_p*f_moist*atmos.w_conv[i] * atmos.tmpl[i] * (atmos.λ_conv[i]/Hp) * staby

                # Kzz calculation
                if atmos.Kzz_type == 1
                    # Constant value
                    atmos.Kzz[i] = atmos.Kzz_kbreak
                elseif atmos.Kzz_type == 2
                    # Simple scaling
                    atmos.Kzz[i] = atmos.λ_conv[i] * atmos.w_conv[i]
                elseif atmos.Kzz_type == 3
                    # Eq16 from Charnay+15, with the flux of dry heat
                    atmos.Kzz[i] = (Hp/3.0) * (atmos.λ_conv[i]/Hp)^(4.0/3.0) * (phys.R_gas*atmos.flux_cdry[i]/f_moist/(mu*rho*c_p))^(1.0/3.0)
                else
                    @warn "Invalid Kzz_type parameter: $(atmos.Kzz_type)"
                    return false
                end
            end
        end

        # Set surface quantities
        atmos.w_conv[end]    = 0.0
        atmos.λ_conv[end]    = 0.0
        atmos.flux_cdry[end] = 0.0

        return true
    end # end of mlt

    # Warn if two vapours are saturated in the cell below a stopped edge and both keep a mole fraction of
    #    `VAPOUR_WARN_VMR` after the rain. A gas that gets saturated on the way up does not count.
    function _warn_multiple_vapours(atmos::atmosphere.Atmos_t)
        any(atmos.mask_stop) || return nothing
        names = atmos.condensates
        x_trap = [atmos.gas_cvmr[c][end] for c in names]
        edges::Int64 = 0; top::String = ""
        for i in range(start=atmos.nlev_c, step=-1, stop=2)
            x_sat = [get_Psat(atmos.gas_dat[c], atmos.tmp[i]) / atmos.p[i] for c in names]
            x_trap .= atmos.coldtrap ? min.(x_trap, x_sat) : x_sat
            atmos.mask_stop[i] || continue

            x_old = [atmos.gas_cvmr[c][i] for c in names]
            x_dry = sum(atmos.gas_cvmr[g][i] for g in atmos.gas_names if !(g in names); init=0.0)
            x_vap = rain_out(x_old, x_trap, x_dry)              # as in `_parcel!`
            x_dry = x_dry > 0.0 ? 1.0 - sum(x_vap) : 0.0

            # The rain of one gas can bring the next one to saturation
            x_old .= x_vap
            for _ in names
                x_old[x_vap .>= x_sat .* (1 - 1e-9)] .= Inf     # stays at saturation
                x_vap = rain_out(x_old, x_sat, x_dry)
            end
            total = x_dry > 0.0 ? 1.0 : sum(x_vap)              # vapours alone share the pressure
            wet = isinf.(x_old) .& (x_vap .>= VAPOUR_WARN_VMR * total)
            if count(wet) >= 2
                edges += 1
                top = @sprintf("%s in the cell at %.4e Pa", join(names[wet], ", "), atmos.p[i])
            end
        end
        if edges > 0
            @warn "$edges stopped edge$(edges == 1 ? "" : "s") with two or more saturated vapours above " *
                    "a mole fraction of $VAPOUR_WARN_VMR, at the highest $top. The convective flux can be inaccurate there."
        end
        return nothing
    end

    # Parcel that rises from cell i: its path as a function of `load` (see `moist.lift_parcel`), its
    #    mole fractions of `vaps`, if it has no other gas, and its density. Updates the cold trap `x_trap`.
    #    The other gases share the rest as in `chemistry.normalise_vmrs!`, also above saturation.
    function _parcel!(x_trap::Vector{Float64}, atmos::atmosphere.Atmos_t, vaps::Vector,
                        dry::Vector{String}, i::Int64, ∇_dry::Float64)
        x_sat = [get_Psat(v, atmos.tmp[i]) / atmos.p[i] for v in vaps]
        x_trap .= atmos.coldtrap ? min.(x_trap, x_sat) : x_sat
        x_old = [atmos.gas_cvmr[c][i] for c in atmos.condensates]
        x_dry = sum(atmos.gas_cvmr[g][i] for g in dry; init=0.0)
        x_vap = rain_out(x_old, x_trap, x_dry)
        pure = x_dry <= 0.0
        rho = isfinite(atmos.mlt_kstop) ? _density(atmos, dry, i) : nothing
        lift(load) = lift_parcel(vaps, pure, x_vap, ∇_dry, atmos.tmp[i], atmos.p[i], atmos.p[i-1];
                                    rho=rho, load=load)
        return lift, x_vap, pure, rho
    end

    # Density of the gas in cell i as a function of the mole fractions `x` of `condensates`, of
    #    temperature and of pressure. The gases in `dry` keep their proportions. Below the first
    #    temperature of a density table, the density varies with temperature like that of ideal gas.
    function _density(atmos::atmosphere.Atmos_t, dry::Vector{String}, i::Int64)::Function
        gases = [atmos.gas_dat[g] for g in vcat(atmos.condensates, dry)]
        mmws  = [g.mmw for g in gases]
        parts = [atmos.gas_cvmr[g][i] for g in dry]
        parts ./= max(sum(parts), 1e-99)
        t_min = maximum(isequal(g.eos, EOS_IDEAL) ? 0.0 : first(g.eos_T) for g in gases)
        return function (x, t, p)
            vmr = vcat(x, (1.0 - sum(x)) .* parts)
            t_in = max(t, t_min)
            return calc_rho_mix(gases, vmr, t_in, p, sum(vmr .* mmws)) * t_in/t
        end
    end

    """
    **Fill Kzz values for remaining regions of profile.**

    This function is called after the convective fluxes have been calculated.
    The Kzz value in the convective regions are already calculated in the MLT scheme.

    This function calculates Kzz in the non-convective regions, by extending
    the Kzz values from the convective region through various parameters.

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.

    Returns:
    - `Bool`                function executed successfully
    """
    function fill_Kzz!(atmos::atmosphere.Atmos_t)::Bool

        # Temporary value
        Kzz_min::Float64  = atmos.Kzz_floor

        # Near-zero value
        Kzz_eps::Float64 = 1.0e-20

        # Mixing in the layers where heavy vapour stops convection does not extend beyond them
        atmos.Kzz[atmos.mask_stop] .= 0.0

        # Find reference index for extension of Kzz, starting from convective regions
        i_Kzz_top::Int64 = atmos.nlev_l # default
        i_Kzz_bot::Int64 = atmos.nlev_l # default
        if any(atmos.Kzz .> Kzz_eps)
            # set to top of convective region
            i_Kzz_top = findfirst(x -> x > Kzz_eps, atmos.Kzz)
            # set to bottom of convective region
            i_Kzz_bot = findlast(x -> x > Kzz_eps, atmos.Kzz)
            # get minimum value, for filling intermediate zones
            Kzz_min = max(minimum(atmos.Kzz[atmos.Kzz .> Kzz_eps]), Kzz_min)
        else
            # otherwise, set to reference pressure
            i_Kzz_top = findmin(abs.(atmos.pl .- atmos.Kzz_pbreak))[2]
            i_Kzz_bot = i_Kzz_top
            atmos.Kzz[i_Kzz_top] = atmos.Kzz_kbreak
        end

        # Set zero-regions to minimum finite value
        # This covers the scenarios where multiple detatched convective regions exist
        atmos.Kzz[atmos.Kzz .<= Kzz_eps] .= Kzz_min

        # In regions above reference point, extend with power-law scaling.
        #   See equation 28 in Tsai+2020
        #       https://iopscience.iop.org/article/10.3847/1538-4357/ac29bc/pdf
        #   See also Charnay+15, Moses+16
        atmos.Kzz[1:i_Kzz_top] .= atmos.Kzz[i_Kzz_top] .* (  atmos.pl[1:i_Kzz_top] ./ atmos.pl[i_Kzz_top]) .^ atmos.Kzz_power

        # Extend Kzz downwards with constant value
        atmos.Kzz[i_Kzz_bot:end] .= atmos.Kzz[i_Kzz_bot]
        atmos.Kzz[atmos.mask_stop] .= max(atmos.mlt_kstop, atmos.Kzz_floor)

        return true
    end

    export convection!, fill_Kzz!

end
