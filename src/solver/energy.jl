# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0

"""
**Core solver and helper functions for radiative-convective-chemical equilibrium.**
"""
module solve_energy

    using Printf
    using LoggingExtras
    using Statistics: median, mean
    using LinearAlgebra

    import ..consts: BIGFLOAT
    import ..atmosphere
    import ..diagnostics
    import ..energy
    import ..plotting
    import ..chemistry
    import ..ocean
    import ..golden: gs_search
    import ..linesearch: armijo, nonmonotone_ref, broyden_update!, norm_slope

    # Status codes for solver
    @enum STATUSCODE begin
        CODE_SUC = 0  # success
        CODE_ITE = 1  # max iters
        CODE_SIN = 2  # singular jacobian
        CODE_TIM = 3  # max time
        CODE_NAN = 4  # NaN values returned from objective
        CODE_CFG = 5  # configuration
        CODE_OBJ = 6  # objective function did not succeed
        CODE_STP = 7  # last step not ok
        CODE_HYD = 8  # hydrostatic integration

        CODE_99  = 99 # default code (failure)
    end

    # Width of the finite differences for the flux of moist convection [relative, K]. The gradient
    # of a condensing column exceeds the moist one by 3e-5 to 3e-4 only.
    const FD_MOIST_REL::Float64 = 1e-7
    const FD_MOIST_ABS::Float64 = 1e-8

    # Largest damping of the Newton step [W m-2 K-1], the response of a black body at 76 K. This is
    # far below the response of the hot levels which carry the flux, so it hardly slows them.
    const DAMP_MAX::Float64 = 0.1


    """
    **Update the atmosphere cell-center temperatures from a solver solution-array guess.**

    This is a helper function which takes a solution array `x` and updates the
    atmosphere's cell-center temperatures. It also updates other quantities being solved
    for, such as the surface brightness temperature, as appropriate.

    Arguments:
    - `atmos::Atmos_t`                  the atmosphere struct instance to be modified.
    - `x::Array{Float64,1}`             solution-array guess
    - `sol_type::Int64`                 solution type (1, 2, 3, 4)
    """
    function _set_tmps!(atmos::atmosphere.Atmos_t, x::Array{Float64,1}, sol_type::Int64)
        # Read new guess
        clamp!(x, atmos.tmp_floor+1.0, atmos.tmp_ceiling-1.0)
        for i in 1:atmos.nlev_c
            atmos.tmp[i] = x[i]
        end

        # Interpolate temperature to cell-edge values
        atmosphere.set_tmpl_from_tmp!(atmos)

        if (sol_type >= 2)  # states 2,3,4
            atmos.tmp_surf = x[end]  # Surface brightness temperature
        end

        return nothing
    end # end _set_tmps!

    """
    **Forward model. Evaluates fluxes, residuals, and the objective function.**

    This is the 'forward model' that the solver is iteratively calling. It takes a
    solution-array guess `x`, updates the atmosphere's properties, to calculate energy
    fluxes. These provide residuals which are used to evaluate the objective function.
    This is used to construct a Jacobian matrix for the solver, and to evaluate
    convergence of the solution.

    Arguments:
    - `atmos::Atmos_t`                  the atmosphere struct instance to be used/modified.
    - `x::Array{Float64,1}`             solution-array guess.
    - `resid::Array{Float64,1}`         residual array to be filled in-place.
    - `sol_type::Int64`                 solution type (1, 2, 3, 4)
    - `oceans::Bool`                    check surface saturation (ocean formation)
    - `chem::Bool`                      include eqm thermochemistry when solving for RCE?
    - `rainout::Bool`                   allow rainout (phase change impacts mixing ratios)
    - `latent::Bool`                    include latent heat release / absorption
    - `convect::Bool`                   include convection
    - `sens_heat::Bool`                 include sensible heating at the surface
    - `conduct::Bool`                   include conductive transport within the atmosphere
    - `deep::Bool`                      include deep heat production (e.g. from dynamics)
    - `easy_sf::Float64`                convective & phase change flux scale factor
    - `step_ok::Ref{Bool}`              whether the flux calculation succeeded
    - `code::Ref{STATUSCODE}`           set to `CODE_NAN` if residual array is non-finite

    Optional arguments:
    - `compose::Bool`                   recalculate composition in this call?

    Returns:
    - `Bool`                            success? false if the residual array is not finite
    """
    function _fev!(atmos::atmosphere.Atmos_t, x::Array{Float64,1}, resid::Array{Float64,1},
                    sol_type::Int64,
                    oceans::Bool, chem::Bool, rainout::Bool,
                    latent::Bool, convect::Bool, sens_heat::Bool, conduct::Bool, deep::Bool,
                    easy_sf::Float64,
                    step_ok::Ref{Bool}, code::Ref{STATUSCODE};
                    compose::Bool=false)::Bool

        # Reset masks
        fill!(atmos.mask_c, false)
        fill!(atmos.mask_l, false)

        # Set new temperatures
        _set_tmps!(atmos, x, sol_type)

        # New layer properties
        atmosphere.calc_layer_props!(atmos)

        # Do chemistry?
        compose_here = compose && (oceans || chem || rainout)
        if compose_here
            chemistry.calc_composition!(atmos, oceans, chem, rainout)
        end

        # Set cloud profiles from condensation of H2O
        atmosphere.set_cloud!(atmos; from_yield=true, mmr_sf=easy_sf)

        # Set aerosol profiles at levels where condensation occurs
        atmosphere.set_aerosols!(atmos; mmr_sf=easy_sf)

        # Calculate fluxes
        step_ok[] &= energy.calc_fluxes!(atmos, radiative=true,
                            latent_heat=latent, convective=convect, sens_heat=sens_heat,
                            conductive=conduct, deep=deep,
                            convect_sf=easy_sf, latent_sf=easy_sf)

        # Calculate residuals subject to the solution type
        if (sol_type == 1)
            # Zero loss with constant tmp_surf
            @. resid = atmos.flux_dif

        elseif (sol_type == 2)
            # Zero loss
            resid[1:end-1] .= atmos.flux_dif[1:end]
            # Conductive boundary layer
            resid[end] = atmos.flux_tot[end] - energy.skin_flux(atmos)

        elseif (sol_type == 3)

            # Energy balance for each layer:
            # At equilibrium, heating deposited in a layer equals net flux divergence.
            # flux_dif = flux_tot[i+1] - flux_tot[i] (positive = cooling)
            resid[1:end-1] .= atmos.flux_dif[1:end]

            # TOA boundary: total upward flux = internal + deep heating from below
            # flux_deep[end] is the total heating flux entering from below the domain
            resid[end] = atmos.flux_tot[end] - atmos.flux_int
        elseif (sol_type == 4)
            # Same energy balance as sol_type=3
            resid[1:end-1] .= atmos.flux_dif[1:end]
            # OLR is equal to target_olr
            resid[end] = atmos.target_olr - atmos.flux_u_lw[1]

        end

        # Check that residuals are real numbers
        if !all(isfinite, resid)
            @warn "Residual array contains NaNs and/or Infs"
            @warn "resid: $resid"
            @warn "flux_n: $(atmos.flux_n)"
            code[] = CODE_NAN
            return false
        end

        return true
    end  # end _fev!

    """
    **Difference of the convective flux across each layer at the solution array `x`** [W m-2]

    This is the convective part of the residuals of `_fev!`: no convective flux enters the ground.
    """
    function _convective_dif!(atmos::atmosphere.Atmos_t, x::Array{Float64,1}, sol_type::Int64,
                                easy_sf::Float64, step_ok::Ref{Bool})::Array{Float64,1}
        _set_tmps!(atmos, x, sol_type)
        atmosphere.calc_layer_props!(atmos)
        step_ok[] &= energy.convection!(atmos)
        return easy_sf .* diff(atmos.flux_cdry)
    end

    """
    **Add a damping `h` [W m-2 K-1] to the diagonal of a Jacobian matrix, in place.**

    This is an implicit time step in which every level stores heat, so a level which is too thin
    to change any flux keeps its temperature, where round-off sets the bare Newton step for it. The
    solver takes `h` of at most `DAMP_MAX`, and lets it fall with the residuals, so the last steps
    are close to Newton steps: pseudo-transient continuation, Kelley et al. (2008,
    doi:10.1137/07069866X), eqs. 1.4 and 1.5.

    The residual of a cell falls when that cell warms, so `h` is subtracted there. The residual
    of the surface (row `nlev_c+1`) rises, except when a target OLR is solved for (`sol_type=4`).
    """
    function _damp_diagonal!(jac::Array{Float64,2}, h::Float64, nlev_c::Int64, sol_type::Int64)
        for i in axes(jac, 1)
            jac[i,i] += (i > nlev_c && sol_type != 4) ? h : -h
        end
        return nothing
    end

    """
    **Calculate the Jacobian and residuals at `x` using a finite-difference scheme.**

    Internally allocates its own scratch arrays rather than requiring the caller's
    preallocated buffers.

    Arguments:
    - `atmos::Atmos_t`                  the atmosphere struct instance to be used/modified.
    - `x::Array{Float64,1}`             solution-array guess at which to evaluate the Jacobian.
    - `jacob::Array{Float64,2}`         Jacobian matrix to be filled in-place.
    - `resid::Array{Float64,1}`         residual array to be filled in-place (at `x`).
    - `central::Bool`                   use a central (vs forward) finite-difference scheme?
    - `order::Int64`                    finite-difference order (2 or 4).
    - `which::Array{Bool,1}`            mask of which columns of the Jacobian to update.
    - `sol_type, oceans, chem, rainout, latent, convect, sens_heat, conduct, deep, easy_sf`:
                                         passed straight through to `_fev!` (see its docstring).
    - `tmp_pad::Float64`                padding around hard limits on temperature floor & ceiling
    - `step_ok::Ref{Bool}`              passed straight through to `_fev!`
    - `code::Ref{STATUSCODE}`           passed straight through to `_fev!`
    - `fd_rel::Float64`                 finite difference: relative width (dx/x) of the difference (rtol)
    - `fd_abs::Float64`                 finite difference: absolute width (dx) of the difference (atol)
    - `compose_jac::Bool`               recalculate composition when evaluating residuals at `x`?

    Returns:
    - `Bool`                            false if any underlying `_fev!` call failed, true otherwise
    """
    function _calc_jac_res!(atmos::atmosphere.Atmos_t,
                                x::Array{Float64, 1}, jacob::Array{Float64, 2},
                                resid::Array{Float64 ,1}, central::Bool, order::Int64,
                                which::Array{Bool,1},
                                sol_type::Int64,
                                oceans::Bool, chem::Bool, rainout::Bool,
                                latent::Bool, convect::Bool, sens_heat::Bool, conduct::Bool,
                                deep::Bool, easy_sf::Float64, tmp_pad::Float64,
                                step_ok::Ref{Bool}, code::Ref{STATUSCODE},
                                fd_rel::Float64, fd_abs::Float64, compose_jac::Bool)::Bool

        arr_len::Int64 = length(x)

        #     finite difference scratch arrays (see docstring for why these are
        #     allocated here rather than threaded through as arguments)
        x_s::Array{Float64,1}    = zeros(Float64, arr_len)  # Perturbed row, for jacobian
        rf1::Array{Float64,1}    = zeros(Float64, arr_len)  # Forward difference  (+1 dx)
        rb1::Array{Float64,1}    = zeros(Float64, arr_len)  # Backward difference (-1 dx)
        rf2::Array{Float64,1}    = zeros(Float64, arr_len)  # Forward difference  (+2 dx)
        rb2::Array{Float64,1}    = zeros(Float64, arr_len)  # Backward difference (-2 dx)
        fd_s::Float64            = 0.0                      # Row perturbation amount

        ok::Bool = true

        # Moist convection is differentiated on its own, with narrow differences
        split::Bool = atmos.mlt_moist && convect

        # Evalulate residuals at x
        ok = ok && _fev!(atmos, x, resid, sol_type, oceans, chem, rainout,
                            latent, convect, sens_heat, conduct, deep, easy_sf,
                            step_ok, code, compose=compose_jac)
        r_base = copy(resid)    # residuals without the flux that is differentiated on its own
        layers = 1:atmos.nlev_c
        split && (r_base[layers] .-= diff(atmos.flux_cdry))

        # For each level...
        for i in 1:arr_len

            # Should this column be updated?
            if !which[i]
                continue
            end

            # Reset temperature at all levels
            @. x_s = x

            # Reset residuals
            fill!(rf1, 0.0)
            fill!(rb1, 0.0)
            fill!(rf2, 0.0)
            fill!(rb2, 0.0)

            # Calculate perturbation at this level
            #    - must be less than tmp_pad/2
            fd_s = min(x[i] * fd_rel + fd_abs, tmp_pad/2)

            # Forward part (1 step)
            x_s[i] = x[i] + fd_s
            ok = ok && _fev!(atmos, x_s, rf1, sol_type, oceans, chem, rainout,
                                latent, convect && !split, sens_heat, conduct, deep, easy_sf,
                                step_ok, code)

            # Forward part (2 step)
            if order == 4
                x_s[i] = x[i] + 2.0*fd_s
                ok = ok && _fev!(atmos, x_s, rf2, sol_type, oceans, chem, rainout,
                                    latent, convect && !split, sens_heat, conduct, deep, easy_sf,
                                    step_ok, code)
            end

            # Backward part
            if central
                # (1 step)
                x_s[i] = x[i] - fd_s
                ok = ok && _fev!(atmos, x_s, rb1, sol_type, oceans, chem, rainout,
                                    latent, convect && !split, sens_heat, conduct, deep, easy_sf,
                                    step_ok, code)

                # (2 step)
                if order == 4
                    x_s[i] = x[i] - 2.0*fd_s
                    ok = ok && _fev!(atmos, x_s, rb2, sol_type, oceans, chem, rainout,
                                        latent, convect && !split, sens_heat, conduct, deep, easy_sf,
                                        step_ok, code)
                end
            end

            # Set jacobian
            # https://www.dam.brown.edu/people/alcyew/handouts/numdiff.pdf
            # https://en.wikipedia.org/wiki/Finite_difference_coefficient
            if central
                if order == 4
                    # 4th order central difference
                    @. jacob[:,i] = (-rf2 + 8.0*rf1 - 8.0*rb1 + rb2)/(12.0*fd_s)
                else
                    # 2nd order central difference
                    @. jacob[:,i] = (rf1 - rb1)/(2.0*fd_s)
                end
            else
                if order == 4
                    # 4th order forward difference
                    @. jacob[:,i] = (-rf2 + 4.0*rf1 - 3.0*r_base)/(2.0*fd_s)
                else
                    # 2nd order forward difference
                    @. jacob[:,i] = (rf1 - r_base)/fd_s
                end
            end # end central/forward

            # Add the derivative of the convective flux
            if split
                fd_s = x[i] * FD_MOIST_REL + FD_MOIST_ABS
                dif = map((fd_s, -fd_s)) do dx
                    x_s[i] = x[i] + dx
                    _convective_dif!(atmos, x_s, sol_type, easy_sf, step_ok)
                end
                jacob[layers,i] .+= (dif[1] .- dif[2]) ./ (2.0*fd_s)
            end
        end # end levels

        return ok
    end # end _calc_jac_res!

    """
    **Check whether a Jacobian matrix is singular.**

    The matrix is singular if its LU factorisation (with partial pivoting) encounters an
    exactly zero pivot, or if it contains non-finite elements. The determinant is not used
    for this test, since the product of many pivots can underflow (or overflow) even when
    the matrix is well-conditioned, as happens with hundreds of model levels.

    Arguments:
    - `a::Array{Float64,2}`     square matrix

    Returns:
    - `Bool`                    true if the matrix is singular
    """
    function _is_singular(a::Array{Float64,2})::Bool
        if !all(isfinite, a)
            return true
        end
        return !issuccess(lu(a; check=false))
    end

    """
    **Solve for a Levenberg-Marquardt step.**

    Solves `(bᵀb + λ D) dx = -bᵀr` for `dx`, where `D` is the diagonal matrix with entries
    `d`. As λ tends to zero this is the Gauss-Newton step, and as λ increases the step
    shrinks and turns towards the scaled steepest-descent direction `-D⁻¹ bᵀr / λ`.

    Arguments:
    - `dx::Array{Float64,1}`    step, overwritten with the solution
    - `btb::Array{Float64,2}`   the matrix bᵀb
    - `btr::Array{Float64,1}`   the vector bᵀr
    - `lml::Float64`            damping parameter λ (non-negative)
    - `d::Array{Float64,1}`     diagonal scaling (positive), normally the diagonal of bᵀb
    - `fac::Array{Float64,2}`   scratch matrix, overwritten

    Returns:
    - `nothing`
    """
    function _lm_step!(dx::Array{Float64,1}, btb::Array{Float64,2}, btr::Array{Float64,1},
                        lml::Float64, d::Array{Float64,1}, fac::Array{Float64,2})
        copyto!(fac, btb)
        for i in eachindex(d)
            fac[i,i] += lml * d[i]
        end
        @. dx = -btr
        ldiv!(lu!(fac), dx)
        return nothing
    end

    """
    **Classify a solver STATUSCODE into a final log message and required actions.**

    Arguments:
    - `code::STATUSCODE`      the solver's final status code.
    - `step::Int64`           number of steps taken (only used in the success message).

    Returns:
    - `is_converged::Bool`    true only for CODE_SUC.
    - `level::Symbol`         level the message should be logged at.
    - `message::String`       human-readable description of the outcome.
    - `should_plot::Bool`     whether solve_energy! should call plot_step() for this code.
    """
    function _classify_status(code::STATUSCODE, step::Int64)::Tuple{Bool,Symbol,String,Bool}
        if code == CODE_SUC
            return (true, :info, "    success in $step steps", false)
        elseif code == CODE_ITE
            return (false, :warn, "    failure (maximum iterations)", true)
        elseif code == CODE_SIN
            return (false, :warn, "    failure (singular jacobian)", true)
        elseif code == CODE_TIM
            return (false, :warn, "    failure (maximum time)", false)
        elseif code == CODE_NAN
            return (false, :warn, "    failure (NaN values)", true)
        elseif code == CODE_CFG
            return (false, :warn, "    failure (configuration)", false)
        elseif code == CODE_OBJ
            return (false, :warn, "    failure (objective function)", true)
        elseif code == CODE_STP
            return (false, :warn, "    failure (other; last step not ok)", true)
        else
            return (false, :warn, "    failure (other)", true)
        end
    end # end _classify_status

    """
    **Solve for radiative-convective-chemical equilibrium by energy conservation.**

    Solves the non-linear system of equations defined by the flux field
    divergence, minimising flux loss across a cell by iterating the temperature
    profile.

    Arguments:
    - `atmos::Atmos_t`                  the atmosphere struct instance to be used.

    Optional physics arguments:
    - `sol_type::Int64`                 solution type, 1: tmp_surf | 2: skin | 3: flux_int | 4: tgt_olr
    - `chem::Bool`                      include eqm thermochemistry when solving for RCE?
    - `convect::Bool`                   include convection
    - `sens_heat::Bool`                 include sensible heating at the surface
    - `conduct::Bool`                   include conductive heat transport within the atmosphere
    - `latent::Bool`                    include latent heat exchange (condensation/evaporation)
    - `deep::Bool`                      include deep heat production (e.g. from dynamics)
    - `rainout::Bool`                   allow rainout (phase change impacts mixing ratios, not just energy fluxes)
    - `oceans::Bool`                    check surface saturation (ocean formation)

    Optional solver arguments:
    - `dx_min::Float64`                 minimum step size [K]
    - `dx_max::Float64`                 maximum step size [K]
    - `dx_clip::Bool`                   apply `dx_max` to each level on its own? Otherwise scale the whole step
    - `dx_damp::Float64`                damping of the Newton step [K]. A level whose heat balance depends on no temperature then gets a step of at most `dx_damp` while the largest residual is at most `dx_damp*DAMP_MAX`, and of its residual over `DAMP_MAX` while it is larger (0: none; only method 1)
    - `tmp_pad::Float64`                padding around hard limits on temperature floor & ceiling values
    - `max_steps::Int64`                maximum number of solver steps
    - `max_runtime::Float64`            maximum runtime in wall-clock seconds
    - `fdc::Bool`                       finite difference: central difference? otherwise use forward difference
    - `fdo::Int64`                      finite difference: scheme order (2nd or 4th)
    - `method::Int64`                   numerical method (1: Newton-Raphson, 2: Gauss-Newton, 3: Levenberg-Marquardt)
    - `easy_start::Bool`                improve convergence reliability; introduce convection and latent heat gradually
    - `grey_start::Bool`                improve convergence reliability; obtain double-grey solution first
    - `ls_method::Int64`                linesearch algorithm (0: None, 1: golden, 2: backtracking, 3: non-monotone Armijo)
    - `broyden::Bool`                   update the Jacobian with Broyden's method, instead of finite-differencing it at every step?
    - `conv_type::Int64`                convergence type (1: cost function, 2: median residual, 3: mean residual)
    - `detect_plateau::Bool`            assist solver when it is stuck in a region of small dF/dT
    - `perturb_all::Bool`               always recalculate entire Jacobian matrix? Otherwise updates columns only as required
    - `modplot::Int64`                  iteration frequency at which to make plots
    - `save_frames::Bool`               save plotting frames?
    - `modprint::Int64`                 iteration frequency at which to print info
    - `conv_atol::Float64`              convergence: absolute tolerance on per-level flux deviation [W m-2]
    - `conv_rtol::Float64`              convergence: relative tolerance on per-level flux deviation [dimensionless]
    - `cost_exponent::Float64`          convergence: p-norm order defining the cost function minimised by the solver
    - `compose_jac::Bool`               finite difference: recalculate chemistry/condensation on every Jacobian evaluation?
    - `compose_ls::Bool`                finite difference: recalculate chemistry/condensation on every linesearch step?
    - `perturb_trig::Float64`           finite difference: require full Jacobian update when cost*perturb_trig satisfies convergence
    - `perturb_crit::Float64`           finite difference: require Jacobian update at level i when residual_i > perturb_crit
    - `perturb_mod::Int64`              finite difference: always do a full Jacobian update at least this frequently [steps]
    - `fd_rel::Float64`                 finite difference: relative width (dx/x) of the perturbation (rtol)
    - `fd_abs::Float64`                 finite difference: absolute width (dx) of the perturbation (atol)
    - `plateau_n::Int64`                plateau: number of consecutive iterations with small changes in the cost function before a plateau is declared
    - `plateau_s::Float64`              plateau: scale factor applied to x_dif when plateau_i > plateau_n
    - `plateau_r::Float64`              plateau: cost ratio for determining whether to increment plateau_i
    - `ls_tau::Float64`                 linesearch: backtracking downscale size
    - `ls_increase::Float64`            linesearch: threshold for change in the cost function, between steps, for triggering/converging linesearch (large values => do LS more often)
    - `ls_max_steps::Int64`             linesearch: maximum steps undertaken by linesearch routine
    - `ls_min_scale::Float64`           linesearch: minimum step scale allowed by linesearch
    - `ls_max_scale::Float64`           linesearch: maximum step scale allowed by linesearch
    - `ls_memory::Int64`                linesearch: number of previous costs used by the non-monotone Armijo condition (1 => monotone)
    - `broyden_refresh::Int64`          broyden: maximum number of steps between finite-difference Jacobians
    - `easy_incr::Float64`              easystart: factor by which to increase easy_sf at each step
    - `easy_trig::Float64`              easystart: increase easy_sf when cost*easy_trig satisfies convergence
    - `easy_ini::Float64`               easystart: initial value for easy_sf

    Returns:
    - `Bool`                            whether the solver converged successfully
    """
    function solve_energy!(atmos::atmosphere.Atmos_t;
                            sol_type::Int64=1,
                            chem::Bool=false,
                            convect::Bool=true, sens_heat::Bool=true,
                            conduct::Bool=true, latent::Bool=true, deep::Bool=true,
                            rainout::Bool=true, oceans::Bool=true,
                            dx_min::Float64=1e-7, dx_max::Float64=400.0,
                            dx_clip::Bool=false, dx_damp::Float64=0.0,
                            tmp_pad::Float64 = 5.0,
                            max_steps::Int64=400, max_runtime::Float64=900.0,
                            fdc::Bool=true, fdo::Int64=2,
                            method::Int64=1,
                            easy_start::Bool=false, grey_start::Bool=false,
                            ls_method::Int64=1, conv_type::Int64=1,
                            detect_plateau::Bool=true, perturb_all::Bool=true,
                            modplot::Int64=1, save_frames::Bool=true,
                            modprint::Int64=1,
                            conv_atol::Float64=1.0e-1, conv_rtol::Float64=1.0e-3,
                            cost_exponent::Float64=4.0,
                            compose_jac::Bool=false, compose_ls::Bool=false,
                            perturb_trig::Float64=0.1, perturb_crit::Float64=0.1,
                            perturb_mod::Int64=5,
                            fd_rel::Float64=1e-4, fd_abs::Float64=1e-5,
                            plateau_n::Int64=4, plateau_s::Float64=10.0,
                            plateau_r::Float64=0.98,
                            ls_tau::Float64=0.5, ls_increase::Float64=0.7,
                            ls_max_steps::Int64=12,
                            ls_min_scale::Float64=1.0e-5, ls_max_scale::Float64=0.99,
                            ls_memory::Int64=5,
                            broyden::Bool=false, broyden_refresh::Int64=10,
                            easy_incr::Float64=2.0, easy_trig::Float64=0.1,
                            easy_ini::Float64=3e-4,
                            )::Bool

        # --------------------
        # Prepare to run the solver
        # --------------------
        @debug "Reticulating splines..."

        # Validate sol_type
        if (sol_type < 1) || (sol_type > 4)
            @warn "Invalid solution type ($sol_type)."
            return false
        end

        # Validate finite difference fdo option
        if !(fdo in [2,4])
            @warn "Invalid finite-difference order ($fdo). Must be 2 or 4."
            return false
        end

        # Validate numerical method
        if !(method in [1,2,3])
            @warn "Invalid solver method ($method). Must be 1, 2, or 3."
            return false
        end

        # Validate non-monotone linesearch memory and Broyden refresh interval
        if ls_memory < 1
            @warn "Invalid linesearch memory ($ls_memory). Must be at least 1."
            return false
        end
        if broyden_refresh < 0
            @warn "Invalid Broyden refresh interval ($broyden_refresh). Must be non-negative."
            return false
        end

        # Validate finite-difference width, which must be finite and larger than round-off
        if !(fd_rel >= 0 && fd_abs >= 0 && 1e-12 < fd_rel + fd_abs < Inf)
            @warn "Invalid finite-difference width ($fd_rel, $fd_abs). Must be larger than 1e-12"
            return false
        end

        # Validate damping of the step
        if !(0 <= dx_damp < Inf) || (dx_damp > 0 && method != 1)
            @warn "Invalid damping of the step ($dx_damp). Must be positive or zero, with method 1"
            return false
        end

        # Validate if transparent
        if atmos.transparent
            @warn "Atmosphere is configured to be transparent."
            @warn "    Cannot use `solve_energy`. Use `solve_transparent` instead."
            return false
        end

        # Validate options for rainout (required for latent heat)
        if latent && !rainout
            @warn "Must enable rainout if also including latent heating"
            return false
        end

        # Validate options for moist convection (which must not count latent heat twice)
        if atmos.mlt_moist && convect && (latent || !rainout)
            @warn "Moist convection requires rainout, and must not be used with `latent`"
            return false
        end

        # Warn user about frequency of composition calculations...
        if compose_jac && (rainout || chem || oceans)
            @warn "Expect slow forward-model evaluations"
            @warn "    compose_jac=$compose_jac"
        end

        # Start timer
        wct_start::Float64 = time()

        # Plot paths
        path_plt::String = joinpath(atmos.OUT_DIR,"solver.png")
        if save_frames && !isdir(atmos.FRAMES_DIR)
            @warn "Frames directory does not exist at $(atmos.FRAMES_DIR)"
            save_frames = false
        end

        # Dimensionality
        arr_len::Int64 = atmos.nlev_c
        if sol_type in [2,3,4]  # states 2,3,4 also solve for tmp_surf
            arr_len += 1
        end


        # --------------------
        # Execution variables
        # --------------------
        #    grey_start
        rt_default::atmosphere.RTSCHEME = atmos.rt_scheme  # record default selection for RT scheme
        if grey_start
            @debug "Starting with double-grey RT scheme"
            atmos.rt_scheme = atmosphere.RT_GREYGAS
        end

        #     jacobian matrix
        b::Array{Float64,2}      = zeros(Float64, (arr_len, arr_len))   # Approximate jacobian (i)
        b_fac::Array{Float64,2}  = zeros(Float64, (arr_len, arr_len))   # Scratch copy of b, factorised in-place (b itself must survive for plotting)
        btb::Array{Float64,2}    = zeros(Float64, (arr_len, arr_len))   # Scratch for b'*b (methods 2-3)
        btr::Array{Float64,1}    = zeros(Float64, arr_len)              # Scratch for b'*r_cur (methods 2-3), and solver RHS/solution

        #    solution vectors
        x_cur::Array{Float64,1}  = zeros(Float64, arr_len)              # Current best solution (i)
        x_old::Array{Float64,1}  = zeros(Float64, arr_len)              # Previous best solution (i-1)
        x_dif::Array{Float64,1}  = zeros(Float64, arr_len)              # Change in x (i-1 to i)

        #    residual vectors
        r_cur::Array{Float64,1}  = zeros(Float64, arr_len)              # Residuals (i)
        r_old::Array{Float64,1}  = zeros(Float64, arr_len)              # Residuals (i-1)
        r_tst::Array{Float64,1}  = zeros(Float64, arr_len)              # Test for rejection residuals
        r_base::Array{Float64,1} = zeros(Float64, arr_len)              # Residuals at x_old, from the Jacobian stage

        #    other solver variables
        perturb::Array{Bool,1}   = falses(arr_len)      # Mask for levels which should be perturbed
        lml::Float64             = 1.0e-3               # Levenberg-Marquardt lambda parameter
        s_clip::Float64          = 1.0                  # Scale factor applied to step by dx_max
        c_hist::Array{Float64,1} = Float64[]            # Cost history, for non-monotone linesearch
        force_full::Bool         = false                # Broyden: finite-difference the Jacobian at next step?
        jac_age::Int64           = 0                    # Broyden: steps since last finite-difference Jacobian
        rt_prev                  = atmos.rt_scheme      # Broyden: RT scheme used at previous step
        c_cur::Float64           = Inf                  # current cost (i)
        c_old::Float64           = Inf                  # old cost (i-1)
        conv_val::Float64        = Inf                  # quantity used to evaluate convergence
        linesearch::Bool         = Bool(ls_method>0)    # ls enabled?
        ls_alpha::Float64        = 1.0                  # linesearch scale factor
        ls_cost::Float64         = BIGFLOAT             # linesearch cost at ls_alpha
        ls_cful::Float64         = BIGFLOAT             # linesearch cost at full step
        plateau_apply::Bool      = false                # Plateau declared in this iteration?

        #     stability parameters
        easy_start               = Bool(easy_start)     # make copy of variable - don't modify parameter
        easy_sf::Float64         = 0.0                  # Convective & phase change flux scale factor
        fc_wm_default::Bool      = atmos.fastchem_wellmixed # should we aim for well-mixed composition?

        #     tracking
        step::Int64 =             0       # Step number
        code::Ref{STATUSCODE} = Ref(CODE_99) # Status code
        runtime::Float64  =     0.0     # Model runtime [s]
        compose_retcode::Int64 =  0       # Composition calculation return code
        step_ok::Ref{Bool} =    Ref(true)  # Current step was fine
        grey_step::Bool = grey_start    # double-grey RT enabled in this step
        easy_step::Bool =       false   # easy_start sf increased in this step
        plateau_i::Int64 =        0       # Number of iterations for which step was small

        #      statistics
        r_med::Float64 =        9.0     # Median residual
        r_max::Float64 =        9.0     # Maximum residual (sign agnostic)
        c_max::Float64 =        0.0     # Maximum cost (sign agnostic)
        x_med::Float64 =        0.0     # Median solution
        x_max::Float64 =        0.0     # Maximum solution (sign agnostic)
        iworst::Int64 =           0       # Level which is furthest from convergence
        dx_stat::Float64 =      9.0     # Maximum change in solution array
        r_cur_2nm::Float64 =    0.01    # Two-norm of residuals
        r_old_2nm::Float64 =    0.02    # Previous ^

        # Cost function to minimise
        function _cost(_r::Array)::Float64
            return norm(_r,cost_exponent)
        end

        # Plot current state
        function plot_step()

            # Check if arrays are NaN or Inf
            if !all(isfinite, x_cur)
                @warn "Cannot make plot; solution array not finite"
                return
            elseif !all(isfinite, r_cur)
                @warn "Cannot make plot; residual array not finite"
                return
            end

            # Info string
            plt_info::String = ""
            plt_info *= "[$(atmos.name)]   "
            plt_info *= @sprintf("Iter:%d,  ",step)
            plt_info *= @sprintf("Time:%.1fs,  ",runtime)
            plt_info *= @sprintf("Cost:%.2e  ",c_cur)

            # Make subplots (don't save to file)
            plt_pt = plotting.plot_pt(atmos,     "", incl_magma=(sol_type==2))
            plt_fl = plotting.plot_fluxes(atmos, "", incl_eff=(sol_type==3), incl_cdct=conduct, incl_latent=latent)
            plt_mr = plotting.plot_vmr(atmos,    "")
            plt_ra = plotting.plot_radius(atmos, "")
            plt_cld = plotting.plot_cloud(atmos, "")
            plt_jac = plotting.jacobian(b, "", perturb=perturb)

            # Combined plot
            plotting.combined(plt_pt, plt_fl, plt_mr, plt_ra, plt_cld, plt_jac,
                                plt_info, path_plt)

            if save_frames
                cp(path_plt,@sprintf("%s/%04d.png",atmos.FRAMES_DIR,step))
            end
        end


        # ----------------------------------------------------------
        # Setup initial guess
        # ----------------------------------------------------------
            @info @sprintf("    sol_type = %d,     conv_type = %d", sol_type, conv_type)
        if (sol_type == 1)
            @info @sprintf("    tmp_surf = %.2f K", atmos.tmp_surf)
        elseif (sol_type == 2)
            @info @sprintf("    skin_d   = %.1e m, skin_k = %.2f W K-1 m-1",  atmos.skin_d, atmos.skin_k)
        elseif (sol_type == 3)
            @info @sprintf("    flux_int = %.2f W m-2", atmos.flux_int)
        elseif (sol_type == 4)
            @info @sprintf("    tgt_olr  = %.2f W m-2", atmos.target_olr)
        end

        # Allocate initial guess for the x array, as well as a,b arrays
        # Array storage structure:
        #   in the sol_type>=2 cases
        #       1:end-1 => cell centre temperatures
        #       end     => bottom cell edge temperature
        #   sol_type == 1 case
        #       1:end => cell centre temperatures
        x_ini    = zeros(Float64, arr_len)
        for i in 1:atmos.nlev_c
            x_ini[i] = clamp(atmos.tmp[i], atmos.tmp_floor, atmos.tmp_ceiling)
        end
        if (sol_type >= 2)
            x_ini[end] = atmos.tmp[atmos.nlev_c] + 1.0
        end

        # Final setup
        @. x_cur = x_ini
        fill!(r_cur, BIGFLOAT/10.0)     # reset residual arrays
        fill!(r_old, BIGFLOAT/10.0)     # ^
        energy.reset_fluxes!(atmos)     # reset energy fluxes

        # Modulate convection and phase change?
        easy_start = easy_start && (convect || latent || rainout)
        if !easy_start
            easy_sf = 1.0
        else
            atmos.fastchem_wellmixed = true
        end

        # Initial plot
        # if modplot > 0
        #     plot_step()
        # end

        if modprint > 0
            @info @sprintf("    step  |res_med|    cost     flux_OLR   max(x)     max(|dx|)  flags")
        else
            @info "    please wait..."
        end
        info_str::String = ""
        stepflags::String = ""
        while true

            # Reset flags
            #     Cs, Cf     = chemistry model (s)uccess, (f)ailure
            #     Mc,Mr      = Modulate convection: (r)educed this step
            #     Td         = finite differencing type (T) and order (d)
            #     Nr,Gn,Lm   = stepping algorithm
            #     Ls         = linesearch active
            #     X          = e(x)trapolating along plateau region
            info_str  = ""
            stepflags = ""
            step_ok[] = true

            # Check time
            runtime = time()-wct_start
            if runtime > max_runtime
                code[] = CODE_TIM
                break
            end

            # Update step counter
            @debug "        iterate"
            step += 1
            if step > max_steps
                code[] = CODE_ITE
                break
            end
            info_str *= @sprintf("    %4d  ", step)

            # Check status of guess
            if !all(isfinite, x_cur)
                code[] = CODE_NAN
                break
            end
            _set_tmps!(atmos, x_cur, sol_type)

            # Run chemistry and condensation schemes
            if chem || rainout || oceans
                @debug "        composition"
                compose_retcode = chemistry.calc_composition!(atmos, oceans, chem, rainout)
                if compose_retcode == 0
                    stepflags *= "Cs-"  # success
                else
                    stepflags *= "Cf-"  # failure
                    step_ok[] = false
                end
            end

            # Set clouds and aerosols
            atmosphere.set_cloud!(atmos; from_yield=true, mmr_sf=easy_sf)
            atmosphere.set_aerosols!(atmos; mmr_sf=easy_sf)


            # Switch RT scheme?
            if grey_start & !grey_step
                atmos.rt_scheme = rt_default
            end
            if atmos.rt_scheme == atmosphere.RT_GREYGAS
                stepflags *= "Gg-"
            end

            # Check convective modulation
            easy_step = false
            if easy_start
                # We are modulating
                stepflags *= "M"

                # Check if sf needs to be increased
                if (conv_val*easy_trig < conv_atol + conv_rtol * c_max) && !grey_step
                    # increase scale factor
                    easy_sf = max(easy_sf, easy_ini)
                    easy_sf = min(1.0, easy_sf*easy_incr)
                    stepflags *= "r"
                    @debug "        updated easy_sf = $easy_sf"

                    # mark as increased
                    easy_step = true

                    # restore original fc parameters
                    atmos.fastchem_wellmixed = fc_wm_default
                end

                # done modulating
                if easy_sf > 0.99
                    easy_start = false
                    easy_sf = 1.0
                end

                stepflags *= "-"
            else
                # No more modulation
                easy_sf = 1.0
            end

            # Determine which parts of the Jacobian matrix need to be updated
            @debug "        jacobian"
            if broyden
                # Finite-difference the whole matrix only when required, otherwise keep
                #    the matrix from the last step, which has a Broyden update applied
                if (step == 1) || force_full || easy_step || (jac_age >= broyden_refresh) ||
                        (atmos.rt_scheme != rt_prev)
                    fill!(perturb, true)
                    jac_age = 0
                else
                    fill!(perturb, false)
                    jac_age += 1
                end

            elseif (step <= 2) || perturb_all || easy_step ||
                    (conv_val*perturb_trig < conv_atol + conv_rtol * c_max) ||
                    mod(step,perturb_mod)==0
                # Update whole matrix when any of these are true:
                #    - first step
                #    - it was requested by the user
                #    - easy_sf was increased
                #    - we are near global convergence
                fill!(perturb, true)
            else
                # Skip updating Jacobian where the residuals are small, so
                #    that this column of J will be left with the last values
                #    calculated by the finite-difference scheme. This is okay
                #    as long as the jacobian is approx diagonally dominant, or
                #    the layer is near convergence.
                fill!(perturb, true)
                for i in 3:arr_len-4
                    perturb[i] = (sum(abs, @view r_cur[i-2:i+2]) > perturb_crit) ||
                                    any(@view atmos.mask_l[i-2:i+2]) ||
                                    any(@view atmos.mask_c[i-2:i+2]) ||
                                    any(@view atmos.mask_stop[i-2:i+2])
                end
            end

            # Evaluate residuals and estimate Jacobian matrix where required
            @. r_old = r_cur
            if fdc || (step == 1)
                # use central difference if:
                #    requested, at the start, or insufficient cost decrease
                if !_calc_jac_res!(atmos, x_cur, b, r_cur, true, fdo, perturb,
                                    sol_type, oceans, chem, rainout,
                                    latent, convect, sens_heat, conduct, deep,
                                    easy_sf, tmp_pad, step_ok, code,
                                    fd_rel, fd_abs, compose_jac)
                    code[] = CODE_OBJ
                    break
                end
                stepflags *= any(perturb) ? "C$fdo-" : "Br-"
            else
                # otherwise, use forward difference
                if !_calc_jac_res!(atmos, x_cur, b, r_cur, false, fdo, perturb,
                                    sol_type, oceans, chem, rainout,
                                    latent, convect, sens_heat, conduct, deep,
                                    easy_sf, tmp_pad, step_ok, code,
                                    fd_rel, fd_abs, compose_jac)
                    code[] = CODE_OBJ
                    break
                end
                stepflags *= any(perturb) ? "F$fdo-" : "Br-"
            end

            # Record residuals at x_old, for the linesearch and Broyden update
            @. r_base = r_cur
            rt_prev = atmos.rt_scheme
            force_full = false

            # Scratch copy of the Jacobian for the factorisation, with its damping
            copyto!(b_fac, b)
            dx_damp > 0 && _damp_diagonal!(b_fac, min(maximum(abs, r_cur)/dx_damp, DAMP_MAX), atmos.nlev_c, sol_type)

            # Check if this matrix is singular
            #    Diagonal elements are usually negative
            #    Off-diagonals are usually positive
            if _is_singular(b_fac)
                code[] = CODE_SIN
                step_ok[] = false
                break
            end

            # Model step
            #    Each branch below solves its system in-place
            @. x_old = x_cur
            if (method == 1)
                # Newton-Raphson step
                # @debug "        NR step"
                # x_dif = -b\r_cur
                copyto!(btr, r_cur)     # copy residuals to scratch array for factorisation
                ldiv!(lu!(b_fac), btr)  # LU factorise and solve in-place
                @. x_dif = -btr         # store the solution
                # stepflags *= "Nr-"

            elseif method == 2
                # Gauss-Newton step
                # @debug "        GN step"
                # x_dif = -(b'*b) \ (b'*r_cur)
                mul!(btb, b', b)        # calculate b'*b
                mul!(btr, b', r_cur)    # calculate b'*r_cur
                ldiv!(lu!(btb), btr)    # LU factorise and solve in-place
                @. x_dif = -btr         # store the solution
                # stepflags *= "Gn-"

            elseif method == 3
                # Levenberg-Marquardt step
                # This is a Gauss-Newton step with a damping parameter (lambda) applied to
                # the diagonal, scaled by D = diag(b'*b) so that the damping is invariant to
                # the scaling of each temperature. The damping is increased until the step
                # reduces the residuals, then adapted according to how well the linear
                # model predicted that reduction (gain ratio).
                # @debug "        LM step"
                mul!(btb, b', b)                # calculate b'*b
                mul!(btr, b', r_cur)            # calculate b'*r_cur
                lm_d = max.(diag(btb), floatmin())
                lm_r2 = sum(abs2, r_cur)
                for _ in 1:ls_max_steps
                    _lm_step!(x_dif, btb, btr, lml, lm_d, b_fac)
                    x_dif *= min(1.0, dx_max / maximum(abs, x_dif))

                    #    actual and predicted reductions in the squared residual norm
                    @. x_cur = x_old + x_dif
                    _fev!(atmos, x_cur, r_tst, sol_type, oceans, chem, rainout,
                            latent, convect, sens_heat, conduct, deep, easy_sf,
                            step_ok, code, compose=compose_ls)
                    lm_pred = lm_r2 - sum(abs2, r_cur .+ b * x_dif)
                    lm_rho  = (lm_r2 - sum(abs2, r_tst)) / lm_pred

                    if isfinite(lm_rho) && (lm_rho > 1.0e-4) && (lm_pred > 0.0)
                        # accept step, and adapt damping for the next one
                        if lm_rho > 0.75
                            lml = max(lml / 3.0, 1.0e-12)
                        elseif lm_rho < 0.25
                            lml = min(lml * 2.0, 1.0e12)
                        end
                        break
                    end
                    # reject step, and increase damping (bounded, so the system stays finite)
                    lml = min(lml * 4.0, 1.0e12)
                end
                stepflags *= "Lm-"

            end

            # Max step size
            #    limited by user requirement, without changing direction of dx vector
            #    or level by level, which does change it but keeps small steps elsewhere
            if dx_clip
                clamp!(x_dif, -dx_max, dx_max)
            else
                s_clip = min(1.0, dx_max / maximum(abs, x_dif))
                x_dif *= s_clip
            end

            # Extrapolate step if on plateau.
            #    This acts to give the solver a 'nudge' in (hopefully) the right direction.
            #    Otherwise, this perturbation can still help.
            plateau_apply = (plateau_i > plateau_n)
            if plateau_apply
                @. x_dif *= min(plateau_s, minimum(x_old)/2)
                plateau_i = 0
                stepflags *= "P-"
            end

            # Linesearch
            # This scales the update to the solution vector to ensure that the
            # cost function is optimally minimised. There are various methods for this.
            # https://people.maths.ox.ac.uk/hauser/hauser_lecture2.pdf
            #    Levenberg-Marquardt (method 3) controls its own step length.
            if linesearch && !plateau_apply && (method != 3) && (ls_method != 3)
                @debug "        linesearch"

                # Reset
                ls_alpha = ls_max_scale   # Greater than 1 => extension of step
                ls_cost  = BIGFLOAT   # a big number
                ls_cful  = BIGFLOAT   # cost of full step

                # Internal function minimised by linesearch method
                function _ls_func(scale::Float64)::Float64
                    @. x_cur = x_old + scale * x_dif
                    _fev!(atmos, x_cur, r_tst, sol_type, oceans, chem, rainout,
                            latent, convect, sens_heat, conduct, deep, easy_sf,
                            step_ok, code, compose=compose_ls)
                    return _cost(r_tst)
                end

                # Calculate the cost using the full step size
                ls_cful = _ls_func(ls_alpha)

                # Do we need to do linesearch? Triggers due to any of:
                #    - Cost increase from full step is too large
                #    - It is the first step
                if (ls_cful > c_cur*ls_increase ) || (step == 1)

                    # Yes, we do need to do linesearch...
                    stepflags *= "Ls-"

                    if (ls_method == 1) || (ls_cful*0.1 < conv_atol + conv_rtol * c_max)
                        # Use golden-section search method
                        ls_alpha = gs_search(_ls_func, ls_min_scale, ls_max_scale,
                                                1.0e-9, ls_min_scale, ls_max_steps)[1]

                    elseif ls_method == 2
                        # Use backtracking method

                        il = 1
                        while il <= ls_max_steps

                            if il >= ls_max_steps
                                @debug "            ls reached max steps"
                            end

                            # try shrinking it further
                            ls_alpha *= ls_tau
                            if ls_alpha < ls_min_scale
                                # scale too small!
                                ls_alpha = ls_min_scale
                                @debug "            ls reached min scale"
                                break
                            end

                            ls_cost = _ls_func(ls_alpha)
                            if ls_cost <= ls_cful*ls_increase
                                # this scale is good enough, because
                                # the cost is less than that of a full-step
                                @debug "            ls converged ok"
                                break
                            end
                        end
                    else
                        @warn "Invalid linesearch algorithm $ls_method"
                        code[] = CODE_CFG
                        break
                    end

                    # Apply best scale from linesearch
                    ls_alpha = min(max(ls_alpha, ls_min_scale), ls_max_scale)
                    @debug "            ls_alpha = $ls_alpha"
                    x_dif *= ls_alpha
                end

            elseif linesearch && !plateau_apply && (method != 3)
                # Non-monotone Armijo backtracking (ls_method == 3), starting from the full step.
                #    A step is accepted if its cost is sufficiently below the largest of the
                #    last `ls_memory` costs, which allows temporary increases in the cost.
                @debug "        linesearch"

                # Cost along the step direction
                function _ls_merit(scale::Float64)::Float64
                    @. x_cur = x_old + scale * x_dif
                    if !_fev!(atmos, x_cur, r_tst, sol_type, oceans, chem, rainout,
                                latent, convect, sens_heat, conduct, deep, easy_sf,
                                step_ok, code, compose=compose_ls)
                        return Inf
                    end
                    return _cost(r_tst)
                end

                # Cost at x_old, and its directional derivative along x_dif. For a Newton
                #    step this is the negative of the cost, scaled by s_clip, for any p-norm.
                #    Damping and `dx_clip` change the direction of the step.
                ls_c0 = _cost(r_base)
                ls_d0 = dx_damp > 0 || dx_clip ? norm_slope(r_base, b*x_dif, cost_exponent) : -s_clip*ls_c0
                push!(c_hist, ls_c0)
                ls_alpha, ls_cost, _, ls_ok = armijo(_ls_merit, ls_c0, ls_d0;
                                                φ_ref=nonmonotone_ref(c_hist, ls_memory),
                                                α_min=ls_min_scale, max_iter=ls_max_steps)

                # If no sufficient decrease was found, take the best step found (or a minimal
                #    step), and finite-difference the Jacobian at the next step if using Broyden
                if !ls_ok
                    stepflags *= "Lf-"
                    force_full = true
                    if !(ls_alpha > 0.0)
                        ls_alpha = ls_min_scale
                    end
                elseif ls_alpha < 1.0
                    stepflags *= "Ls-"
                end
                @debug "            ls_alpha = $ls_alpha"
                x_dif *= ls_alpha

            end # end linesearch

            # Enforce minimum step size (dx_min)
            x_dif[x_dif.<0.0] .= clamp.(x_dif[x_dif.<0.0], -dx_max, -dx_min)
            x_dif[x_dif.>0.0] .= clamp.(x_dif[x_dif.>0.0], dx_min, dx_max)

            # Take the step
            @. x_cur = x_old + x_dif

            # Hard limit by tmp_ceil and tmp_floor
            clamp!(x_cur, atmos.tmp_floor+tmp_pad, atmos.tmp_ceiling-tmp_pad)

            # Evaluate fluxes
            _fev!(atmos, x_cur, r_cur, sol_type, oceans, chem, rainout,
                    latent, convect, sens_heat, conduct, deep, easy_sf,
                    step_ok, code, compose=true)

            # Broyden update of the Jacobian, from the step just taken. The change in
            #    residuals includes the response of the composition to the new temperatures.
            if broyden
                broyden_update!(b, x_cur .- x_old, r_cur .- r_base)
            end

            # Recalculate layer properties
            if ! atmosphere.calc_layer_props!(atmos)
                code[] = CODE_HYD
                stepflags *= "Ub-"
            end

            # New cost value from this step
            c_old = c_cur
            c_cur = _cost(r_cur)

            # If cost ratio is near unity, then the model is struggling
            # to move around because it's on a "plateau" in solution space
            if (plateau_r < c_cur/c_old < 1.0/plateau_r ) && detect_plateau
                plateau_i += 1
            else
                plateau_i = 0
            end

            # Model statistics
            r_cur_abs =  abs.(r_cur)  # computed once, reused for both r_med and iworst below
            r_med   =   median(r_cur_abs)
            iworst  =   argmax(r_cur_abs)
            r_max   =   r_cur[iworst]
            x_med   =   median(x_cur)
            x_max   =   x_cur[argmax(abs.(x_cur))]
            dx_stat =   maximum(abs.(x_dif))
            r_old_2nm = r_cur_2nm
            r_cur_2nm = norm(r_cur)
            c_max =     maximum(abs.(atmos.flux_tot[end-3:end])) # bottom few layers

            # Metric used for convergence
            if conv_type == 1
                conv_val = c_cur
            elseif conv_type == 2
                conv_val = r_med
            elseif conv_type == 3
                conv_val = mean(abs.(r_cur))
            else
                @warn "Invalid choice for convergence type"
                @warn "    Got $conv_type. Must be 1, 2, or 3"
                code[] = CODE_CFG
                break
            end

            # Plot
            if (modplot > 0) && (mod(step, modplot) == 0)
                plot_step()
            end

            # Inform user
            info_str *= @sprintf("%.3e  %.3e  %.3e  %.3e  %.3e  %-s",
                                 r_med, c_cur, atmos.flux_u_lw[1],
                                 x_max, dx_stat, stepflags[1:end-1])
            if (modprint>0) && (mod(step, modprint)==0)
                if step_ok[] && all(atmos.layer_isbound)
                    @info info_str
                else
                    @warn info_str
                end
            else
                @debug info_str
            end

            # Check if surface temperature has collapsed to floor
            if atmos.tmp_surf < atmos.tmp_floor + tmp_pad+1
                @warn "Surface temperature collapsed! Resetting to initial guess..."
                step_ok[] = false
                @. x_cur = x_ini
                force_full = force_full || broyden
            end

            # Converged?
            @debug "        check convergence"
            #    Steps rejected for any reason other than unbound layers cannot converge
            if (conv_val < conv_atol + conv_rtol * c_max) && step_ok[]
                # still using grey RT?
                if grey_step
                    # switch to preferred RT scheme
                    grey_step = false
                elseif !easy_start
                    # done!
                    if any(.!atmos.layer_isbound)
                        @warn "Converged, but some layers are not bound by gravity"
                    end
                    code[] = CODE_SUC
                    break
                end
            end

            # Record that this step not ok
            if (code[] == CODE_99) && !step_ok[]
                code[] = CODE_STP
            end

        end # end solver loop

        # make sure to restore original settings, if haven't already
        atmos.rt_scheme = rt_default
        atmos.fastchem_wellmixed = fc_wm_default

        # ----------------------------------------------------------
        # Extract solution
        # ----------------------------------------------------------
        atmos.is_solved = true
        is_converged, level, message, should_plot = _classify_status(code[], step)
        atmos.is_converged = is_converged
        if level == :info
            @info message
        else
            @warn message
        end
        if is_converged
            rm(path_plt, force=true)
        elseif should_plot
            plot_step()
        end

        # timeout
        if (code[] in [CODE_ITE, CODE_TIM]) && easy_start
            @warn "Solver timed-out before easy_start stage had finished."
            @warn "    Try `easy_start=false`, increasing max_runtime, or increasing max_steps."
        end

        # perform one last evaluation to set `atmos` given the final `x_cur`
        _set_tmps!(atmos, x_cur, sol_type)

        # calc fluxes
        energy.radtrans!(atmos, true, calc_cf=true)

        # calculate heating rates
        energy.calc_hrates!(atmos)

        # calc diagnostic quantities
        diagnostics.estimate_Ra!(atmos)
        diagnostics.estimate_timescale_conv!(atmos)
        diagnostics.estimate_timescale_rad!(atmos)
        diagnostics.estimate_timescale_cond!(atmos)
        diagnostics.estimate_exobase!(atmos)

        # calc radius of photosphere, and correspondingly the bulk density of the planet
        atmosphere.estimate_photosphere!(atmos)

        # calc ocean scalar quantities
        atmos.ocean_layers = ocean.dist_surf_liq(atmos.ocean_tot,
                                                    atmos.ocean_ob_frac,
                                                    atmos.ocean_cs_height,
                                                    atmos.rp)
        atmos.ocean_topliq = ocean.get_topliq(atmos.ocean_layers)
        atmos.ocean_maxdepth = ocean.get_maxdepth(atmos.ocean_layers)
        atmos.ocean_areacov = ocean.get_areacov(atmos.ocean_layers, atmos.ocean_ob_frac)


        # ----------------------------------------------------------
        # Print info
        # ----------------------------------------------------------
        convect && energy.convect._warn_multiple_vapours(atmos)
        if convect && (atmos.num_heavy > 0)
            @warn "Saturated gas with heavy vapour is less steep than the moist gradient"
            @warn "    at $(atmos.num_heavy) edges. It is treated as stable."
        end
        loss = maximum(atmos.flux_tot) - minimum(atmos.flux_tot)
        loss_pct = 100.0*loss/maximum(abs.(atmos.flux_tot))
        if sol_type == 4
            @info @sprintf("    outgoing LW flux   = %+.2e W m-2     ", atmos.flux_u_lw[1])
        end
        if sol_type == 2
            @info @sprintf("    conduct. skin flux = %+.2e W m-2 ", energy.skin_flux(atmos))
        end
        @info @sprintf("    total flux at TOA  = %+.2e W m-2     ", atmos.flux_tot[1])
        @info @sprintf("    total flux at BOA  = %+.2e W m-2     ", atmos.flux_tot[end])
        @info @sprintf("    global flux loss   = %+.2e W m-2  (%+.2e %%) ", loss, loss_pct)
        @info @sprintf("    final conv.value   = %+.2e W m-2     ", conv_val)
        @info @sprintf("    surf temperature   = %-9.3f K        ", atmos.tmp_surf)
        if rainout || oceans
            @info @sprintf("    surf pressure      = %-9.3e bar      ", atmos.p_boa/1e5)
        end


        return atmos.is_converged
    end # end solve_energy
    export solve_energy!

end
