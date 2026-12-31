# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0

"""
**Module for handling gas/vapour species data and properties.**

Defines the `Gas_t` struct, which contains all relevant data for a single
species, and functions to load this data from files and evaluate properties such as
saturation pressure, heat capacity, and thermal conductivity.

Note that 'gas' here refers to any vapour species, including super-critical phases.
"""
module species

    # Import packages
    using NCDatasets
    using LoggingExtras
    import Interpolations: interpolate, Gridded, Linear, Flat, extrapolate, Extrapolation, deduplicate_knots!

    # Import local modules
    using ..consts
    import ..consts: _lookup_lj
    using ..formulae
    import ..blake: valid_file
    import ..style: pretty_colour, pretty_name

    # Minimum data file version [YYYYMMDD, as integer]
    #   Date of the files in the record that `get_data.sh` downloads; update both together.
    const MIN_DATA_VERSION::Int64 = 20261016

    # Temperature above which the condensation of S2 fades out [K], see `fade_sat_S2!`
    const TMP_FADE_S2::Float64 = 1263.0

    # Saturation curves over liquid and over ice, see `_psat_two_phase` and `_heat_two_phase`. Per gas:
    #    critical T [K], critical p [bar], triple point T [K], liquid terms (n, k),
    #    ice pieces (T_min [K], A0, A1, ...), heat of evaporation (h [kJ/mol], k)
    const SAT_FITS = Dict(
        "CO2" => (304.1282, 73.773, 216.592,
            [(-5.867399338, 0.983), (-7.1096955, 1.322), (11.022781986, 1.488),
             (4.826076405, 2.807), (-6.240803383, 3.571), (-6.700964257, 1.941)],
            [[40.0, 14.76, -2571.0, -77810.0, 4325000.0, -120700000.0, 1350000000.0],
             [194.7, 18.61, -4154.0, 104100.0]],
            [(14.83, 0.32), (17.27, 0.7), (-9.171, 1.3), (4.451, 3.5)]),
        "NH3" => (405.56, 113.65, 195.495,
            [(-7.2257, 1.0), (1.4263, 1.5), (-0.59642, 2.0), (-2.798, 3.6),
             (-3.7869, 15.5)],
            [[50.0, 15.96, -3537.0, -33100.0, 1742000.0, -29950000.0]],     # wrong slope in colder ice
            [(23.871, 0.36), (16.305, 0.7), (-11.53, 1.6), (14.037, 6.0)]),
        "SO2" => (430.64, 78.866, 197.7,
            [(-7.303, 1.0), (1.9794, 1.5), (-2.078, 2.2), (-3.5446, 4.7),
             (0.51776, 6.0)],
            [[55.0, 15.6, -3508.0, -94010.0, 4152000.0, -69460000.0]],      # wrong slope in colder ice
            [(51.469, 0.45), (-14.077, 0.6), (-3.471, 1.6), (18.272, 6.0)]),
        "CH4" => (190.564, 45.992, 90.6941,
            [(-0.365117512, 0.935), (-7.477611036, 1.03), (2.82187858, 1.204),
             (-0.31382771, 3.176), (-14.1811662, 5.616), (13.108117274, 5.744)],
            [[15.0, 10.51, -1110.0, -4341.0, 103500.0, -791000.0]],
            [(7.402, 0.32), (9.051, 0.7), (-7.164, 1.3), (8.373, 8.0)]),
        "O2" => (154.581, 50.43, 54.361,
            [(-7.645535357, 1.019), (2.42142887, 1.177), (9.642620061, 2.44),
             (-10.09482287, 2.493), (-1.685668959, 5.646), (1.277640761, 10.887)],
            [[10.0, 15.41, -1148.0, 334.9, 60.21],
             [23.8, 13.35, -1012.0, -2971.0, 29260.0],
             [43.8, 10.18, -803.5, -7080.0, 75530.0]],
            [(7.369, 0.34), (9.685, 0.9), (-9.764, 1.3), (2.295, 4.0)]),
        "H2S" => (373.1, 90.0, 187.7,
            [(-6.761826098, 1.003), (-0.00598821, 1.146), (-6.88263764, 1.668),
             (-2.825455088, 4.886), (7.704835507, 1.558), (1.741789151, 9.098)],
            [[0.0, 12.98, -2707.0],
             [126.2, 8.933, -726.0, -350400.0, 27240000.0, -858200000.0]],
            [(32.578, 0.45), (-29.937, 1.2), (21.757, 1.3), (-0.606, 3.5)]),
    )

    # Pressure limits for EOS evaluation (should be consistent with NetCDF data files)
    const EOS_LOGPMIN::Float64 = 0.0   # log10 Pa
    const EOS_LOGPMAX::Float64 = 11.0  # log10 Pa

    # Fallback value for particle size [m]
    const FALLBACK_SIZE::Float64 = 2e-10 # generic hard sphere of 2 Å

    # Enumerate potential equations of state
    @enum EOS EOS_IDEAL=1 EOS_VDW=2 EOS_AQUA=3 EOS_CMS19=4
    export EOS, EOS_IDEAL, EOS_VDW, EOS_AQUA, EOS_CMS19

    # Enable/disable flags
    ENABLE_CHECKSUM::Bool = true  # can still be disabled when function is called
    ENABLE_AQUA::Bool     = true
    ENABLE_CMS19::Bool    = true


    """
    **Axis of a data table.**

    Nearly all axes in the data files have an even step. The place of a value then follows from the
    mean step, without a search by bisection through up to 50000 knots.
    """
    struct Axis_t <: AbstractVector{Float64}
        knots::Vector{Float64}      # strictly ascending
        rate::Float64               # mean number of knots per unit of the axis
    end
    Axis_t(knots::Vector{Float64}) = Axis_t(knots, (length(knots)-1) / (last(knots)-first(knots)))
    Base.size(axis::Axis_t) = size(axis.knots)
    Base.@propagate_inbounds Base.getindex(axis::Axis_t, i::Int64) = axis.knots[i]

    # First knot which is not below x. This is the method that the interpolators call.
    function Base.searchsortedfirst(axis::Axis_t, x::Real, order::Base.Order.ForwardOrdering)::Int64
        i::Int64 = _place(axis, x)
        return i > 0 ? i : searchsortedfirst(axis.knots, x, order)
    end

    # The same from the mean step, or 0 if x is not within 1 knot of that place
    function _place(axis::Axis_t, x::Real)::Int64
        knots = axis.knots
        guess::Float64 = (x - first(knots)) * axis.rate
        isfinite(guess) || return 0
        i::Int64 = 1 + ceil(Int64, clamp(guess, 0.0, length(knots)))
        for j in (i, i-1, i+1)
            if (2 <= j <= length(knots)) && isless(knots[j-1], x) && !isless(knots[j], x)
                return j
            end
        end
        return 0
    end

    # Linear interpolator of `values` on the `axes` of a table, with constant-value extrapolation
    _interpolator(axes, values) =
                extrapolate(interpolate(map(Axis_t, axes), values, Gridded(Linear())), Flat())


    # Structure containing data for a single gas
    mutable struct Gas_t

        # Names
        formula::String         # Formula used by SOCRATES
        JANAF_name::String      # JANAF name
        fastchem_name::String   # FastChem name (to be determined from FC output file)

        # Is this a stub?
        stub::Bool

        # Fail if file found but cannot be parsed
        fail::Bool

        # Should evaluations be temperature-dependent or use constant values?
        tmp_dep::Bool

        # Maximum valid range for T,P
        tmp_max::Float64
        log10prs_max::Float64
        log10prs_min::Float64

        # Constituent atoms (dictionary of numbers)
        atoms::Dict{String, Int64}

        # Mean molecular weight [kg mol-1]
        mmw::Float64

        # Triple and critical points [K]
        T_trip::Float64
        T_crit::Float64

        # Saturation curve
        no_sat::Bool                # No saturation data
        sat_T::Array{Float64,1}     # Reference temperatures [K]
        sat_P::Array{Float64,1}     # Corresponding saturation pressures [log10 Pa]
        sat_I::Extrapolation        # log10 Psat(T), 1D linear interpolator-extrapolator

        # Latent heat (enthalpy) of phase change
        lat_T::Array{Float64,1}     # Reference temperatures [K]
        lat_H::Array{Float64,1}     # Corresponding heats [J kg-1]
        lat_I::Extrapolation        # 1D linear interpolator-extrapolator

        # Specific heat capacity
        cap_T::Array{Float64,1}     # Reference temperatures [K]
        cap_C::Array{Float64,1}     # Corresponding Cp values [J K-1 kg-1]
        cap_I::Extrapolation        # 1D linear interpolator-extrapolator

        # Particle mass [kg], collision diameter [m], and Lennard-Jones well depth [K]
        particle_m::Float64
        particle_d::Float64
        lj_eps::Float64             # ε/k_B; NaN when Lennard-Jones data are not available

        # Plotting colour (hex code) and label
        plot_color::String
        plot_label::String

        # Which equation of state should be used for this gas?
        eos::EOS

        # EOS original grid (flattened 2D arrays)
        eos_T::Array{Float64,1}     # temperature [K]
        eos_P::Array{Float64,1}     # log pressure [log10 Pa]
        eos_ρ::Array{Float64,2}     # log density [kg m-3]

        # EOS interpolator with constant-value extrapolation
        eos_I::Extrapolation        # log10 rho(T,P),2D linear interpolator-extrapolator

        Gas_t() = new()
    end # end gas struct
    export Gas_t

    """
    **Load gas data into a new struct.**

    Arguments:
    - `thermo_dir::String`      directory containing thermodynamic data files
    - `formula::String`         molecular formula of the gas (e.g. "H2O")
    - `tmp_dep::Bool`           enable temperature-dependent thermodynamic evaluations?
    - `real_gas::Bool`          use a real-gas EOS if available
    - `check_integrity::Bool`   check the integrity of the data file
    - `helium_table::Bool`      use the CMS19 table for helium instead of Van der Waals

    Returns:
    - `gas::Gas_t`              struct containing gas data
    """
    function load_gas(thermo_dir::String, formula::String,
                            tmp_dep::Bool, real_gas::Bool;
                            check_integrity::Bool=true,
                            helium_table::Bool=false)::Gas_t

        @debug ("Loading data for gas $formula")

        # Clean input and get file path
        formula = String(strip(formula))
        fpath = joinpath(thermo_dir, "$formula.nc" )

        # Initialise struct
        gas = Gas_t()
        gas.formula = formula
        gas.tmp_dep = tmp_dep
        gas.fail = false

        # Count atoms
        gas.atoms = count_atoms(formula)
        for e in keys(gas.atoms)
            if !(e in elems_standard)
                @error "Gas '$formula' contains unsupported element '$e'"
                gas.fail = true
                return gas
            end
        end

        # Set plotting color and label
        gas.plot_color = pretty_colour(formula)
        gas.plot_label = pretty_name(formula)

        # Fastchem name (to be learned later)
        gas.fastchem_name = "_unknown"

        # Default parameters, assuming we have no data...
        gas.mmw = get_mmw(formula)
        gas.JANAF_name = "_unknown"

        # Collision diameter [m] and well depth [K] from the Lennard-Jones table,
        if haskey(_lookup_lj, formula)
            gas.particle_d, gas.lj_eps = _lookup_lj[formula]
        else
            gas.particle_d = FALLBACK_SIZE
            gas.lj_eps = NaN
        end

        # heat capacity set to zero
        gas.cap_T = [0.0, BIGFLOAT]
        gas.cap_C = [Cp_ideal/gas.mmw, Cp_ideal/gas.mmw]

        # latent heat set to zero
        gas.lat_T = [0.0, BIGFLOAT]
        gas.lat_H = [0.0, 0.0]

        # saturation pressure set to large value (ensures always gas phase)
        gas.sat_T = [0.0, BIGFLOAT]
        gas.sat_P = [BIGLOGFLOAT, BIGLOGFLOAT]
        gas.no_sat = true

        # critical set to small value (always supercritical)
        gas.T_crit = 0.0
        gas.T_trip = 0.0

        # set EOS to ideal gas
        gas.eos = EOS_IDEAL
        gas.tmp_max = BIGFLOAT
        gas.log10prs_max = BIGLOGFLOAT
        gas.log10prs_min = SMALLLOGFLOAT
        eos_name = "ideal gas"

        # Check if we have data from file
        gas.stub = !isfile(fpath)
        if gas.stub
            # no data
            @debug("    stub")

        elseif ENABLE_CHECKSUM && check_integrity && !valid_file(fpath)
            # file exists - check its integrity
            @warn("    ncdf file is corrupt: '$fpath'")
            gas.fail = true
            return gas

        else
            # have data => load what we can find inside the file
            @debug("    ncdf")

            # open the file
            with_logger(MinLevelLogger(current_logger(), Logging.Info)) do
            Dataset(fpath,"r") do ds

                # check date created
                created::Int64 = 0
                if !haskey(ds,"created")
                    @warn("Data file ($formula) has no creation date")
                    gas.fail = true
                    return gas
                end
                created = ds["created"][1]
                if created < MIN_DATA_VERSION
                    @warn("Data file '$fpath' is outdated ($created < $MIN_DATA_VERSION). Try: \$ ./src/get_data.sh thermodynamics")
                    gas.fail = true
                    return gas
                end

                # we always have these
                gas.mmw = ds["mmw"][1]
                gas.JANAF_name = String(ds["JANAF"][1])

                # triple point and critical point
                if haskey(ds, "T_trip")
                    gas.T_trip = ds["T_trip"][1]
                end
                if haskey(ds, "T_crit")
                    gas.T_crit = ds["T_crit"][1]
                end

                # heat capacity
                if haskey(ds, "cap_T")
                    gas.cap_T = ds["cap_T"][:]
                    gas.cap_C = ds["cap_C"][:]
                end

                # latent heat of phase change
                if haskey(ds, "lat_T")
                    gas.lat_T = ds["lat_T"][:]
                    gas.lat_H = ds["lat_H"][:]
                end

                # saturation pressure
                if haskey(ds, "sat_T")
                    gas.sat_T = ds["sat_T"][:] # K
                    gas.sat_P = ds["sat_P"][:] # log10 Pa
                    gas.no_sat = false
                end

                # work out which is the best available equation of state
                if real_gas
                    # try to use van der waals EOS
                    if haskey(ds, "vdw_T")
                        gas.eos = EOS_VDW
                    end

                    #  try to use aqua EOS for water
                    if (formula == "H2O") && ENABLE_AQUA
                        if haskey(ds, "aqua_T")
                            gas.eos = EOS_AQUA
                            # aqua data found -  this is preferred
                        else
                            @warn("Could not find AQUA table for H2O equation of state")
                            @warn("    Using ideal gas EOS for H2O")
                        end
                    end

                    # try to use cms19 EOS for dihydrogen
                    if (formula == "H2") && ENABLE_CMS19
                        if haskey(ds, "cms19_T")
                            gas.eos = EOS_CMS19
                            # cms19 data found -  this is preferred
                        else
                            @warn("Could not find CMS19 table for H2 equation of state")
                            @warn("    Using ideal gas EOS for H2")
                        end
                    end

                    # use cms19 EOS for helium, only if requested
                    if (formula == "He") && helium_table && ENABLE_CMS19 && haskey(ds, "cms19_T")
                        gas.eos = EOS_CMS19
                    end

                end

                # prepare eos data if necessary
                if gas.eos != EOS_IDEAL
                    # load data (T and P are 1d, rho is 2d)
                    if gas.eos == EOS_VDW
                        eos_name = "Van der Waals"
                        gas.eos_P = ds["vdw_P"][:]      # log Pa
                        gas.eos_T = ds["vdw_T"][:]      # K
                        gas.eos_ρ = ds["vdw_rho"][:,:]  # log kg m-3 (converted later)
                    elseif gas.eos == EOS_AQUA
                        eos_name = "AQUA"
                        gas.eos_P = ds["aqua_P"][:]
                        gas.eos_T = ds["aqua_T"][:]
                        gas.eos_ρ = ds["aqua_rho"][:,:]
                    elseif gas.eos == EOS_CMS19
                        eos_name = "CMS19"
                        gas.eos_P = ds["cms19_P"][:]
                        gas.eos_T = ds["cms19_T"][:]
                        gas.eos_ρ = ds["cms19_rho"][:,:]
                    end

                    # check shape
                    if size(gas.eos_ρ) != (length(gas.eos_T), length(gas.eos_P))
                        @warn("Could not parse $formula EOS data from file")
                        @warn("    temp. length = $(length(gas.eos_T))")
                        @warn("    pres. length = $(length(gas.eos_P))")
                        @warn("    dens. shape  = $(size(gas.eos_ρ))")
                        gas.fail = true
                        return gas
                    end

                    # check ascending
                    if !issorted(gas.eos_P)
                        @warn("Could not parse $formula EOS data from file")
                        @warn("    Pressure array must be strictly ascending")
                        gas.fail = true
                        return gas
                    end
                    if !issorted(gas.eos_T)
                        @warn("Could not parse $formula EOS data from file")
                        @warn("    Temperature array must be strictly ascending")
                        gas.fail = true
                        return gas
                    end

                    # record valid T,P range
                    gas.tmp_max      = maximum(gas.eos_T)
                    gas.log10prs_max = min(maximum(gas.eos_P), EOS_LOGPMAX)
                    gas.log10prs_min = max(minimum(gas.eos_P), EOS_LOGPMIN)

                    # ensure min/max are compatible
                    if gas.log10prs_min >= gas.log10prs_max
                        @warn("Could not parse $formula EOS data from file")
                        @warn("    The valid pressure domain is too small")
                        @warn("    log10(Pmin/Pa) = $(gas.log10prs_min)")
                        @warn("    log10(Pmax/Pa) = $(gas.log10prs_max)")
                        gas.fail = true
                        return gas
                    end

                    # interpolate to 2D grid
                    deduplicate_knots!(gas.eos_T)
                    deduplicate_knots!(gas.eos_P)
                    gas.eos_I = _interpolator((gas.eos_T, gas.eos_P), gas.eos_ρ)
                end # /EOS

            end # /NetCDF
            end # /MinLevelLogger

            # The data of these gases are up to 4 times wrong, and have no heat of melting over ice
            if haskey(SAT_FITS, formula) && !gas.no_sat
                gas.T_crit, _, gas.T_trip = SAT_FITS[formula]
                gas.sat_T = [0.5:0.1:gas.T_crit-0.05; gas.T_crit]
                gas.sat_P = log10.(max.(_psat_two_phase.(formula, gas.sat_T), 1e-20))
                gas.lat_T = copy(gas.sat_T)
                gas.lat_H = _heat_two_phase.(formula, gas.lat_T) / gas.mmw
            end

            # The S2 data end at 717.15 K, far below the critical point of sulfur
            if (formula == "S2") && !gas.no_sat
                if last(gas.sat_T) < 720.0
                    extend_sat_S2!(gas)
                end
                fade_sat_S2!(gas)
            end

            # Some data files have a saturation curve but no known critical point.
            # Take the critical point to be the highest T of the saturation curve.
            if !gas.no_sat && (gas.T_crit <= minimum(gas.sat_T))
                gas.T_crit = maximum(gas.sat_T)
                @debug "    $formula: updated T_crit=$(gas.T_crit) K from saturation curve"
            end

            # Setup 1D interpolators for Cp, Lv, and Psat
            deduplicate_knots!(gas.cap_T)
            deduplicate_knots!(gas.lat_T)
            deduplicate_knots!(gas.sat_T)
            gas.cap_I = _interpolator((gas.cap_T,), gas.cap_C)
            gas.lat_I = _interpolator((gas.lat_T,), gas.lat_H)
            gas.sat_I = _interpolator((gas.sat_T,), gas.sat_P)
        end

        # Another density law must not replace the requested table
        if (formula == "He") && helium_table && real_gas && (gas.eos != EOS_CMS19)
            @warn("Setting `helium_table` needs a CMS19 table in '$fpath'")
            gas.fail = true
        end

        # Particle mass [kg] from the final molar mass (N_A = R_gas / k_B)
        gas.particle_m = gas.mmw * k_B / R_gas

        @debug("    using '$eos_name' equation of state")
        @debug("    done")
        return gas
    end # end load_gas
    export load_gas

    """
    **Saturation pressure over liquid and over ice, continuous at the triple point.**

    Over liquid this is ln(p/p_crit) = T_crit/T * sum(n * (1-T/T_crit)^k), the ancillary equations of
    CoolProp 8.1.0. They are within 0.06 % of the equations of state of Span & Wagner (1996, CO2),
    Gao et al. (2023, NH3), Gao et al. (2016, SO2), Setzmann & Wagner (1991, CH4), Schmidt & Wagner
    (1985, O2), and Lemmon & Span (2006, H2S). Over ice this is ln(p/bar) = A0 + A1/T + A2/T^2 + ...
    from Fray & Schmitt (2009). Each piece over ice is shifted to meet the curve above it.

    Arguments:
    - `formula::String`         a gas in `SAT_FITS`
    - `t::Float64`              temperature [K], at most T_crit

    Returns:
    - `p::Float64`              saturation pressure [Pa], zero when colder than the data
    """
    function _psat_two_phase(formula::String, t::Float64)::Float64
        t_crit, p_crit, t_trip, liquid, ice, _ = SAT_FITS[formula]
        p_liquid(x) = 1e5 * p_crit * exp(t_crit/x * sum(n * (1 - x/t_crit)^k for (n,k) in liquid))
        if t >= t_trip
            return p_liquid(t)
        end

        t_top, p_top = t_trip, p_liquid(t_trip)
        for (t_min, a...) in reverse(ice)
            ln_ice(x) = evalpoly(1/x, a)
            if t >= t_min
                return p_top * exp(ln_ice(t) - ln_ice(t_top))
            end
            p_top *= exp(ln_ice(t_min) - ln_ice(t_top))
            t_top = t_min
        end
        return 0.0
    end

    """
    **Heat of evaporation or sublimation that belongs to `_psat_two_phase`.**

    Over liquid this is L = sum(h * (1-T/T_crit)^k), a fit to the equations of state of
    `_psat_two_phase` within 0.3 % up to 0.99 T_crit. Over ice it is the Clapeyron equation, L = R T^2 dln(p)/dT * dz.
    Here dz is the volume change in units of RT/p, and 1-dz is proportional to p. Its value at the
    triple point follows from the curve over liquid.

    Arguments:
    - `formula::String`         a gas in `SAT_FITS`
    - `t::Float64`              temperature [K], at most T_crit

    Returns:
    - `L::Float64`              heat [J mol-1], constant when colder than the data
    """
    function _heat_two_phase(formula::String, t::Float64)::Float64
        t_crit, _, t_trip, _, ice, heat = SAT_FITS[formula]
        L_liquid(x) = 1e3 * sum(h * (1 - x/t_crit)^k for (h,k) in heat)
        if t >= t_trip
            return L_liquid(t)
        end

        dt = 0.01
        p(x) = _psat_two_phase(formula, x)
        slope = log(p(t_trip + dt) / p(t_trip)) / dt
        one_minus_dz = 1 - L_liquid(t_trip + dt/2) / (R_gas * (t_trip + dt/2)^2 * slope)

        t = max(t, first(first(ice)), 1.0)
        _, a... = ice[findlast(piece -> t >= first(piece), ice)]
        L_ideal = -R_gas * sum((i-1) * a[i] / t^(i-2) for i in 2:length(a))
        return L_ideal * (1 - one_minus_dz * p(t) / p(t_trip))
    end

    """
    **Saturation pressure of S2 over liquid sulfur between 717.15 K and 1313 K.**

    From 800 K on, this is a fit within 0.07 % to the reaction 2 S(l) = S2(g) in the
    NIST-JANAF tables S-004 and S-012, for an ideal gas. A cubic in 1000/T connects it, in
    value and slope, to Eq. 5 of Zahnle et al. (2016) at 717.15 K, where the data end.

    Arguments:
    - `t::Float64`              temperature [K]

    Returns:
    - `p::Float64`              saturation pressure [Pa]
    """
    function _psat_S2_liquid(t::Float64)::Float64
        x::Float64 = 1000.0 / t
        ln_p::Float64 = 0.0     # ln(p/bar)
        if t < 800.0
            ln_p = 74.52126 - 152.62042*x + 108.68439*x^2 - 28.19766*x^3
        else
            ln_p = 38.848 - 15581.7/t - 3.1234*log(t)
        end
        return 1.0e5 * exp(ln_p)
    end

    """
    **Continue the S2 saturation curve from the end of the data to the critical point.**

    Without this, S2 cannot condense above 717.15 K. A layer that cools through this
    temperature with more than 0.033 bar of S2 can then have no steady state.

    Arguments:
    - `gas::Gas_t`              S2, with a saturation curve that ends below 720 K
    """
    function extend_sat_S2!(gas::Gas_t)
        gas.T_crit = 1313.0     # critical point of sulfur, Rau et al. (1973)
        t_new = filter(>(last(gas.sat_T)), 717.5:0.5:gas.T_crit)
        append!(gas.sat_T, t_new)
        append!(gas.sat_P, log10.(_psat_S2_liquid.(t_new)))
        return nothing
    end

    """
    **Fade out the condensation of S2 below the critical point.**

    Raises the saturation pressure from the curve at `TMP_FADE_S2` to 10000 bar at the end
    of the curve, with ln(p) linear in temperature. A layer that cools through the critical
    point then loses its S2 gradually and not in one step. This is a numerical rule: the
    pressures exceed the critical pressure of sulfur (182 bar). S2 rain can evaporate only
    below `TMP_FADE_S2`, see `chemistry._sat_aloft!`.

    Arguments:
    - `gas::Gas_t`              S2, with its saturation curve
    """
    function fade_sat_S2!(gas::Gas_t)
        hot = findall(gas.sat_T .> TMP_FADE_S2)
        if isempty(hot)
            return nothing
        end
        t_1, t_2 = gas.sat_T[first(hot)-1], gas.sat_T[end]
        logp_1, logp_2 = gas.sat_P[first(hot)-1], 9.0       # log10(p/Pa)
        @. gas.sat_P[hot] = logp_1 + (logp_2 - logp_1) * (gas.sat_T[hot] - t_1) / (t_2 - t_1)
        return nothing
    end

    """
    **Get gas saturation pressure for a given temperature.**

    If the temperature is above the critical point, then a large value
    is returned.

    Arguments:
    - `gas::Gas_t`              the gas struct to be used
    - `t::Float64`              temperature [K]

    Returns:
    - `p::Float64`              saturation pressure [Pa]
    """
    function get_Psat(gas::Gas_t, t::Float64)::Float64

        # Handle stub cases
        if gas.stub
            return BIGFLOAT
        end
        if gas.no_sat
            return BIGFLOAT
        end

        # Above critical point. In practice, a check for this should be made
        #    before any attempt to evaluate this function.
        if t > gas.T_crit + 1.0e-5
            return BIGFLOAT
        end

        # Get value from interpolator
        return 10.0 ^ gas.sat_I(t)
    end
    export get_Psat

    """
    **Get gas dew point temperature for a given partial pressure.**

    If the pressure is below the critical point pressure, then T_crit is returned.
    This function is horrendous, and should be avoided at all costs.

    Arguments:
    - `gas::Gas_t`              the gas struct to be used
    - `p::Float64`              pressure [Pa]

    Returns:
    - `t::Float64`              dew point temperature [K]
    """
    function get_Tdew(gas::Gas_t, p::Float64)::Float64

        # Handle stub case
        if gas.stub
            return 0.0
        end

        p = log10(p)

        # Find closest value in array
        i::Int64 = argmin(abs.(gas.sat_P .- p))
        return min(gas.sat_T[i], gas.T_crit)
    end
    export get_Tdew

    """
    **Check if pressure-temperature coordinate is within the vapour regime.**

    Returns true if p < p_sat and t < t_crit.
    Also returns true if no phase-change data are available for this gas.

    This function performs the saturation check in log10 pressure, and applies small
    numerical tolerance on the inequality so that exactly-saturated cases are
    considered to be vapours.

    Arguments:
    - `gas::Gas_t`              the gas struct to be used
    - `t::Float64`              temperature [K]
    - `p::Float64`              partial pressure [Pa]
    - `phs_εlogp::Float64`      tolerance for log10(pressure) inequality comparison

    Returns:
    - `vapour::Bool`           is within vapour regime?
    """
    function is_vapour(gas::Gas_t, t::Float64, p::Float64;
                        phs_εlogp::Float64=1e-5)::Bool

        # Handle stub cases
        if gas.stub || gas.no_sat
            return true
        end

        # Above critical point?
        if t >= gas.T_crit
            return true
        end

        # Is vapour when p < p_sat (see docstring)
        # Comparison is made in log10-space with a small tolerance
        # A `phs_εlogp>0` means that super-saturated pressures are considered to be vapour
        # A `phs_εlogp<0` means that sub-saturated pressures are considered to be vapour
        return log10(p) - phs_εlogp < gas.sat_I(t)
    end
    export is_vapour

    """
    **Get gas enthalpy (latent heat) of phase change.**

    If the temperature is above the critical point, then a zero value
    is returned. Evaluates at 0 Celcius if `gas.tmp_dep=false`.

    Arguments:
    - `gas::Gas_t`              the gas struct to be used
    - `t::Float64`              temperature [K]

    Returns:
    - `h::Float64`              enthalpy of phase change [J kg-1]
    """
    function get_Lv(gas::Gas_t, t::Float64)::Float64

        # Handle stub case
        if gas.stub
            return gas.lat_H[1]
        end

        # Above critical point
        if t > gas.T_crit
            return 0.0
        end

        # Constant value
        if !gas.tmp_dep
            t = zero_celcius
        end

        # Get value from interpolator
        return gas.lat_I(t)
    end
    export get_Lv

    """
    **Get gas heat capacity for a given temperature.**

    Evaluates at 0 Celcius if `gas.tmp_dep=false`.

    Arguments:
    - `gas::Gas_t`              the gas struct to be used
    - `t::Float64`              temperature [K]

    Returns:
    - `cp::Float64`             heat capacity of gas [J K-1 kg-1]
    """
    function get_Cp(gas::Gas_t, t::Float64)::Float64

        # Handle stub case
        if gas.stub
            return gas.cap_C[1]
        end

        # Constant value
        if !gas.tmp_dep
            t = zero_celcius
        end

        # Temperature floor, since we can get weird behaviour as Cp -> 0.
        t = max(t, 0.5)

        # Get value from interpolator
        return gas.cap_I(t)
    end
    export get_Cp

    """
    **Reduced collision integral Ω(2,2)* for the Lennard-Jones 12-6 potential.**

    Empirical fit of Neufeld, Janzen & Aziz (1972), J. Chem. Phys. 57, 1100, Table I,
    without its small sinusoidal term. The fit was made over 0.3 ≤ T* ≤ 100.

    Source: https://archive.org/download/wikipedia-scholarly-sources-corpus/10.1063%252F1.100061.zip/10.1063%252F1.1678363.pdf

    Arguments:
    - `t_red::Float64`          reduced temperature T* = T / (ε/k_B)

    Returns:
    - `omega::Float64`          collision integral, dimensionless
    """
    function omega22(t_red::Float64)::Float64
        return 1.16145 / t_red^0.14874 +
               0.52487 * exp(-0.77320 * t_red) +
               2.16178 * exp(-2.43787 * t_red)
    end
    export omega22

    """
    **Get dilute-gas dynamic viscosity at a given temperature.**

    First-order Chapman-Enskog viscosity,
    `η = (5/16) sqrt(π m k_B T) / (π σ² Ω(2,2)*(T*))`, with the Lennard-Jones
    collision diameter σ and well depth ε of `_lookup_lj`.

    Gases without LJ coeffs are treated as a hard sphere. Dipole moments are ignored.

    - Chapman & Cowling (1970), The Mathematical Theory of Non-Uniform Gases
    - https://doi.org/10.1063/1.1678363 (Neufeld et al. 1972)

    Arguments:
    - `gas::Gas_t`              the gas struct to be used
    - `t::Float64`              temperature [K]

    Returns:
    - `eta::Float64`            dynamic viscosity [Pa s]
    """
    function get_Visc(gas::Gas_t, t::Float64)::Float64

        # Constant value
        if !gas.tmp_dep
            t = zero_celcius
        end

        # Temperature floor, keeping the reduced temperature positive
        t = max(t, 0.5)

        # Collision integral
        omega::Float64 = isnan(gas.lj_eps) ? 1.0 : omega22(t / gas.lj_eps)

        return 5.0/16.0 * sqrt(pi * gas.particle_m * k_B * t) /
                    (pi * gas.particle_d^2 * omega)
    end
    export get_Visc

    """
    **Get single gas thermal conductivity at a given temperature.**

    Eucken relation `k = η (c_v + (9/4) R / M)` with `c_v = c_p - R/M` and M the molar mass.

    Monatomic gases use Chapman-Enskog result `k = (15/4) (R/M) η`, which the Eucken
    relation reduces to  when `c_v = (3/2) R/M`. Dipole effects are ignored

    - Poling, Prausnitz, O'Connell (2001), The Properties of Gases and Liquids (5th ed.)
    - Watson et al. 1981, Icarus 48, 150
    - https://webbook.nist.gov/chemistry/fluid/

    Arguments:
    - `gas::Gas_t`              the gas struct to be used
    - `t::Float64`              temperature [K]

    Returns:
    - `kc::Float64`             thermal conductivity [W m-1 K-1]
    """
    function get_Kc(gas::Gas_t, t::Float64)::Float64

        # Constant value
        if !gas.tmp_dep
            t = zero_celcius
        end

        # Specific gas constant [J K-1 kg-1]
        r_spec::Float64 = R_gas / gas.mmw

        # Monatomic: translation only, independent of stub heat capacity
        if sum(values(gas.atoms)) == 1
            return get_Visc(gas, t) * 3.75 * r_spec
        end

        # Heat capacity at constant volume, bounded below by translational DOF: 3/2=1.5
        cv::Float64 = max(get_Cp(gas, t) - r_spec, 1.5 * r_spec)

        # Eucken relation (9/4 = 2.25)
        return get_Visc(gas, t) * (cv + 2.25 * r_spec)
    end
    export get_Kc


    """
    **Calculate the demixing temperature for a given pressure and H2O molar fraction.**

    Source: https://www.aanda.org/articles/aa/pdf/2025/11/aa56322-25.pdf (Appendix A).

    Arguments:
    - p::Float64            Pressure in Pa (converted to kbar internally)
    - x::Float64            Molar fraction of H2O in the mixture (0-1)

    Returns:
    - Tdemix::Float64      Demixing temperature in K
    """
    function _Tdemix_H2O(p::Float64, x::Float64)::Float64

        Pkbar::Float64 = p * 1e-8  # Pa -> kbar

        # Table A1 Coefficients
        a::Float64 = 1.2035e-4
        b::Float64 = 0.5501
        c::Float64 = 1.9163e-2
        d::Float64 = 0.4498
        e::Float64 = -6.2253e-2
        f::Float64 = 74.5041
        g::Float64 = -3.1495e-4
        h::Float64 = 5.0828e6
        i::Float64 = 4.0719

        # Fitting function
        pt1 = (a / pi) * 0.5 * (b + c * Pkbar) / ((x - d)^2.0 + (0.5 * b)^2.0)
        pt2 = e * Pkbar^3.0 + f * Pkbar^2.0 + g * Pkbar + h
        return pt1 * pt2 + i * Pkbar
    end

    """
    **Calculate the gas demixing temperature, for a given pressure and molar fraction.**

    This is a wrapper function which calls the appropriate demixing fit.

    Arguments:
    - `gas::Gas_t`          the gas struct
    - `p::Float64`          pressure [Pa]
    - `x::Float64`          molar fraction of the gas in the mixture

    Returns:
    - `Tdemix::Float64`     demixing temperature [K]
    """
    function get_Tdemix(gas::Gas_t, p::Float64, x::Float64)::Float64
        if gas.formula == "H2O"
            return _Tdemix_H2O(p, x)
        else
            return -1.0 * BIGFLOAT # always above this temperature
        end
    end
    export get_Tdemix


end
