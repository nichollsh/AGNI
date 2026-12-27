# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0

"""
**Main atmosphere module for storing model data**

This module primarily contains the `Atmos_t` struct which does most of the heavy lifting
in AGNI. There are also functions for setting up and configuring the struct.
"""
module atmosphere

    # System libraries
    using Printf
    using LinearAlgebra
    using Logging
    import Statistics
    import Interpolations: interpolate, Gridded, Linear, Flat, Line, extrapolate, Extrapolation
    import DelimitedFiles:readdlm

    # SOCRATES library
    import ..paths
    const SOCRATESjl = joinpath(paths.RAD_DIR, "julia","src","SOCRATES.jl")
    include(SOCRATESjl)

    # Local modules
    import ..phys
    import ..spectrum
    import ..consts: UNSET_STR, AGNI_VERSION, SOCVER_minimum, SMALLFLOAT, R_earth, BIGFLOAT
    import ..formulae
    import ..species
    import ..sulfur
    import ..density
    import ..aerosol_optics

    # Configuration defaults
    const CFG_surface_material::String  = "greybody"
    const CFG_albedo_s::Float64         = 0.0
    const CFG_tmp_floor::Float64        = 2.0
    const CFG_tmp_ceiling::Float64      = 2e4
    const CFG_surf_roughness::Float64   = 0.01  # [m], see https://arxiv.org/pdf/2608.21549
    const CFG_surf_windspeed::Float64   = 2.0
    const CFG_col_lat::Float64          = 0.0
    const CFG_col_lon::Float64          = 0.0
    const CFG_axial_period::Float64     = 1e9   # big default number for rotation period [s]
    const CFG_latitude::Float64         = 0.0   # relative to substellar point
    const CFG_longitude::Float64        = 0.0   # relative to substellar point
    const CFG_Kzz_kbreak::Float64       = 1e5   # m2 s-1
    const CFG_Kzz_pbreak::Float64       = 1e5   # 1 bar
    const CFG_Kzz_floor::Float64        = 0.0
    const CFG_Kzz_type::Int64           = 2
    const CFG_mlt_asymptotic::Bool      = true
    const CFG_mlt_criterion::Char       = 's'
    const CFG_tmp_magma::Float64        = 3000.0
    const CFG_skin_d::Float64           = 0.05
    const CFG_skin_k::Float64           = 2.0
    const CFG_benchmark_rt::Bool        = false
    const CFG_overlap_method::String    = "ee"
    const CFG_load_all_opacities::Bool  = true
    const CFG_target_olr::Float64       = 250.0
    const CFG_flux_int::Float64         = 0.0
    const CFG_all_channels::Bool        = true
    const CFG_flag_rayleigh::Bool       = false
    const CFG_flag_gcontinuum::Bool     = false
    const CFG_flag_aerosol::Bool        = false
    const CFG_flag_cloud::Bool          = false
    const CFG_phs_timescale::Float64    = 1e6
    const CFG_evap_efficiency::Float64  = 0.0
    const CFG_coldtrap::Bool            = true
    const CFG_rainout::Bool             = false
    const CFG_oceans::Bool              = false
    const CFG_cloud_f::Float64          = 1.0
    const CFG_cloud_r::Float64          = 1e-6 # typically ~ 1 um
    const CFG_cloud_l::Float64          = 1e-8
    const CFG_cloud_alpha::Float64      = 0.01
    const CFG_aerosol_r::Float64        = 1e-7 # typically ~100 nm
    const CFG_real_gas::Bool            = true
    const CFG_demixing::Bool            = false
    const CFG_sulfur_vapour::Bool       = false
    const CFG_chem::Bool                = false
    const CFG_thermo_functions::Bool    = true
    const CFG_use_all_gases::Bool       = false
    const CFG_use_all_vols::Bool        = false
    const CFG_check_integrity::Bool     = true
    const CFG_rfm_wn_min::Float64       = 4000.0
    const CFG_rfm_wn_max::Float64       = 4020.0
    const CFG_κ_grey_lw::Float64        = 8e-4
    const CFG_κ_grey_sw::Float64        = 2e-4
    const CFG_fastchem_floor::Float64       = 400.0
    const CFG_fastchem_maxiter_chem::Int64  = 80000
    const CFG_fastchem_maxiter_solv::Int64  = 40000
    const CFG_fastchem_xtol_chem::Float64   = 1e-3
    const CFG_fastchem_xtol_elem::Float64   = 1e-3
    const CFG_fastchem_wellmixed::Bool      = false
    const CFG_transspec_ref_tau::Float64    = 0.02
    const CFG_transspec_ref_wl::Float64     = 1.125e-6 # m
    const CFG_transspec_ref_p::Float64      = 20e-3 # 20 mbar
    const CFG_ocean_ob_frac::Float64        = 0.6
    const CFG_ocean_cs_height::Float64      = 3000.0
    const CFG_hydrograv_steps::Int64        = 2048
    const CFG_hydrograv_hilldr::Float64     = 1e-3 * R_earth
    const CFG_hydrograv_maxdr::Float64      = R_earth
    const CFG_hydrograv_mindr::Float64      = 1e-5
    const CFG_hydrograv_ming::Float64       = 1e-4
    const CFG_hydrograv_constg::Bool        = false
    const CFG_hydrograv_selfg::Bool         = true
    const CFG_hill_radius::Float64          = R_earth * 100.0

    # Variable limits and defaults
    const NLEV_minimum::Int64           = 15        # minimum allowed number of levels
    const PHS_TIMESCALE_MIN::Float64    = 0.01      # minimum phase change timescale [s]
    const SURF_ROUGHNESS_MIN::Float64   = 1e-5      # [m]
    const SURF_WINDSPEED_MIN::Float64   = 1e-5      # [m/s]
    const RP_MIN::Float64               = 1e4       # [m]
    const SKIN_D_MIN::Float64           = 1e-6      # [m]
    const SKIN_K_MIN::Float64           = 1e-6      # [W K-1 m-1]
    const COND_DISALLOWED::Array        = ["H2","He"]
    const CLOUD_MMR_FLOOR::Float64      = 1e-40     # Minimum cloud MMR if clouds present
    const AEROSOL_CUSTOM_TYPE0::Int     = 100       # Type numbers of runtime-calculated aerosols start after this
    const DROP_TYPE_WATER::Int          = 5         # Droplet type number used for water clouds in spectral files
    const T_INI_MAX::Float64            = 1500.0    # Maximum initial temperature [K]
    const PRESSURE_RATIO_MIN::Float64   = 1.0001    # minimum p_boa/p_toa ratio
    const PRESSURE_FACT_BOT::Float64    = 0.6       # Pressure factor at bottom layer
    const PRESSURE_FACT_TOP::Float64    = 0.8      # Pressure factor at top layer

    # Enum of available radiative transfer schemes
    @enum RTSCHEME RT_SOCRATES=1 RT_GREYGAS=2

    # Contains data pertaining to the atmosphere (fluxes, temperature, etc.)
    mutable struct Atmos_t

        # AGNI version used to generate this struct
        AGNI_VERSION::String

        # Track state of atmos struct
        name::String        # Name of the atmosphere (for output labelling)
        is_param::Bool      # Params have been set
        is_alloc::Bool      # Arrays have been allocated
        is_solved::Bool     # Current atmosphere state represents the result of a solver
        is_converged::Bool  # Current atmosphere state is converged
        is_out_lw::Bool     # Contains data for LW calculation
        is_out_sw::Bool     # Contains data for SW calculation

        # Directories
        ROOT_DIR::String        # path to AGNI root folder (containing agni.jl)
        OUT_DIR::String         # path to output folder
        THERMO_DIR::String      # path to thermo data
        SCATTERING_DIR::String  # path to scattering data
        REFRACTIVE_DIR::String  # path to refractive index data
        BLOBS_DIR::String       # path to binary blobs (RFM)
        FC_DIR::String          # path to fastchem install folder
        FRAMES_DIR::String      # path to frames of animation
        IO_DIR::String          # path to temporary directory, for fast I/O

        # SOCRATES objects
        SOCRATES_VERSION::String
        SOCRATES_PRECISION::String
        dimen::SOCRATES.StrDim
        control::SOCRATES.StrCtrl
        spectrum::SOCRATES.StrSpecData
        atm::SOCRATES.StrAtm
        cld::SOCRATES.StrCld
        aer::SOCRATES.StrAer
        bound::SOCRATES.StrBound
        radout::SOCRATES.StrOut
        planck::SOCRATES.StrPlanck

        # Radiation scheme
        rt_scheme::RTSCHEME             # RT scheme (1: SOCRATES, 2: Grey gas)
        benchmark::Bool                 # Benchmark RT?
        num_rt_eval::Int64              # Total number of RT evaluations
        tim_rt_eval::UInt64             # Total time spent doing RT evaluations [ns]

        # Radiation parameters
        all_channels::Bool              # Use all bands?
        spectral_file::String           # Path to spectral file
        star_file::String               # Path to star spectrum
        albedo_b::Float64               # Enforced bond albedo
        zenith_degrees::Float64         # Solar zenith angle [deg]
        toa_heating::Float64            # Derived downward shortwave radiation flux at topmost level [W m-2]
        instellation::Float64           # Solar flux at top of atmopshere [W m-2]
        s0_fact::Float64                # Scale factor to instellation (see Cronin+14)
        overlap_method::String          # Absorber overlap method to be used
        load_all_opacities::Bool        # Load all gases in the spectral file, or only those in the atmosphere
        κ_grey_lw::Float64              # LW opacity used for grey-gas scheme [m2 kg-1]
        κ_grey_sw::Float64              # SW opacity used for grey-gas scheme [m2 kg-1]

        # Spectral bands
        nbands::Int64                  # Number of spectral bands
        bands_min::Array{Float64,1}    # Lower wavelength [m]
        bands_max::Array{Float64,1}    # Upper wavelength [m]
        bands_cen::Array{Float64,1}    # Midpoint [m]
        bands_wid::Array{Float64,1}    # Width [m]

        # Transparent model?
        transparent::Bool             # Atmosphere configured to be transparent?

        # Pressure-temperature grid (with i=1 at the top of the model)
        nlev_c::Int64           # Cell centre (count)
        nlev_l::Int64           # Cell edge (count)
        p_oboa::Float64         # Pressure at bottom [Pa], original
        p_boa::Float64          # Pressure at bottom [Pa], calculated
        p_toa::Float64          # Pressure at top [Pa]
        tmp::Array{Float64,1}   # cc temperature [K]
        tmpl::Array{Float64,1}  # ce temperature [K]
        p::Array{Float64,1}     # cc pressure [Pa]
        pl::Array{Float64,1}    # ce pressure [Pa]
        r::Array{Float64,1}     # cc radius [m]
        rl::Array{Float64,1}    # ce radius [m]
        a::Array{Float64,1}     # cc net acceleration [m s-2]
        al::Array{Float64,1}    # ce net acceleration [m s-2]
        g::Array{Float64,1}     # cc gravity [m s-2]
        gl::Array{Float64,1}    # ce gravity [m s-2]
        m::Array{Float64,1}     # cc mass encl [kg]
        ml::Array{Float64,1}    # ce mass encl [kg]

        tmp_floor::Float64      # Temperature floor to prevent numerics [K]
        tmp_ceiling::Float64    # Temperature ceiling to prevent numerics [K]

        # Surface
        surface_material::String        # Surface material file path
        albedo_s::Float64               # Grey surface albedo when surface=greybody
        surf_r_arr::Array{Float64,1}    # Spectral surface spherical reflectance
        surf_e_arr::Array{Float64,1}    # Spectral surface hemispheric emissivity
        tmp_surf::Float64               # Surface brightness temperature [K]
        rp::Float64                     # surface radius [m]
        grav_surf::Float64              # surface gravity [m s-2]
        skin_d::Float64                 # skin thickness [m]
        skin_k::Float64                 # skin thermal conductivity [W m-1 K-1] (You can find reasonable values here: https://doi.org/10.1016/S1474-7065(03)00069-X)
        tmp_magma::Float64              # Mantle temperature [K]

        # Rotation
        col_lon::Float64               # longitude of column relative to substellar point [deg]
        col_lat::Float64               # latitude of column relative to substellar point [deg]
        axial_period::Float64          # axial rotation period [s], i.e. the day length

        # Gas tracking variables (incl gases which are not in spectralfile)
        gas_num::Int64                              # Number of gases
        gas_names::Array{String,1}                  # List of gas names
        gas_dat::Dict{String, species.Gas_t}           # Struct variables containing thermodynamic data for each gas

        # Chemistry and composition
        gas_vmr::Dict{String, Array{Float64,1}}     # runtime calculated VMRs in dict, (key,value) = (gas_name,array)
        gas_cvmr::Dict{String, Array{Float64,1}}    # runtime calculated VMR values after chemistry calculation, before rainout
        gas_ovmr::Dict{String, Array{Float64,1}}    # original VMR values at model initialisation
        metal_orig::Dict{String, Float64}           # input elem ratios (elem num density rel to hydrogen)
        metal_calc::Dict{String, Float64}           # calc'd elem ratios, from gas mixing ratios at surface

        # Whether each gas is reliably 'safe', in terms of the physics modelled
        gas_safe::Dict{String, Bool}

        # Condensation and evaporation aloft
        gas_sat::Dict{String, Array{Bool, 1}}       # Gas is saturated or cold-trapped in each layer?
        cond_yield::Dict{String, Array{Float64,1}}  # condensate yield [kg/m^2] at each level (can be negative, representing evaporation)
        cond_accum::Dict{String, Float64}           # condensate accumulation left after evaporation aloft (implicit surface liquid) [kg/m^2]
        condensates::Array{String, 1}               # List of condensing gases (strings)
        condense_any::Bool                          # length(condensates)>0 ?
        coldtrap::Bool                              # keep cold-trapping effect of condensation on gas mixing ratios?
        demixing::Bool                              # Include immiscible demixing of atmospheric condensates where possible.

        # Ocean tracking variables
        ocean_ini::Dict{String, Float64}    # INPUT: ocean reservoir from user [kg/m^2] - does not change
        ocean_tot::Dict{String, Float64}    # OUTPUT: ocean reservoir [kg/m^2] - after cond/evap, both from surf and aloft

        # Ocean layering variables (surface liquid layering)
        ocean_ob_frac::Float64              # INPUT: ocean basin area, as fraction of planet surface
        ocean_cs_height::Float64            # INPUT: continental shelf height [m]
        ocean_layers::Array{Tuple,1}        # OUTPUT: layer structure of surface liquids
        ocean_maxdepth::Float64             # OUTPUT: ocean depth at deepest part [m]
        ocean_areacov::Float64              # OUTPUT: fraction of planet surface covered by oceans
        ocean_topliq::String                # OUTPUT: name of top-most ocean component

        # Hydrostatic integration parameters
        hydrograv_steps::Int64              # number of steps to use when calculating heights and gravity
        hydrograv_hilldr::Float64           # maximum dz when calculating heights beyond the hill radius [m]
        hydrograv_maxdr::Float64            # maximum dz when calculating heights [m]
        hydrograv_mindr::Float64            # minimum dz when calculating heights [m]
        hydrograv_ming::Float64             # minimum allowed gravity [m/s^2]
        hydrograv_constg::Bool              # constant gravity with height?
        hydrograv_selfg::Bool               # include self-gravity of the atmosphere?

        # Hill radius
        hill_radius::Float64                # Hill radius [m] provided by PROTEUS or from stellar mass

        # Gases (only those in SOCRATES spectralfile)
        gas_soc_num::Int64                  # number of gases
        gas_soc_names::Array{String,1}      # names of each gas (as a list)

        # Layers' average properties
        real_gas::Bool                      # use real-gas equations of state where possible
        thermo_funct::Bool                  # use temperature-dependent evaluation of thermodynamic properties
        layer_ρ::Array{Float64,1}           # mass density [kg m-3]
        layer_σ::Array{Float64,1}           # mass of each layer, per unit area  [kg m-2]
        layer_μ::Array{Float64,1}           # mean molecular weight of the stored gas, see `true_mmw` [kg mol-1]
        layer_cp::Array{Float64,1}          # heat capacity at const-p [J K-1 kg-1]
        layer_kc::Array{Float64,1}          # thermal conductivity at const-p [W m-1 K-1]
        layer_Hp::Array{Float64,1}          # pressure scale height [m]
        sulfur_vapour::Bool                 # S2 stands for S2 to S8 in chemical equilibrium
        layer_n::Array{Float64,1}           # moles of true gas per mole of the stored gas, 1 without `sulfur_vapour`
        layer_δ::Array{Float64,1}           # 1 + dln(layer_n)/dln(T) at constant pressure
        layer_S2::Array{Float64,1}          # share of the sulfur atoms of the gas `S2` that is in S2
        layer_thick::Array{Float64,1}       # geometrical thickness [m]
        layer_isbound::Array{Bool,1}        # is this layer strongly bound by gravity?

        # Calculated bolometric radiative fluxes (W m-2)
        flux_int::Float64                   # Effective flux  [W m-2] for sol_type=3
        target_olr::Float64                 # Target olr [W m-2] for sol_type=4

        flux_d_lw::Array{Float64,1}         # down component, lw
        flux_u_lw::Array{Float64,1}         # up component, lw
        flux_n_lw::Array{Float64,1}         # net upward, lw

        flux_d_sw::Array{Float64,1}         # down component, sw
        flux_u_sw::Array{Float64,1}         # up component, sw
        flux_n_sw::Array{Float64,1}         # net upward, sw

        flux_d::Array{Float64,1}            # down component, lw+sw
        flux_u::Array{Float64,1}            # up component, lw+sw
        flux_n::Array{Float64,1}            # net upward, lw+sw

        # Calculated per-band radiative fluxes (W m-2)
        band_d_lw::Array{Float64,2}         # down component, lw
        band_u_lw::Array{Float64,2}         # up component, lw
        band_n_lw::Array{Float64,2}         # net upward, lw

        band_d_sw::Array{Float64,2}         # down component, sw
        band_u_sw::Array{Float64,2}         # up component, sw
        band_n_sw::Array{Float64,2}         # net upward, sw

        # Calculated per-band optical depth
        tau_band::Array{Float64,2}          # vertical (normal) optical depth per band, measured from TOA

        # Surface planck emission (incl. emissivity)
        surf_flux::Array{Float64, 1}

        # Contribution function (to outgoing flux) per-band
        contfunc_band::Array{Float64,2}     # LW only, not normalised

        # RFM line-by-line calculation
        rfm_fl::Array{Float64,1}            # upward flux [erg/(s cm2 cm-1)]
        rfm_wn::Array{Float64,1}            # wavenumber array [cm-1]
        rfm_npts::Int64                     # number of points

        # Sensible heating
        C_d::Float64                        # Turbulent exchange coefficient, to be calc'd
        surf_windspeed::Float64             # Surface wind speed [m s-1]
        surf_roughness::Float64             # Surface roughness scale [m]
        flux_sens::Float64                  # Turbulent flux [W m-2]

        # Convection
        mlt_asymptotic::Bool                # INPUT: Mixing length scales asymptotically, but ~0 near ground
        mlt_criterion::Char                 # INPUT: Stability criterion. Options: (s)chwarzschild, (l)edoux
        Kzz_pbreak::Float64                 # INPUT: Kzz break point pressure [Pa]
        Kzz_kbreak::Float64                 # INPUT: Kzz break point diffusion [m2 s-1]
        Kzz_floor::Float64                  # INPUT: Minimum Kzz value used for filling [m2 s-1]
        Kzz_power::Float64                  # INPUT: Power law index for Kzz scaling above reference point
        Kzz_type::Int64                     # INPUT: Parametrisation of Kzz
        mask_c::Array{Bool,1}               # OUT: Layers transporting convective flux
        flux_cdry::Array{Float64,1}         # OUT: Dry convective fluxes from MLT
        Kzz::Array{Float64,1}               # OUT: Eddy diffusion coefficient from MLT
        w_conv::Array{Float64,1}            # OUT: Convective velocities [m s-1]
        λ_conv::Array{Float64,1}            # OUT: Mixing lengths [m s-1]

        # Conduction
        flux_cdct::Array{Float64,1}         # Conductive flux [W m-2]

        # Phase change
        phs_timescale::Float64                # Time scale (mixed composition)
        evap_efficiency::Float64            # Base evaporation efficiency of rain (0 to 1)
        phs_wrk_df::Array{Float64,1}        # work array: flux difference
        phs_wrk_fl::Array{Float64,1}        # work array: edge fluxes
        flux_l::Array{Float64, 1}           # Latent heat energy flux [W m-2]
        mask_l::Array{Bool,1}               # Layers transporting latent heat

        # Clouds
        cloud_alpha::Float64                # Condensate cloud formation fraction
        cloud_arr_r::Array{Float64,1}       # Characteristic dimensions of condensed species [m].
        cloud_arr_l::Array{Float64,1}       # Mass mixing ratios of condensate. 0 : saturated water vapor does not turn liquid ; 1 : the entire mass of the cell contributes to the cloud
        cloud_arr_f::Array{Float64,1}       # Total cloud area fraction in layers. 0 : clear sky cell ; 1 : the cloud takes over the entire area of the Cell
        cloud_val_r::Float64                # \
        cloud_val_l::Float64                #  |-> Default scalar values to above arrays
        cloud_val_f::Float64                # /

        # Parametrised aerosols
        aerosol_arr_l::Dict{String, Array{Float64,1}}  # Aerosol mass mixing ratio profiles [kg/kg]
        aerosol_arr_r::Dict{String, Array{Float64,1}}  # Aerosol particle size profiles [m]
        aerosol_val_r::Float64                         # Default particle size for aerosol species, if not specified in array
        aerosol_setby::Dict{String, String}            # Dict of how each aerosol is set (e.g. "value", "S8", "H2O", etc.)
        aerosol_names::Array{String,1}                 # Map SOCRATES index (int) to name (string)
        aerosol_relhumid::Float64                      # Mean relative humidity used by moist aerosol schemes [0,1]
        aerosol_phase_num::Int64                       # Number of phase-function moments retained when averaging
        aerosol_method::Dict{String, String}           # How optical properties are obtained for each aerosol ("mon" or "mie")
        aerosol_optics::Dict{String, Dict{String,Any}} # Mie parameters for aerosols with method "mie" (nk_file, r_eff, sigma_g)
        aerosol_custom_types::Dict{Int, String}        # Map type number to name, for aerosols with runtime-calculated properties
        aerosol_band_props::Dict{String, Matrix{Float64}} # Band-averaged k_abs [m2 kg-1], k_sca [m2 kg-1], g for "mie" aerosols

        # Deep atmospheric heating
        deepheat_norm_method::String    # Normalisation method for deep heating (pressure or mass)
        deepheat_Pmid::Float64          # Deposition pressure centre [Pa]
        deepheat_Pwid::Float64          # Width of Gaussian in log-pressure space [logPa]
        deepheat_domain::String         # Method for treating deep heating below the model domain (clamp or boundary_flux)
        deepheat_power_mode::String     # Method for setting total flux (off, rel, or abs)
        deepheat_flux_rel::Float64      # Total heating as fraction of instellation, used when `power_mode="rel"`.
        deepheat_flux_abs::Float64      # Total heating flux [W m-2], used when `power_mode="abs"`.
        flux_deep::Array{Float64,1}     # Deep heating flux at cell edges [W m-2] # should add at lw flux level

        # Total energy flux
        flux_dif::Array{Float64,1}      # Flux lost at each level [W m-2] (positive is heating up)
        flux_tot::Array{Float64,1}      # Total upward-directed flux at cell edges [W m-2]

        # Heating rate felt at each level [K/day]
        heating_rate::Array{Float64,1}

        # Diagnostic profiles
        timescale_conv::Array{Float64,1}    # Convective timescale [s], NaN if not computed
        timescale_rad::Array{Float64,1}     # Radiative timescale [s], NaN if not computed
        timescale_cond::Array{Float64,1}    # Conductive timescale [s], NaN if not computed
        diagnostic_Ra::Array{Float64,1}     # Rayleigh number at each layer

        # Exobase diagnostic (mean free path equals scale height)
        exobase_p::Float64              # pressure [Pa], set to TOA when above domain
        exobase_r::Float64              # radius [m], set to TOA when above domain
        exobase_tmp::Float64            # temperature [K], set to TOA when above domain
        exobase_in_domain::Bool         # whether the exobase lies within the modelled column

        # FastChem equilibrium chemistry
        flag_fastchem::Bool             # Fastchem enabled?
        fastchem_floor::Float64         # Minimum temperature allowed to be sent to FC
        fastchem_maxiter_chem::Int64    # Maximum FC iterations (chemistry)
        fastchem_maxiter_solv::Int64    # Maximum FC iterations (internal solver)
        fastchem_xtol_chem::Float64     # FC solver tolerance (chemistry)
        fastchem_xtol_elem::Float64     # FC solver tolerance (elemental)
        fastchem_exec::String           # Path to executable
        fastchem_work::String           # Path to working directory
        fastchem_conf::String           # Path to input config file
        fastchem_elem::String           # Path to input metallicities file
        fastchem_prof::String           # Path to input T(p) profile
        fastchem_chem::String           # Path to output gas composition
        fastchem_cond::String           # Path to output condensate phases
        fastchem_moni::String           # Path to output monitor file
        fastchem_wellmixed::Bool        # True: perform chemistry at Tsurf. False: do 1D profile.

        # RFM radiative transfer
        flag_rfm::Bool                  # RFM enabled?
        rfm_work::String                # Path to rfm working directory
        rfm_parfile::String             # Path to rfm parfile. If empty, do not run RFM.

        # Lines of constant optical depth
        tau_p::Array{Float64,1}         # Pressure [Pa] at tau=transspec_tau, per band
        tau_r::Array{Float64,1}         # Radius [m] at tau=transspec_tau, per band

        # Observing properties (parameters)
        transspec_ref_tau::Float64          # Optical depth at which to probe transmission
        transspec_ref_wl::Float64           # Wavelength at which to probe transmission [m]
        transspec_ref_p::Float64            # Pressure level at which to probe transmission [Pa]

        # Observing properties (calculated)
        transspec_p::Float64            # Pressure level probed in transmission [Pa]
        transspec_r::Float64            # planet radius probed in transmission [m]
        transspec_μ::Float64            # mmw probed in transmission [kg mol-1]
        transspec_tmp::Float64          # temperature probed in transmission [K]
        transspec_grav::Float64         # gravity at layer probed in transmission [m s-2]
        transspec_m::Float64            # mass [kg] enclosed by transspec_r
        transspec_rho::Float64          # bulk density [kg m-3] implied by r and m
        interior_rho::Float64           # interior density [kg m-3]
        interior_mass::Float64          # interior mass [kg]

        Atmos_t() = new()
    end

    """
    Deallocate SOCRATES arrays and mark the atmosphere as unallocated.
    """
    function deallocate!(atmos::atmosphere.Atmos_t)
        SOCRATES.deallocate_atm(     atmos.atm)

        SOCRATES.deallocate_cld(     atmos.cld)
        SOCRATES.deallocate_cld_prsc(atmos.cld)

        SOCRATES.deallocate_aer(     atmos.aer)
        SOCRATES.deallocate_aer_prsc(atmos.aer)

        SOCRATES.deallocate_bound(   atmos.bound)
        SOCRATES.deallocate_out(     atmos.radout)

        SOCRATES.deallocate_planck(  atmos.planck)

        atmos.is_alloc = false
        return nothing
    end

    """
    Check that a named parameter value lies within a valid range, logging an error if not.
    """
    function _check_range(name, val; min=nothing, max=nothing)::Bool
        if !isnothing(min) && !isnothing(max) && ((val<min) || (val>max))
            @error "$name is out of range"
            @error "    Got: $min < $val < $max"
        elseif !isnothing(min) && (val < min)
            @error "$name is too small"
            @error "    Got: $val < $min"
        elseif !isnothing(max) && (val > max)
            @error "$name is too large"
            @error "    Got: $val > $max"
        else
            return true
        end
        return false
    end

    """
    **Parse and validate the configuration of a single aerosol species.**

    Each aerosol is described by a dictionary containing a `method` key, which is either
    `"mon"` (pre-computed SOCRATES monochromatic scattering data) or `"mie"` (properties
    calculated at runtime from refractive indices using Mie theory).

    Arguments:
    - `name::String`                        name of the aerosol
    - `value`                               the configuration for this aerosol
    - `condensates::Vector{String}`         list of condensable species
    - `nk_dir::String`                      refractive index directory (setup! passes
                                            the atmosphere's; the default ignores res_dir)

    Returns:
    - `entry::Union{Dict,Nothing}`          normalised configuration, or nothing if invalid
    """
    function parse_aerosol_entry(name::String, value, condensates::Vector{String};
                                    nk_dir::String=paths.get_dir("refractive")
                                    )::Union{Dict{String,Any},Nothing}

        # Legacy flat values
        if !isa(value, AbstractDict)
            @warn "Aerosol '$name' configuration must be a table, got $(typeof(value))"
            @warn "    See AGNI documentation pages."
            return nothing
        end
        entry = Dict{String,Any}(string(k)=>v for (k,v) in value)

        # Method for determining optical properties
        if !haskey(entry, "method")
            @warn "Aerosol '$name' must specify method as either \"mon\" or \"mie\""
            return nothing
        end

        # Mie parameters
        if entry["method"] == "mie"
            # Check that all required keys are present
            for k in ("nk_file", "r_eff", "sigma_g")
                if !haskey(entry, k)
                    @error "Aerosol '$name' with method \"mie\" must specify '$k'"
                    return nothing
                end
            end

            # Check that nk_file is valid and we have density data
            if !(entry["nk_file"] in aerosol_optics.list_materials(nk_dir))
                @error "Aerosol '$name' has invalid refractive index or density: " *
                        "'$(entry["nk_file"])'"
                @error "    Available: $(join(aerosol_optics.list_materials(nk_dir), ", "))"
                nk_file = aerosol_optics.nk_path(string(entry["nk_file"]), nk_dir)
                if isfile(nk_file)
                    @error "    $nk_file exists; the material has no density in density.jl"
                elseif nk_dir == joinpath(paths.RES_DIR, "refractive")
                    @error "    Missing $nk_file; try: \$ ./src/get_data.sh refractive"
                else
                    @error "    Missing $nk_file; put it there, or unset " *
                            "AGNI_DIR_refractive, AGNI_DIR_res or [files] res_dir"
                end
                return nothing
            end
            entry["nk_file"] = String(entry["nk_file"])
            for k in ("r_eff", "sigma_g")
                if !isa(entry[k], Real) || !isfinite(entry[k])
                    @error "Aerosol '$name' $k must be a finite number"
                    return nothing
                end
                entry[k] = Float64(entry[k])
            end
            _check_range("Aerosol '$name' mean effective radius", entry["r_eff"];
                            min=1e-10, max=1.0) || return nothing
            _check_range("Aerosol '$name' radius distribution std-dev", entry["sigma_g"];
                            min=1.0, max=100.0) || return nothing
        elseif entry["method"] == "mon"
            # Don't need to do anything
        else
            @warn "Aerosol '$name' has invalid method '$(entry["method"])'; use \"mon\" or \"mie\""
            return nothing
        end


        # Mixing ratio source
        if haskey(entry, "mmr") == haskey(entry, "species")
            @warn "The abundance of aerosol '$name' is set incorrectly."
            @warn "      Specify exactly either 'mmr' or 'species' in its table."
            return nothing
        end
        if haskey(entry, "mmr")
            if !isa(entry["mmr"], Real)
                @error "Aerosol '$name' mmr must be a number"
                return nothing
            end
            entry["mmr"] = Float64(entry["mmr"])
            _check_range("Aerosol '$name' mass mixing ratio", entry["mmr"];
                            min=0.0, max=1.0) || return nothing
        else
            if !isa(entry["species"], AbstractString) || !(entry["species"] in condensates)
                @error "Aerosol '$name' is tied to '$(entry["species"])', " *
                        "but this is not in the list of condensates"
                return nothing
            end
            entry["species"] = String(entry["species"])
        end

        return entry
    end

    """
    Check that the installed SOCRATES version is acceptably recent.

    SOCRATES versions take the form of `YYMM.VV` where `YY` is the year,
    `MM` is the month, and `VV` is the minor version number.

    Arguments:
    - `atmos::Atmos_t`  the atmosphere struct instance to be used.

    Returns:
    - `accept::Bool`    whether the SOCRATES version is compatible.
    """
    function _check_socrates_version(atmos::atmosphere.Atmos_t)::Bool

        # Split into major/minor parts
        SOCRATES_req_split::Vector{String} = split(SOCVER_minimum, ".")
        SOCRATES_use_split::Vector{String} = split(atmos.SOCRATES_VERSION, ".")

        # Check syntax
        if length(SOCRATES_req_split) != 2 || length(SOCRATES_use_split) != 2
            @error "SOCRATES version string is malformed"
            @error "    Got: $(atmos.SOCRATES_VERSION)"
            return false
        end

        # Check major part
        if parse(Int64, SOCRATES_use_split[1]) < parse(Int64, SOCRATES_req_split[1])
            return false
        end

        # If major part is equal, check minor part
        if (parse(Int64, SOCRATES_use_split[1]) == parse(Int64, SOCRATES_req_split[1])) &&
           (parse(Int64, SOCRATES_use_split[2]) < parse(Int64, SOCRATES_req_split[2]))
            return false
        end

        # Otherwise, the version is acceptable
        return true
    end

    """
    **Set parameters of the atmosphere.**

    This is used to set up the struct immediately after creation. It must be
        done before `allocate!()` is called, and before any RT calculcations
        are performed.

    Arguments:
    - `atmos::Atmos_t`                  the atmosphere struct instance to be used.
    - `ROOT_DIR::String`                AGNI root directory.
    - `OUT_DIR::String`                 Output directory.
    - `spfile::String`                  path to spectral file ('grey' => use grey gas)
    - `instellation::Float64`           bolometric solar flux at the top of the atmosphere [W m-2]
    - `s0_fact::Float64`                scale factor to account for planetary rotation (i.e. S_0^*/S_0 in Cronin+14)
    - `albedo_b::Float64`               bond albedo scale factor applied to instellation in order to imitate shortwave reflection
    - `zenith_degrees::Float64`         angle of radiation from the star, relative to the zenith [degrees].
    - `tmp_surf::Float64`               effective surface temperature to provide upward longwave flux at the bottom of the atmosphere [K].
    - `gravity::Float64`                gravitational acceleration at the surface [m s-2].
    - `radius::Float64`                 planet radius at the surface [m].
    - `nlev_centre::Int64`              number of model levels.
    - `p_surf::Float64`                 total surface pressure [bar].
    - `p_top::Float64`                  total top of atmosphere pressure [bar].
    - `mf_dict::Dict`                   dictionary of VMRs in the format (key,value)=(gas,mf).
    - `mf_path::String`                 path to file containing VMRs at each level.

    Optional arguments:
    - `name::String`                    name of the atmosphere (generates name if not provided).
    - `IO_DIR::String`                  directory used for fast file operations.
    - `res_dir::String`                 folder used in place of `res/` (`[files] res_dir`).
    - `condensates`                     list of condensates (gas names).
    - `metallicities::Dict`             dictionary of elemental metallicities (mass ratio rel to hydrogen)
    - `surface_material::String`        surface material (default is "greybody", but can point to file instead).
    - `albedo_s::Float64`               grey surface albedo used when `surface_material="greybody"`.
    - `tmp_floor::Float64`              temperature floor [K].
    - `surf_roughness::Float64`         surface roughness length scale [m]
    - `surf_windspeed::Float64`         surface wind speed [m s-1].
    - `Kzz_kbreak::Float64`             reference eddy diffusion coefficient, SI units [m2 s-1]
    - `Kzz_pbreak::Float64`             reference pressure for Kzz break point [Pa]
    - `Kzz_floor::Float64`              minimum Kzz value used for filling [m2 s-1]
    - `Kzz_type::Int64`                 parametrisation of Kzz. Options: 1 (constant), 2 (MLT wl), 3 (MLT Fc)
    - `mlt_asymptotic::Bool`            mixing length scales asymptotically, but ~0 near ground
    - `mlt_criterion::Char`             MLT stability criterion. Options: (s)chwarzschild, (l)edoux.
    - `tmp_magma::Float64`              mantle temperature [K] for sol_type==2.
    - `skin_d::Float64`                 skin thickness [m].
    - `skin_k::Float64`                 skin thermal conductivity [W m-1 K-1].
    - `overlap_method::String`          gaseous overlap scheme (ro: rand overlap, ee: equiv extinct, rorr: ro+resort+rebin).
    - `load_all_opacities::Bool`        load all gases in the spectral file into SOCRATES, rather than only the gases in the atmosphere (always true with use_all_gases or use_all_vols).
    - `target_olr::Float64`             target OLR [W m-2] for sol_type==4.
    - `flux_int::Float64`               planet's internal flux for sol_type==3.
    - `all_channels::Bool`              use all channels available for RT?
    - `flag_rayleigh::Bool`             include rayleigh scattering?
    - `flag_gcontinuum::Bool`           include generalised continuum absorption?
    - `flag_aerosol::Bool`              include aerosols?
    - `aerosol_species::Dict`           aerosols MMR values or associated condensates
    - `flag_cloud::Bool`                include clouds?
    - `phs_timescale::Float64`          phase change timescale [s]
    - `evap_efficiency::Float64`        re-evaporatione efficiency compared to saturating amount
    - `coldtrap::Bool`                  keep the cold-trapping effect of condensation on gas mixing ratios
    - `real_gas::Bool`                  use real gas EOS where possible
    - `sulfur_vapour::Bool`             S2 stands for S2 to S8 in chemical equilibrium
    - `thermo_functions::Bool`          use temperature-dependent thermodynamic properties
    - `use_all_gases::Bool`             store information on all supported gases, incl those not provided in cfg
    - `use_all_vols::Bool`              store information on all supported VOLATILE gases, neglecting rock vapours
    - `check_integrity::Bool`           confirm integrity of thermo files using their checksum
    - `κ_grey_lw::Float64`              gas opacity when using grey-gas RT scheme, longwave
    - `κ_grey_sw::Float64`              gas opacity when using grey-gas RT scheme, shortwave
    - `fastchem_work::String`           working directory for fastchem
    - `fastchem_floor::Float64`         temperature floor on profile provided to fastchem
    - `fastchem_maxiter_chem::Float64`  maximum chemical iterations allowed by fastchem
    - `fastchem_maxiter_solv:Float64`   maximum solver iterations allowed by fastchem
    - `fastchem_xtol_chem::Float64`     solution tolerance required of fastchem (chemical)
    - `fastchem_xtol_elem::Float64`     solution tolerance required of fastchem (elemental)
    - `rfm_parfile::String`             path to HITRAN-formatted .par file provided to RFM
    - `transspec_ref_tau::Float64`      vertical (normal) optical depth used to define the photosphere
    - `transspec_ref_wl::Float64`       wavelength used to define photosphere [m]
    - `transspec_ref_p::Float64`        pressure level used to define photosphere [bar]
    - `ocean_ob_frac::Float64`          ocean basin area, as fraction of planet surface
    - `ocean_cs_height::Float64`        continental shelf height [m]
    - `hydrograv_steps::Int64`          number of steps to use when calculating heights and gravity
    - `hydrograv_maxdr::Float64`        maximum step size to use when calculating heights [m]
    - `hydrograv_hilldr::Float64`       maximum step size to use beyond the Hill radius [m]
    - `hydrograv_mindr::Float64`        minimum step size to use when calculating heights [m]
    - `hydrograv_ming::Float64`         minimum allowed gravity [m/s^2]
    - `hydrograv_constg::Bool`          constant gravity with height?
    - `hydrograv_selfg::Bool`           include self-gravity of the atmosphere?
    - `hill_radius::Float64`            Hill radius of the planet [m]; layers beyond this are unbound

    Returns:
        Nothing
    """
    function setup!(atmos::atmosphere.Atmos_t,
                    ROOT_DIR::String, OUT_DIR::String,
                    spfile::String,
                    instellation::Float64, s0_fact::Float64, albedo_b::Float64,
                    zenith_degrees::Float64, tmp_surf::Float64,
                    gravity::Float64, radius::Float64,
                    nlev_centre::Int64, p_surf::Float64, p_top::Float64,
                    mf_dict, mf_path::String;

                    name::String =              UNSET_STR,
                    IO_DIR::String   =          UNSET_STR,
                    res_dir::String  =          UNSET_STR,
                    condensates =               String[],
                    metallicities::Dict =       Dict{String,Float64}(),
                    surface_material::String =  CFG_surface_material,
                    albedo_s::Float64 =         CFG_albedo_s,
                    tmp_floor::Float64 =        CFG_tmp_floor,
                    tmp_ceiling::Float64 =      CFG_tmp_ceiling,
                    surf_roughness::Float64 =   CFG_surf_roughness,
                    surf_windspeed::Float64 =   CFG_surf_windspeed,
                    Kzz_kbreak::Float64 =       CFG_Kzz_kbreak,
                    Kzz_pbreak::Float64 =       CFG_Kzz_pbreak,
                    Kzz_floor::Float64 =        CFG_Kzz_floor,
                    Kzz_type::Int64 =           CFG_Kzz_type,
                    mlt_asymptotic::Bool =      CFG_mlt_asymptotic,
                    mlt_criterion::Char =       CFG_mlt_criterion,

                    tmp_magma::Float64 =        CFG_tmp_magma,
                    skin_d::Float64 =           CFG_skin_d,
                    skin_k::Float64 =           CFG_skin_k,

                    axial_period::Float64 =     CFG_axial_period,
                    latitude::Float64 =         CFG_latitude,
                    longitude::Float64 =        CFG_longitude,

                    benchmark_rt::Bool =        CFG_benchmark_rt,
                    overlap_method::String =    CFG_overlap_method,
                    load_all_opacities::Bool =  CFG_load_all_opacities,
                    target_olr::Float64 =       CFG_target_olr,
                    flux_int::Float64 =         CFG_flux_int,
                    all_channels::Bool  =       CFG_all_channels,
                    flag_rayleigh::Bool =       CFG_flag_rayleigh,
                    flag_gcontinuum::Bool =     CFG_flag_gcontinuum,
                    flag_aerosol::Bool =        CFG_flag_aerosol,
                    flag_cloud::Bool =          CFG_flag_cloud,
                    aerosol_species::Dict =     Dict{String, Union{Float64,String}}(),

                    cloud_alpha::Float64 =      CFG_cloud_alpha,
                    cloud_r::Float64 =          CFG_cloud_r,
                    cloud_l::Float64 =          CFG_cloud_l,
                    cloud_f::Float64 =          CFG_cloud_f,
                    aerosol_r::Float64 =        CFG_aerosol_r,

                    phs_timescale::Float64 =    CFG_phs_timescale,
                    evap_efficiency::Float64 =  CFG_evap_efficiency,

                    coldtrap::Bool =            CFG_coldtrap,
                    real_gas::Bool =            CFG_real_gas,
                    sulfur_vapour::Bool =       CFG_sulfur_vapour,
                    demixing::Bool =            CFG_demixing,
                    thermo_functions::Bool =    CFG_thermo_functions,
                    use_all_gases::Bool =       CFG_use_all_gases,
                    use_all_vols::Bool =        CFG_use_all_vols,
                    check_integrity::Bool =     CFG_check_integrity,

                    κ_grey_lw::Float64  =       CFG_κ_grey_lw,
                    κ_grey_sw::Float64  =       CFG_κ_grey_sw,

                    fastchem_work::String        = UNSET_STR,
                    fastchem_floor::Float64      = CFG_fastchem_floor,
                    fastchem_maxiter_chem::Int64 = CFG_fastchem_maxiter_chem,
                    fastchem_maxiter_solv::Int64 = CFG_fastchem_maxiter_solv,
                    fastchem_xtol_chem::Float64  = CFG_fastchem_xtol_chem,
                    fastchem_xtol_elem::Float64  = CFG_fastchem_xtol_elem,
                    fastchem_wellmixed::Bool     = CFG_fastchem_wellmixed,

                    rfm_parfile::String =       UNSET_STR,
                    transspec_ref_tau::Float64   = CFG_transspec_ref_tau,
                    transspec_ref_wl::Float64    = CFG_transspec_ref_wl,
                    transspec_ref_p::Float64     = CFG_transspec_ref_p,

                    ocean_ob_frac::Float64 =    CFG_ocean_ob_frac,
                    ocean_cs_height::Float64 =  CFG_ocean_cs_height,

                    hydrograv_steps::Int64 =       CFG_hydrograv_steps,
                    hydrograv_maxdr::Float64 =     CFG_hydrograv_maxdr,
                    hydrograv_hilldr::Float64 =    CFG_hydrograv_hilldr,
                    hydrograv_mindr::Float64 =     CFG_hydrograv_mindr,
                    hydrograv_ming::Float64 =      CFG_hydrograv_ming,
                    hydrograv_constg::Bool =       CFG_hydrograv_constg,
                    hydrograv_selfg::Bool =        CFG_hydrograv_selfg,
                    hill_radius::Float64 =         CFG_hill_radius
                    )::Bool

        # Say hello
        @info  "Setting up a new atmosphere struct"
        atmos.AGNI_VERSION = AGNI_VERSION
        @debug "AGNI VERSION = "*AGNI_VERSION

        # Set as not allocated
        atmos.is_alloc = false
        atmos.is_param = false
        atmos.is_solved = false
        atmos.is_converged = false

        # -------------------------
        # Directories
        # -------------------------

        # Set name of atmosphere
        name = strip(name)
        if (name == UNSET_STR) || isempty(name)
            atmos.name = bytes2hex(rand(UInt8, 4))
        else
            atmos.name = name
        end
        @debug "Struct name: '$(atmos.name)'"

        # Set AGNI root directory
        atmos.ROOT_DIR = abspath(ROOT_DIR)
        if !isfile(joinpath(atmos.ROOT_DIR,"agni.jl"))
            @error "Cannot find `agni.jl` in the root directory provided"
            @error "     ROOT_DIR=$(atmos.ROOT_DIR)"
            return false
        end

        # Locate data directories, logging each one an override moved out of res/
        res = (res_dir == UNSET_STR || isempty(strip(res_dir))) ? nothing :
              abspath(strip(res_dir))
        for (name, field) in (("thermodynamics", :THERMO_DIR),
                              ("scattering", :SCATTERING_DIR),
                              ("refractive", :REFRACTIVE_DIR), ("blobs", :BLOBS_DIR))
            dir, via = paths.resolve_dir(name; res=res)
            setfield!(atmos, field, dir)
            isnothing(via) && continue
            @info "Using $name data from $dir (set by $via)"
            isdir(dir) || @warn "The $name data directory does not exist: $dir"
        end

        # Make output directory if does not exist
        atmos.OUT_DIR = abspath(OUT_DIR)
        if !paths.is_safe_dir(atmos.OUT_DIR)
            @error "Output directory is not safe to write to!"
            @error "    Got: $(atmos.OUT_DIR)"
            return false
        end
        if !isdir(atmos.OUT_DIR) && !isfile(atmos.OUT_DIR)
            mkdir(atmos.OUT_DIR)
        end
        @debug "Using OUT_DIR='$(atmos.OUT_DIR)'"
        if paths.get_avail_space(atmos.OUT_DIR) < 100_000_000
            @warn "Insufficient disk space available in output directory"
        end

        # Directory used for fast I/O
        if IO_DIR == UNSET_STR
            # not set, so use output directory
            atmos.IO_DIR = OUT_DIR
        else
            # set, user provided
            if isempty(OUT_DIR)
                @error "I/O directory cannot be an empty path"
                return false
            end
            atmos.IO_DIR = abspath(IO_DIR)
            if !isdir(atmos.IO_DIR) && !isfile(atmos.IO_DIR)
                mkdir(atmos.IO_DIR)
            end
        end
        @debug "Using IO_DIR='$(atmos.IO_DIR)'"
        if paths.get_avail_space(atmos.IO_DIR) < 100_000_000
            @warn "Insufficient disk space available in I/O directory"
        end

        # Directory used for writing animation frames
        atmos.FRAMES_DIR  =  joinpath(atmos.IO_DIR, "frames")

        # -------------------------
        # Set other parameters
        # -------------------------

        # Set parameters for benchmarking
        atmos.benchmark   = benchmark_rt
        atmos.num_rt_eval = 0
        atmos.tim_rt_eval = 0.0

        # Work out which RT scheme is going to be used
        if strip(lowercase(spfile)) == "greygas"
            atmos.rt_scheme = RT_GREYGAS
            atmos.spectral_file = "greygas"
            @info "Using grey-gas radiative transfer scheme"

            # Dummy values for SOCRATES
            atmos.SOCRATES_PRECISION = UNSET_STR
            atmos.SOCRATES_VERSION = "0000"

            # check options
            if flag_rayleigh || flag_cloud || flag_aerosol
                @error "Scattering not supported by grey-gas RT scheme!"
                @error "    In this case, disable rayleigh scattering, aerosols, and clouds"
                return false
            end

        else
            atmos.rt_scheme = RT_SOCRATES
            atmos.spectral_file = abspath(spfile)

            @debug "Using SOCRATES at $(paths.RAD_DIR)"

            # Check SOCRATES is present
            if !isdir(paths.RAD_DIR) || !isfile(joinpath(paths.RAD_DIR,"version"))
                @error "SOCRATES is not found in the specified directory!"
                @error "    Got: $(paths.RAD_DIR)"
                return false
            end

            # Get SOCRATES version
            atmos.SOCRATES_VERSION = spectrum.get_socrates_version(paths.RAD_DIR)
            @debug "SOCRATES VERSION = "*atmos.SOCRATES_VERSION

            # Get SOCRATES precision
            atmos.SOCRATES_PRECISION = spectrum.get_socrates_precision(SOCRATES)

            # Check SOCRATES version is valid
            if !_check_socrates_version(atmos)
                @error "SOCRATES is out of date and cannot be used!"
                @error "    found at: $(paths.RAD_DIR)"
                @error "    version:  "*atmos.SOCRATES_VERSION
                return false
            end
        end

        # --------------------------------------
        # Allocate arrays
        # --------------------------------------


        # Allocate SOCRATES structs
        atmos.dimen =       SOCRATES.StrDim()
        atmos.control =     SOCRATES.StrCtrl()
        atmos.spectrum =    SOCRATES.StrSpecData()
        atmos.atm =         SOCRATES.StrAtm()
        atmos.cld =         SOCRATES.StrCld()
        atmos.aer =         SOCRATES.StrAer()
        atmos.bound =       SOCRATES.StrBound()
        atmos.radout =      SOCRATES.StrOut()
        atmos.planck =      SOCRATES.StrPlanck()

        atmos.all_channels =    all_channels
        atmos.overlap_method =  overlap_method

        # All gases are loaded when chemistry is used (use_all_gases or use_all_vols)
        atmos.load_all_opacities = load_all_opacities || use_all_gases || use_all_vols

        atmos.demixing      = demixing
        atmos.real_gas      =   real_gas
        atmos.sulfur_vapour =   sulfur_vapour
        atmos.thermo_funct  =   thermo_functions
        atmos.coldtrap      =   coldtrap

        atmos.tmp_floor =       max(1,tmp_floor)
        atmos.tmp_ceiling =     tmp_ceiling
        if atmos.tmp_ceiling <= atmos.tmp_floor+100
            @warn "The temperature limits provided are probably invalid"
            @warn "    Got: tmp_floor   = $(atmos.tmp_floor) K"
            @warn "    Got: tmp_ceiling = $(atmos.tmp_ceiling) K"
        end

        atmos.nlev_c         =  nlev_centre
        atmos.nlev_l         =  atmos.nlev_c + 1
        _check_range("Number of levels", atmos.nlev_c; min=NLEV_minimum) || return false

        atmos.tmp_surf =        max(tmp_surf, atmos.tmp_floor)
        atmos.grav_surf =       max(1.0e-7, gravity)
        atmos.surface_material= surface_material
        atmos.albedo_s =        max(min(albedo_s, 1.0 ), 0.0)
        atmos.albedo_b =        max(min(albedo_b,1.0), 0.0)
        atmos.zenith_degrees =  min(zenith_degrees, 89.9)
        _check_range("Zenith angle", atmos.zenith_degrees; min=0.0, max=90.0) || return false
        atmos.instellation =    instellation
        _check_range("Instellation", atmos.instellation; min=0) || return false
        atmos.s0_fact =         s0_fact
        _check_range("Stellar s0 factor", atmos.s0_fact; min=0, max=1) || return false

        atmos.toa_heating =     calc_toa_heating(atmos)

        atmos.flux_int =        flux_int
        atmos.target_olr =      max(1.0e-10, target_olr)

        atmos.phs_timescale =   phs_timescale
        atmos.evap_efficiency = evap_efficiency
        _check_range("Evaporation efficiency", atmos.evap_efficiency; min=0, max=1) || return false

        atmos.κ_grey_lw = κ_grey_lw
        _check_range("Grey LW opacity", atmos.κ_grey_lw; min=0) || return false
        atmos.κ_grey_sw = κ_grey_sw
        _check_range("Grey SW opacity", atmos.κ_grey_sw; min=0) || return false

        atmos.Kzz_pbreak =      max(1.0, Kzz_pbreak)
        atmos.Kzz_kbreak =      max(0.0, Kzz_kbreak)
        atmos.Kzz_floor =       max(0.0, Kzz_floor)
        atmos.Kzz_power =       -0.4
        atmos.Kzz_type =        Kzz_type
        atmos.mlt_asymptotic =  mlt_asymptotic
        atmos.mlt_criterion =   mlt_criterion

        atmos.surf_roughness = surf_roughness
        _check_range("Surface roughness", atmos.surf_roughness; min=SURF_ROUGHNESS_MIN) || return false
        atmos.surf_windspeed = surf_windspeed
        _check_range("Surface windspeed", atmos.surf_windspeed; min=SURF_WINDSPEED_MIN) || return false
        atmos.C_d =  0.001  # placeholder, will be overwritten

        if atmos.real_gas && (atmos.mlt_criterion == 'l')
            @warn "Ledoux criterion not self-consistently supported for real gases"
        end
        if !(atmos.mlt_criterion in ['s','l'])
            @error "Invalid choice for mlt_criterion: '$(atmos.mlt_criterion)'"
            @error "    Valid options:"
            @error "        's' = Schwarzschild criterion (neglects composition gradients)"
            @error "        'l' = Ledoux criterion (accounts for mean molecular weight gradients)"
            return false
        end

        atmos.tmp_magma =  max(atmos.tmp_floor, tmp_magma)
        atmos.skin_d = skin_d
        _check_range("Surface CBL thickness", atmos.skin_d; min=SKIN_D_MIN) || return false
        atmos.skin_k = skin_k
        _check_range("Surface CBL conductivity", atmos.skin_k; min=SKIN_K_MIN) || return false

        # pressure boundaries
        atmos.p_toa = p_top * 1.0e5 # Convert bar -> Pa
        atmos.p_boa = p_surf * 1.0e5
        if atmos.p_toa > atmos.p_boa
            @error "Top pressure must be less than surface pressure"
            @error "    p_toa = $(atmos.p_toa/1e5) bar"
            @error "    p_boa = $(atmos.p_boa/1e5) bar"
            return false
        end
        atmos.p_oboa = atmos.p_boa

        # hydrostatic integration parameters
        atmos.hydrograv_steps = hydrograv_steps
        _check_range("Hydrostatic integration steps", atmos.hydrograv_steps; min=2, max=1e5) || return false
        atmos.hydrograv_maxdr = hydrograv_maxdr
        _check_range("Hydrostatic integration max step size", atmos.hydrograv_maxdr; min=1e-9, max=1e9) || return false
        atmos.hydrograv_hilldr = hydrograv_hilldr
        _check_range("Hydrostatic integration max step size beyond Hill radius", atmos.hydrograv_hilldr; min=1e-9, max=1e9) || return false
        atmos.hydrograv_mindr = hydrograv_mindr
        _check_range("Hydrostatic integration min step size", atmos.hydrograv_mindr; min=1e-9, max=1e9) || return false
        atmos.hydrograv_ming = hydrograv_ming
        _check_range("Hydrostatic integration min gravity", atmos.hydrograv_ming; min=0.0) || return false
        atmos.hydrograv_constg = hydrograv_constg
        atmos.hydrograv_selfg = hydrograv_selfg

        # hill radius is reasonable
        atmos.hill_radius = hill_radius
        _check_range("Hill radius", atmos.hill_radius; min=1.0) || return false

        # interior radius
        atmos.rp = radius
        _check_range("Planet surface radius", atmos.rp; min=RP_MIN) || return false

        # rotation
        atmos.axial_period = axial_period
        _check_range("Axial period", atmos.axial_period; min=0.0) || return false
        atmos.col_lat = latitude
        _check_range("Latitude", atmos.col_lat; min=-90.0, max=90.0) || return false
        atmos.col_lon = longitude
        _check_range("Longitude", atmos.col_lon; min=0, max=360.0) || return false

        # reference observables
        atmos.transspec_ref_p = transspec_ref_p * 1.0e5 # Convert bar -> Pa
        _check_range("Reference pressure [Pa] for transmission spectrum",
                        atmos.transspec_ref_p; min=1e-5, max=1e10) || return false
        atmos.transspec_ref_wl = transspec_ref_wl
        _check_range("Reference wavelength [m] for transmission spectrum",
                        atmos.transspec_ref_wl; min=1e-10, max=1.0) || return false
        atmos.transspec_ref_tau = transspec_ref_tau
        _check_range("Reference optical depth for transmission spectrum",
                        atmos.transspec_ref_tau; min=1e-10, max=1e10) || return false

        # derived statistics
        atmos.interior_mass  =  atmos.grav_surf * atmos.rp^2 / phys.G_grav
        atmos.interior_rho   =  3.0 * atmos.interior_mass / ( 4.0 * pi * atmos.rp^3)
        atmos.transspec_μ    =  0.0
        atmos.transspec_rho  =  0.0
        atmos.transspec_tmp  =  0.0
        atmos.transspec_grav =  0.0
        atmos.transspec_r    =  0.0
        atmos.transspec_p    =  atmos.transspec_ref_p
        atmos.exobase_p         = 0.0
        atmos.exobase_r         = 0.0
        atmos.exobase_tmp       = 0.0
        atmos.exobase_in_domain = false

        # absorption contributors
        atmos.control.l_gas::Bool =         true
        atmos.control.l_rayleigh::Bool =    flag_rayleigh
        atmos.control.l_continuum::Bool =   false # legacy
        atmos.control.l_cont_gen::Bool =    flag_gcontinuum
        atmos.control.l_aerosol::Bool =     flag_aerosol
        atmos.control.l_cloud::Bool =       flag_cloud
        atmos.control.l_drop::Bool =        flag_cloud
        atmos.control.l_ice::Bool  =        false
        atmos.transparent =                 false


        # Initialise temperature grid
        atmos.tmpl = zeros(Float64, atmos.nlev_l)
        atmos.tmp =  zeros(Float64, atmos.nlev_c)

        # Initialise pressure grid with current p_toa and p_boa
        generate_pgrid!(atmos)

        # Initialise grid and other arrays
        #    radii
        atmos.r             = ones(Float64, atmos.nlev_c) # radii at cell centres [m]
        atmos.rl            = ones(Float64, atmos.nlev_l) # radii at cell edges [m]
        atmos.layer_thick   = ones(Float64, atmos.nlev_c)
        #    gravity
        atmos.g             = ones(Float64, atmos.nlev_c) * atmos.grav_surf
        atmos.gl            = ones(Float64, atmos.nlev_l) * atmos.grav_surf
        #    net acceleration
        atmos.a             = ones(Float64, atmos.nlev_c)
        atmos.al            = ones(Float64, atmos.nlev_l)
        #    enclosed mass [kg]
        atmos.m             = ones(Float64, atmos.nlev_c) * atmos.interior_mass
        atmos.ml            = ones(Float64, atmos.nlev_l) * atmos.interior_mass
        #    surface density (mass of each layer per unit area [kg m-2])
        atmos.layer_σ       = ones(Float64, atmos.nlev_c)
        atmos.layer_isbound = trues(atmos.nlev_c)

        # Initialise thermodynamic properties
        atmos.layer_μ       = ones(Float64, atmos.nlev_c) # default safe value
        atmos.layer_ρ       = ones(Float64, atmos.nlev_c)
        atmos.layer_cp      = ones(Float64, atmos.nlev_c)
        atmos.layer_kc      = ones(Float64, atmos.nlev_c)
        atmos.layer_Hp      = ones(Float64, atmos.nlev_c)
        atmos.layer_n       = ones(Float64, atmos.nlev_c)
        atmos.layer_δ       = ones(Float64, atmos.nlev_c)
        atmos.layer_S2      = ones(Float64, atmos.nlev_c)

        # Initialise cloud arrays
        atmos.cloud_arr_r   = zeros(Float64, atmos.nlev_c)
        atmos.cloud_arr_l   = zeros(Float64, atmos.nlev_c)
        atmos.cloud_arr_f   = zeros(Float64, atmos.nlev_c)

        # Phase change timescales [seconds]
        atmos.phs_timescale = phs_timescale
        _check_range("Phase change timescale", atmos.phs_timescale; min=PHS_TIMESCALE_MIN) || return false

        # Evaporation efficiency
        atmos.evap_efficiency = evap_efficiency
        _check_range("Evaporation efficiency", atmos.evap_efficiency; min=0, max=1) || return false

        # Hardcoded default cloud properties
        atmos.cloud_alpha   = cloud_alpha   # [INPUT] 1% of condensed water forms substantial clouds
        atmos.cloud_val_r   = cloud_r       # [INPUT] 10 micron droplets
        atmos.cloud_val_l   = cloud_l       # [INPUT] Mass mixing ratio of water in each layer
        atmos.cloud_val_f   = cloud_f       # [INPUT] 100% of the cell "area" is cloud
        _check_range("Cloud mass mixing ratio", atmos.cloud_val_l; min=0) || return false
        _check_range("Cloud area fraction", atmos.cloud_val_f; min=0, max=1) || return false
        _check_range("Cloud particle radius", atmos.cloud_val_r; min=0) || return false
        _check_range("Cloud condensation efficiency", atmos.cloud_alpha; min=0, max=1) || return false

        # Aerosol parameters
        atmos.aerosol_phase_num = 1             # [INPUT] number of phase-function moments
        atmos.aerosol_relhumid  = 0.0           # [INPUT] relative humidity used by moist aerosol schemes
        atmos.aerosol_val_r = aerosol_r         # [INPUT] default particle size for aerosol species
        atmos.aerosol_arr_l = Dict{String, Array{Float64,1}}() # list of MMR profiles
        atmos.aerosol_arr_r = Dict{String, Array{Float64,1}}() # list of particle size profiles
        atmos.aerosol_setby = Dict{String, String}() # dictionary of how each aerosol is set (e.g. "value", "S8", "H2O", etc.)
        atmos.aerosol_names = String[] # list of species names, in same order as spectral file
        atmos.aerosol_method = Dict{String, String}()
        atmos.aerosol_optics = Dict{String, Dict{String,Any}}()
        atmos.aerosol_custom_types = Dict{Int, String}()
        atmos.aerosol_band_props = Dict{String, Matrix{Float64}}()
        for (k, v) in aerosol_species
            k = lowercase(k)
            if haskey(atmos.aerosol_arr_l, k)
                @error "Duplicated aerosol: $k"
                return false
            end

            # parse and validate entry
            entry = parse_aerosol_entry(k, v, condensates; nk_dir=atmos.REFRACTIVE_DIR)
            isnothing(entry) && return false
            atmos.aerosol_method[k] = entry["method"]
            if entry["method"] == "mie"
                atmos.aerosol_optics[k] = Dict{String,Any}(
                                            "nk_file" => entry["nk_file"],
                                            "r_eff"   => entry["r_eff"],
                                            "sigma_g" => entry["sigma_g"])
            end
            v = haskey(entry, "species") ? entry["species"] : entry["mmr"]

            # set to zero for now (true values will be set elsewhere)
            atmos.aerosol_arr_l[k] = zeros(Float64, atmos.nlev_c)
            atmos.aerosol_arr_r[k] = zeros(Float64, atmos.nlev_c)
            push!(atmos.aerosol_names, UNSET_STR) # set in allocate!

            # MMR profile tied to condensate or set by value?
            if isa(v, String)
                # interpret as condensate name
                if !(v in condensates)
                    @error "Aerosol '$k' is tied to '$v', but $v is not in the list of condensates"
                    return false
                end
                @debug "Aerosol '$k' to be associated with species '$v'"
                set_aerosol!(atmos, k, 0.0)
                atmos.aerosol_setby[k] = v
            else
                # interpret as MMR value
                v = Float64(v)
                _check_range("Aerosol mass mixing ratio override for type $k", v; min=0.0) || return false
                @debug "Aerosol '$k' to be set by value $v"
                set_aerosol!(atmos, k, v)
                atmos.aerosol_setby[k] = "value"
            end
        end

        # Read VMRs
        if !isempty(mf_path) && !isempty(mf_dict)
            @error "VMRs provided twice"
            return false
        end
        if isempty(mf_path) && isempty(mf_dict)
            @error "VMRs not provided"
            return false
        end

        mf_source::Int64 = 1  # source for mf (0: dict, 1: file)
        if isempty(mf_path)
            mf_source = 0
        end

        # Gas variables
        atmos.gas_num   =   0                                 # number of gases
        atmos.gas_names =   Array{String}(undef, 0)           # list of names
        atmos.gas_dat =     Dict{String, species.Gas_t}()        # dict of gas data structs
        atmos.gas_vmr  =    Dict{String, Array{Float64,1}}()  # dict of VMR arrays
        atmos.gas_ovmr  =   Dict{String, Array{Float64,1}}()  # ^ backup of initial values
        atmos.gas_cvmr  =   Dict{String, Array{Float64,1}}()  # ^ backup of initial values
        atmos.gas_safe  =   Dict{String, Bool}()              # considered 'safe'?
        atmos.gas_sat  =    Dict{String, Array{Bool, 1}}()    # mask for saturation

        # Metallicities
        atmos.metal_orig =  Dict{String, Float64}()          # input metallicities rel to H
        atmos.metal_calc =  Dict{String, Float64}()          # calculated metallicities (empty for now)
        for k in keys(metallicities)
            # mass -> mole, by scaling factor mu
            atmos.metal_orig[k] = metallicities[k] * formulae.get_mmw("H") / formulae.get_mmw(k)
        end

        if haskey(atmos.metal_orig, "H") && (atmos.metal_orig["H"] != 1.0)
            @error "Cannot define metallicity of hydrogen relative to itself!"
        end

        # Phase change compositional variables
        #    condensation aloft
        atmos.condensates = Array{String}(undef, 0)           # list of condensates
        atmos.cond_yield =  Dict{String, Array{Float64,1}}()  # cond/evap yield at each layer
        atmos.cond_accum =  Dict{String, Float64}()           # sum of each yield in atmosphere
        #    ocean reservoirs
        atmos.ocean_ini =   Dict{String,Float64}()            # initial ocean reservoir [kg/m^2]
        atmos.ocean_tot =   Dict{String,Float64}()            # final ocean reservoir [kg/m^2]
        #    ocean layers
        atmos.ocean_maxdepth  = 0.0
        atmos.ocean_areacov   = 0.0
        atmos.ocean_topliq    = UNSET_STR
        atmos.ocean_layers    = Tuple[(1,UNSET_STR,0.0,0.0),]  # array of tuples


        # Dict input case
        if mf_source == 0
            @debug "Composition set by dict"
            for (key, value) in mf_dict  # store as arrays
                gas_valid = strip(key, [' ','\t','\n'])

                # Check if repeated
                if gas_valid in atmos.gas_names
                    @warn "    skipping duplicate gas $gas_valid"

                # Not repeated...
                else
                    # Store VMR
                    atmos.gas_vmr[gas_valid] = ones(Float64, atmos.nlev_c)*value
                    push!(atmos.gas_names, gas_valid)
                    atmos.gas_num += 1
                end
            end

        # CSV file case
        elseif mf_source == 1
            # check file
            if !isfile(mf_path)
                @error "Could not read VMR file '$mf_path'"
                return false
            end
            @debug "Composition set by file"

            # get header
            mf_head::String =   readline(abspath(mf_path))

            # remove comment symbol at start
            mf_head = mf_head[2:end]

            # remove whitespace
            mf_head = replace(mf_head, " " => "")

            # split by column and drop first three
            heads::Array{String,1} = split(mf_head, ",")[1:end]

            # get body
            mf_body::Array{Float64,2} = readdlm(abspath(mf_path), ',', Float64;
                                                header=false, skipstart=2)
            mf_body = transpose(mf_body)

            # set composition by interpolating with pressure array
            # the pressure array must be the first column in the file
            for li in 2:lastindex(heads)
                gas = strip(heads[li], [' ','\t','\n'])

                # Check if this gas is repeated, or contains invalid chars
                if gas in atmos.gas_names
                    @warn "VMR file contains repeated gas '$gas'"
                    continue

                elseif !occursin(r"^[[:alnum:]]*$", gas)
                    @warn "VMR file contains invalid gas '$gas'"
                    continue

                else
                    # Store with zero VMR
                    atmos.gas_vmr[gas] = zeros(Float64, atmos.nlev_c)
                    push!(atmos.gas_names, gas)
                    @debug "    added $gas"
                    atmos.gas_num += 1
                end

                # Get pressure and VMR arrays from file, fresh for each gas so that
                # the pressure-domain extension below does not leak into the next
                # gas column's (differently-sized) arrays
                arr_p::Array{Float64,1} = mf_body[1,:]
                arr_x::Array{Float64,1} = mf_body[li,:]

                # Extend loaded profile to lower pressures (prevents domain error)
                if arr_p[1] > atmos.p_toa
                    pushfirst!(arr_p,   atmos.p_toa/1.1)
                    pushfirst!(arr_x,   arr_x[1] )
                end

                # Extend loaded profile to higher pressures (prevents domain error)
                if arr_p[end] < atmos.p_boa
                    push!(arr_p, atmos.p_boa*1.1)
                    push!(arr_x, arr_x[end])
                end

                # Set up interpolator using file data
                itp = interpolate((log10.(arr_p),),arr_x, Gridded(Linear()))

                # Set values in atmos struct
                for i in 1:atmos.nlev_c
                    atmos.gas_vmr[gas][i] = itp(log10(atmos.p[i]))
                end
            end

        else
            @error "Invalid value for setting mole fraction source"
            @error "    Got mf_source=$mf_source"
            return false
        end

        # add extra gases if required
        if use_all_gases || use_all_vols
            for gas in phys.gases_standard
                # add this gas if not already included
                if !(gas in atmos.gas_names)

                    # skip vapours if user only requested all_vols
                    if !use_all_gases && (gas in phys.vaps_standard)
                        continue
                    end

                    atmos.gas_vmr[gas] = zeros(Float64, atmos.nlev_c)
                    push!(atmos.gas_names, gas)
                    atmos.gas_num += 1
                end
            end
        else
            if !isempty(atmos.metal_orig)
                @error "Must set `use_all_gases=true` if providing metallicities"
                return false
            end
        end

        # backup mixing ratios from current state
        for k in keys(atmos.gas_vmr)
            atmos.gas_ovmr[k] = deepcopy(atmos.gas_vmr[k])
            atmos.gas_cvmr[k] = deepcopy(atmos.gas_vmr[k])
        end

        # set phase change quantities for each gas
        for g in atmos.gas_names
            # layers at which it is saturated
            atmos.gas_sat[g]    = falses(atmos.nlev_c)

            # production/removal of condensate at each layer
            atmos.cond_yield[g] = zeros(Float64, atmos.nlev_c)

            # total yield of condensate from rain/evap within atmosphere
            #     to be calculated as: sum(cond_yield[g])
            atmos.cond_accum[g] = 0.0

            # amount of condensate at the surface
            atmos.ocean_ini[g]       = 0.0  # TODO: make this input from user
            atmos.ocean_tot[g]       = 0.0  # to be calculated
        end

        # Check that we actually stored some values
        if atmos.gas_num == 0
            @error "No gases were stored"
            return false
        end

        # Normalise VMRs at each level
        tot_vmr::Float64 = 0.0
        for i in 1:atmos.nlev_c
            # get total
            tot_vmr = 0.0
            for g in atmos.gas_names
                tot_vmr += atmos.gas_vmr[g][i]
            end
            # normalise to 1
            for g in atmos.gas_names
                atmos.gas_vmr[g][i] /= tot_vmr
            end
        end

        # Load gas thermodynamic data
        @info "Loading thermodynamic data"
        for g in atmos.gas_names
            atmos.gas_dat[g] = species.load_gas(atmos.THERMO_DIR, g,
                                                atmos.thermo_funct, atmos.real_gas;
                                                check_integrity=check_integrity)

            if atmos.gas_dat[g].fail
                @error "Problem when loading thermodynamic data"
                @error "    Try downloading them again and/or updating AGNI."
                return false
            end
        end

        # Sulfur vapour is stored as S2 only, and without S2 the option has no effect
        atmos.sulfur_vapour = atmos.sulfur_vapour && ("S2" in atmos.gas_names)
        if atmos.sulfur_vapour
            if any(any(atmos.gas_vmr[g] .!= 0) for g in intersect(atmos.gas_names, ("S3","S4","S5","S6","S7","S8")))
                @error "The option sulfur_vapour takes all sulfur vapour as S2. Remove S3 to S8 from the gases."
                return false
            end
            # At constant composition a rising parcel reacts as its surroundings do, so the
            #    gradient of the true molar mass is not the gradient of the Ledoux criterion
            if atmos.mlt_criterion == 'l'
                @error "The option sulfur_vapour requires the Schwarzschild criterion"
                return false
            end
            @info "Sulfur vapour S2 to S8 in equilibrium. S3 to S8 have no opacity data, so the fluxes leave out the light that they absorb."
        end

        # store condensates
        forced_dry = Set{String}()
        for c in condensates
            if atmos.gas_dat[c].stub || atmos.gas_dat[c].no_sat || (c in COND_DISALLOWED)
                push!(forced_dry, c)
            else
                push!(atmos.condensates, c)
            end
        end
        if length(forced_dry) > 0
            @debug "Some species are not allowed to condense and will be treated as dry:"
            @debug "    "*join(forced_dry,", ")
        end

        # Validate condensate names
        atmos.condense_any = length(condensates) > 0
        if atmos.condense_any
            for c in condensates
                if !(c in atmos.gas_names)
                    @error "Invalid condensate. '$c' is not in gas list"
                    return false
                end
            end
        end

        # Ocean params
        atmos.ocean_cs_height = max(0.0, ocean_cs_height)
        _check_range("Continent shelf height", atmos.ocean_cs_height; min=0) || return false
        atmos.ocean_ob_frac = ocean_ob_frac
        _check_range("Ocean basin fraction", atmos.ocean_ob_frac; min=0, max=1) || return false

        # Set initial temperature profile to a high value, but less than T_INI_MAX
        for g in atmos.gas_names
            atmos.tmpl[end] = clamp(atmos.tmpl[end], atmos.gas_dat[g].T_crit+5.0, T_INI_MAX)
            fill!(atmos.tmpl, atmos.tmpl[end])
            fill!(atmos.tmp, atmos.tmpl[end])
        end

        # Check T,P range vs EOS limits
        for g in atmos.gas_names
            if atmos.p_boa > 10^atmos.gas_dat[g].log10prs_max
                @warn "Surface pressure exceeds the valid range ($g EOS; ≥$(10^atmos.gas_dat[g].log10prs_max) Pa)"
            end
            if maximum(atmos.tmp) > atmos.gas_dat[g].tmp_max
                @warn "Temperature profile exceeds the valid range ($g EOS; ≥$(atmos.gas_dat[g].tmp_max) K)"
            end
        end

        # Fastchem directory
        atmos.flag_fastchem = false
        @debug ""
        @debug "Configuring Fastchem"
        if fastchem_work == UNSET_STR
            # default
            atmos.fastchem_work = joinpath(atmos.IO_DIR, "fastchem")  # default path
            @debug "Fastchem working dir defaulting to $(atmos.fastchem_work)"
        else
            # user-provided
            atmos.fastchem_work = abspath(fastchem_work)
            @debug "Fastchem working dir set to $(atmos.fastchem_work)"
        end
        if samefile(atmos.fastchem_work, atmos.ROOT_DIR)
            @error "FastChem working directory cannot be the AGNI root directory"
            return false
        end

        # Fastchem enabled by environment?
        if "FC_DIR" in keys(ENV)

            @debug "FastChem env has been set"

            # check fastchem installation folder
            atmos.FC_DIR = abspath(ENV["FC_DIR"])
            if !isdir(atmos.FC_DIR)
                @error "Could not find FastChem installed at FC_DIR='$(atmos.FC_DIR)'"
                @error "    Install FastChem with `\$ ./src/get_fastchem.sh`"
                return false
            end

            # check executable
            atmos.fastchem_exec = abspath(atmos.FC_DIR,"fastchem")
            atmos.flag_fastchem = isfile(atmos.fastchem_exec)
            if !atmos.flag_fastchem
                @error "Could not find fastchem executable inside '$(atmos.FC_DIR)'"
                @error "    Install FastChem with `\$ ./src/get_fastchem.sh`"
                return false
            else
                @debug "Found FastChem executable at $(atmos.fastchem_exec)"
            end

            # re-make FC working directory
            if !paths.is_safe_dir(atmos.fastchem_work)
                @error "Cannot use FastChem working directory! Got: $(atmos.fastchem_work)"
                return false
            end
            rm(atmos.fastchem_work,force=true,recursive=true)
            mkdir(atmos.fastchem_work)
        else
            @debug "FastChem env variable not set, so FC won't be available for use"
        end
        # other parameters for FC
        atmos.fastchem_wellmixed    = fastchem_wellmixed
        atmos.fastchem_floor        = fastchem_floor
        atmos.fastchem_maxiter_chem = fastchem_maxiter_chem
        atmos.fastchem_maxiter_solv = fastchem_maxiter_solv
        atmos.fastchem_xtol_chem    = fastchem_xtol_chem
        atmos.fastchem_xtol_elem    = fastchem_xtol_elem
        atmos.fastchem_conf         = joinpath(atmos.fastchem_work,"config.input")
        atmos.fastchem_elem         = joinpath(atmos.fastchem_work,"elements.dat")
        atmos.fastchem_chem         = joinpath(atmos.fastchem_work,"chemistry.dat")
        atmos.fastchem_cond         = joinpath(atmos.fastchem_work,"condensates.dat")
        atmos.fastchem_prof         = joinpath(atmos.fastchem_work,"pt.dat")
        atmos.fastchem_moni         = joinpath(atmos.fastchem_work,"monitor.dat")

        _check_range("FastChem temperature floor",    atmos.fastchem_floor; min=100.0, max=10000.0) || return false
        _check_range("FastChem chemistry tolerance",  atmos.fastchem_xtol_chem; min=1e-10, max=1.0) || return false
        _check_range("FastChem element tolerance",    atmos.fastchem_xtol_elem; min=1e-10, max=1.0) || return false
        _check_range("FastChem chemistry iterations", atmos.fastchem_maxiter_chem; min=100, max=1e7) || return false
        _check_range("FastChem solver iterations",    atmos.fastchem_maxiter_solv; min=100, max=1e7) || return false

        # RFM
        atmos.flag_rfm = !(rfm_parfile == UNSET_STR)
        atmos.rfm_work = joinpath(atmos.IO_DIR, "rfm")
        atmos.rfm_parfile = UNSET_STR
        if samefile(atmos.rfm_work, atmos.ROOT_DIR)
            @error "RFM working directory cannot be the AGNI root directory"
            return false
        end
        if atmos.flag_rfm
            atmos.rfm_parfile = abspath(rfm_parfile)
            @debug "RFM parfile set: $(atmos.rfm_parfile)"
            if !isfile(atmos.rfm_parfile)
                @error "Could not find parfile provided by user, for running RFM"
                @error "    atmos.rfm_parfile=$(atmos.rfm_parfile)"
                return false
            end

            # re-make working directory
            if !paths.is_safe_dir(atmos.rfm_work)
                @error "Cannot use RFM working directory! Got: $(atmos.rfm_work)"
                return false
            end
            rm(atmos.rfm_work,force=true,recursive=true)
            mkdir(atmos.rfm_work)
        end

        # Deep atmospheric heating (default: disabled)
        atmos.deepheat_norm_method  = "pressure"
        atmos.deepheat_Pmid         = 1e5
        atmos.deepheat_Pwid         = 1.0
        atmos.deepheat_domain       = "clamp"
        atmos.deepheat_power_mode   = "off"
        atmos.deepheat_flux_rel     = 0.0
        atmos.deepheat_flux_abs     = 0.0

        # Record that the parameters are set
        atmos.is_param = true
        atmos.is_solved = false
        atmos.is_converged = false

        @debug "Setup complete"
        return true
    end # end function setup

    """
    **Get TOA heating from atmosphere parameters.**

    Return the effective irradiation flux at the top of the atmosphere (TOA).

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be accessed

    Returns:
    - `Float64` effective TOA heating [W m-2]
    """
    function calc_toa_heating(atmos::atmosphere.Atmos_t)::Float64

        # Nightside hemisphere receives no instellation
        if atmos.zenith_degrees >= 90.0
            return 0.0
        end

        return atmos.instellation * atmos.s0_fact *
                                (1.0 - atmos.albedo_b) * cosd(atmos.zenith_degrees)
    end

    """
    **Get the solar zenith angle for a given longitude and latitude**

    Assuming tidally locked planet with coordinate system centred on subsolar point.
    Does not account for super-illumination in the twilight regions.

    Arguments:
    - `lon::Float64`    the longitude of location (degrees)
    - `lat::Float64`    the latitude of location (degrees)

    Returns:
    - `zen::Float64`    the zenith angle for the location (degrees)
    """
    function calc_zenith_angle(lon::Float64, lat::Float64)::Float64
        return acosd(cosd(lon)*cosd(lat))
    end


    """
    **Set deep atmospheric heating parameters.**

    Configures the deep heating source
    which deposits energy as a Gaussian distribution in log-pressure space.

    Arguments:
    - `atmos::Atmos_t`         the atmosphere struct instance to be used.
    - `Pmid::Float64`          deposition pressure [Pa].
    - `Pwid::Float64`          width of Gaussian in log-pressure space [logPa].
    - `flux_rel::Float64`      heating flux relative to instellation.
    - `flux_abs::Float64`      heating flux absolute [W m-2].
    - `norm_method::String`    method for normalising the Gaussian (pressure, mass).
    - `domain::String`         how to handle deposition pressures outside the domain (clamp, boundary_flux).
    - `power_mode::String`     off, or relative/absolute flux (off, rel, abs).
    - `verbose::Bool`          whether to show info messages about the configuration.

    Returns:
    - `Bool` indicating success or failure of the operation.
    """
    function set_deep_heating!(atmos::atmosphere.Atmos_t,
                                Pmid::Float64,
                                Pwid::Float64,
                                flux_rel::Float64,
                                flux_abs::Float64,
                                norm_method::String,
                                domain::String,
                                power_mode::String;
                                verbose::Bool=false
                                )::Bool

        # Fail safe mode
        atmos.deepheat_power_mode = "off"
        if power_mode == "off"
            atmos.deepheat_power_mode = "off"
            return true
        elseif !(power_mode in ("rel", "abs"))
            @error "Invalid deep heating power mode: $(power_mode)"
            return false
        end

        # Normalisation coordinate
        if !(norm_method in ("pressure", "mass"))
            @error "Invalid deep heating normalisation: $(norm_method)"
            return false
        else
            atmos.deepheat_norm_method = norm_method
        end

        # Set centre and width of Gaussian
        atmos.deepheat_Pmid = max(Pmid, 0.0)   # Pascals
        atmos.deepheat_Pwid = max(Pwid, 0.01)  # relative

        # Deposition pressure handling
        if domain == "clamp"
            atmos.deepheat_Pmid = clamp(atmos.deepheat_Pmid, atmos.p_toa, atmos.p_boa)
        elseif domain == "boundary_flux"
            # Allow P outside domain
            atmos.deepheat_Pmid = max(atmos.deepheat_Pmid, atmos.p_toa)
        else
            @error "Invalid deep heating domain treatment: $(domain)"
            return false
        end
        atmos.deepheat_domain = domain

        # Set power mode
        atmos.deepheat_power_mode = power_mode
        atmos.deepheat_flux_rel = flux_rel
        atmos.deepheat_flux_abs = flux_abs

        # Print configuration
        if verbose
            @info "Deep heating configured with power_mode=$(atmos.deepheat_power_mode)"
            if power_mode  == "rel"
                @info @sprintf("    Pmid=%.2e Pa, Pwid=%.2f, ε=%.4f",
                                atmos.deepheat_Pmid, atmos.deepheat_Pwid, flux_rel)
            elseif power_mode == "abs"
                @info @sprintf("    Pmid=%.2e Pa, Pwid=%.2f, F_total=%.4e W/m²",
                                atmos.deepheat_Pmid, atmos.deepheat_Pwid, flux_abs)
            end
            @info "    norm_method=$(atmos.deepheat_norm_method), domain=$(atmos.deepheat_domain)"
        end

        return true
    end


    """
    **Generate pressure grid.**

    Almost equally log-spaced between p_boa and p_boa. The near-boundary layers
    are smaller than they would be on an equally log-spaced grid, to avoid numerics.

    Arguments:
    - `atmos::Atmos_t`              the atmosphere struct instance to be used.
    """
    function generate_pgrid!(atmos::atmosphere.Atmos_t)

        # Ensure pressures are in bounds
        if atmos.p_boa/atmos.p_toa < PRESSURE_RATIO_MIN
            @warn "Bottom/top pressure ratio is too small"
            @debug "   Got pressure ratio bot/top = $(atmos.p_boa/atmos.p_toa)"
            atmos.p_boa = PRESSURE_RATIO_MIN * atmos.p_toa
        end

        # Allocate arrays
        atmos.p  = zeros(Float64, atmos.nlev_c)
        atmos.pl = zeros(Float64, atmos.nlev_l)

        # Top and bottom boundaries
        atmos.pl[end] = log10(atmos.p_boa)
        atmos.pl[1]   = log10(atmos.p_toa)

        # Almost-surface layer is VERY small
        atmos.pl[end-1]  = atmos.pl[end]*(1.0-1e-4)

        # Logarithmically-spaced levels above
        atmos.pl[1:end-1] .= collect(Float64, range( start=atmos.pl[1],
                                                      stop=atmos.pl[end-1],
                                                            length=atmos.nlev_l-1))

        # Shrink near-surface layers by stretching all layers above
        p_mid::Float64 = atmos.pl[end-1]*PRESSURE_FACT_BOT + atmos.pl[end-2]*(1.0-PRESSURE_FACT_BOT)
        atmos.pl[1:end-2] .= collect(Float64, range( start=atmos.pl[1],
                                                            stop=p_mid,
                                                            length=atmos.nlev_l-2))

        # Set cell-centres at midpoint of cell-edges
        atmos.p[1:end] .= 0.5 .* (atmos.pl[1:end-1] .+ atmos.pl[2:end])

        # Shrink top-most layer to avoid doing too much extrapolation
        atmos.p[1] = atmos.pl[1]*PRESSURE_FACT_TOP + atmos.p[1]*(1-PRESSURE_FACT_TOP)

        # Finally, convert arrays to actual pressure units [Pa]
        @. atmos.p  = 10.0 ^ atmos.p
        @. atmos.pl = 10.0 ^ atmos.pl

        # Ensure pressure grid is strictly decreasing (from surface upwards)
        for i in range(start=atmos.nlev_c, stop=1, step=-1)
            atmos.p[i]  = min(atmos.p[i],  atmos.pl[i+1]/PRESSURE_RATIO_MIN)
            atmos.pl[i] = min(atmos.pl[i], atmos.p[i]/PRESSURE_RATIO_MIN)
        end

        return nothing
    end


    """
    **Allocate atmosphere arrays, prepare spectral files, and final steps.**

    Will not modify spectral file if `stellar_spectrum` is an empty string.
    Will treat star as blackbody with photospheric effective temperature of `stellar_Teff`
    if the parameter `stellar_spectrum` has value of `"blackbody"`.

    Arguments:
    - `atmos::Atmos_t`             the atmosphere struct instance to be used.
    - `stellar_spectrum::String`   path to stellar spectrum csv file
    - `stellar_Teff::Float64`      star effective temperature if blackbody
    - `check_safe_gas::Bool`       require that there be at least one 'safe' gas in the mix
    """
    function allocate!(atmos::atmosphere.Atmos_t, stellar_spectrum::String;
                        stellar_Teff::Float64=-1.0,
                        check_safe_gas::Bool=true)::Bool

        @debug "Allocate atmosphere"
        if !atmos.is_param
            @error "Atmosphere struct has not been setup"
            return false
        end

        atmos.atm.n_profile = 1

        #########################################
        # spectral data
        #########################################

        if atmos.rt_scheme == RT_GREYGAS

            atmos.star_file = "_CALC_AS_BLACKBODY=$stellar_Teff"
            atmos.nbands    = 1
            atmos.bands_max = Float64[1.0,]  # m
            atmos.bands_min = Float64[1e-9,] # m
            atmos.bands_wid = atmos.bands_max - atmos.bands_min
            atmos.bands_cen = Float64[1e-6,]

            # dummy values for consistency with SOCRATES scheme
            atmos.gas_soc_names = atmos.gas_names

        elseif atmos.rt_scheme == RT_SOCRATES

            # Validate files
            if !isfile(atmos.spectral_file)
                @error "Spectral file not found"
                @error "    Got: '$(atmos.spectral_file)'"
                @error "To download, try using the `get_data.sh` script"
                @error "    e.g. to get CodenameXX: \$ ./src/get_data.sh anyspec Codename XX"
                return false
            end

            spectral_file_run::String  = joinpath([atmos.IO_DIR, "runtime.sf"])
            spectral_file_runk::String = joinpath([atmos.IO_DIR, "runtime.sf_k"])


            # Setup spectral file
            socstar::String = joinpath([atmos.IO_DIR, "socstar.dat"])
            if !isempty(stellar_spectrum)
                @debug ""
                @debug "Inserting blocks into spectral file"

                # Remove if already exists
                rm(spectral_file_run , force=true)
                rm(spectral_file_runk, force=true)

                # Wl and Fl arrays, dummy values at TOA
                wl::Array{Float64,1} = Float64[1.0, 2.0, 3.0]  # nm
                fl::Array{Float64,1} = Float64[0.0, 0.0, 0.0]  # erg s-1 cm-2 nm-1

                # Insert stellar spectrum
                if lowercase(stellar_spectrum) == "blackbody"
                    # generate blackbody spectrum
                    @debug "Inserting spectrum as blackbody with Teff=$stellar_Teff K"

                    if stellar_Teff < 1.0
                        @error "Invalid stellar photospheric temperature: $stellar_Teff K"
                        @error "    Choose a valid temperature when using blackbody spectrum"
                        return false
                    end
                    atmos.star_file = "_CALC_AS_BLACKBODY=$stellar_Teff"

                    wl, fl = spectrum.blackbody_star(stellar_Teff, atmos.instellation)
                else
                    # use spectrum on disk
                    @debug "Inserting stellar spectrum from file $stellar_spectrum"

                    if !isfile(stellar_spectrum)
                        @error "Stellar spectrum file '$(stellar_spectrum)' does not exist"
                        @error "    Try using: \$ ./src/get_data.sh stellar"
                        return false
                    end
                    atmos.star_file = abspath(stellar_spectrum)

                    wl, fl = spectrum.load_from_file(atmos.star_file)
                end

                # Check that spectrum was loaded successfully
                if (length(wl) <= 1) || (length(fl) != length(wl))
                    @error "Invalid length of stellar spectrum '$(atmos.star_file)'"
                    return false
                end

                # Write stellar spectrum to disk in format required by SOCRATES
                spectrum.write_to_socrates_format(wl, fl, socstar) || return false

                # Aerosols using pre-computed (mon) and runtime-calculated (mie) properties
                aerosol_mon = sort([s for s in keys(atmos.aerosol_arr_l)
                                        if atmos.aerosol_method[s] == "mon"])
                aerosol_mie = sort([s for s in keys(atmos.aerosol_arr_l)
                                        if atmos.aerosol_method[s] == "mie"])

                # Generate aerosol .avg data files
                aerosol_avg_files_rt::Dict = Dict{String,String}()
                if atmos.control.l_aerosol && !isempty(aerosol_mon)
                    @debug "Generating aerosol .avg files with scatter_average_90"
                    aerosol_avg_files_rt = spectrum.generate_aerosol_avg_files(
                        paths.RAD_DIR,
                        atmos.spectral_file,
                        aerosol_mon,
                        atmos.IO_DIR,
                        atmos.aerosol_phase_num,
                        socstar,
                        atmos.SCATTERING_DIR
                    )

                    # check that all files were generated successfully
                    if length(aerosol_avg_files_rt) != length(aerosol_mon)
                        @error "Failed to generate required aerosol .avg files"
                        list_available_aerosols(atmos)
                        return false
                    end
                end

                # Insert blocks into spectral file
                @debug "Inserting required blocks into runtime spectral file"
                spectrum.insert_blocks(paths.RAD_DIR,
                                        atmos.spectral_file,
                                        socstar, spectral_file_run,
                                        atmos.control.l_rayleigh,
                                        atmos.control.l_aerosol && !isempty(aerosol_mon);
                                        aerosol_avg_files=aerosol_avg_files_rt) || return false

                # Calculate properties of mie aerosols, and append them to the spectral file
                if atmos.control.l_aerosol && !isempty(aerosol_mie)
                    @info "Calculating aerosol optical properties with Mie theory"
                    bands = spectrum.read_band_edges(spectral_file_run)
                    mie_types = Int[]
                    mie_abs = Vector{Float64}[]
                    mie_sca = Vector{Float64}[]
                    mie_asy = Vector{Float64}[]
                    for (i, s) in enumerate(aerosol_mie)
                        opt = atmos.aerosol_optics[s]
                        @debug "    $s: $(opt["nk_file"]), r_eff=$(opt["r_eff"]) m, σ_g=$(opt["sigma_g"])"
                        mie_out = aerosol_optics.compute_mie_optics(
                                                    opt["nk_file"], opt["r_eff"], opt["sigma_g"],
                                                    bands, wl, fl;
                                                    nk_dir=atmos.REFRACTIVE_DIR)
                        if mie_out === false
                            @error "Failed to calculate optical properties of aerosol '$s'"
                            return false
                        end
                        k_abs, k_sca, asy, _ = mie_out
                        type_id = AEROSOL_CUSTOM_TYPE0 + i
                        atmos.aerosol_custom_types[type_id] = s
                        atmos.aerosol_band_props[s] = hcat(k_abs, k_sca, asy)
                        push!(mie_types, type_id)
                        push!(mie_abs, k_abs)
                        push!(mie_sca, k_sca)
                        push!(mie_asy, asy)
                    end
                    spectrum.append_custom_aerosols!(spectral_file_run, aerosol_mie, mie_types,
                                                        mie_abs, mie_sca, mie_asy) || return false
                end

            else
                # Stellar spectrum was not provided, which is taken to mean that
                #       the spectral file includes it already.
                if atmos.control.l_aerosol && any(values(atmos.aerosol_method) .== "mie")
                    @error "Aerosols with method \"mie\" require a stellar spectrum, " *
                            "so that their properties can be inserted into the spectral file"
                    return false
                end
                @info "Using pre-existing spectral file without modifications"
                atmos.star_file = "_ALREADY_IN_SPECTRAL_FILE"
                spectral_file_run  = atmos.spectral_file
                spectral_file_runk = atmos.spectral_file*"_k"
            end

            # Read-in spectral file path to be used at runtime
            atmos.control.spectral_file = spectral_file_run

            # Set spectrum in SOCRATES. Unless all gases are loaded, SOCRATES removes the
            #   gases that are not in the atmosphere from each band (compress_spectrum).
            soc_gases = spectrum.socrates_gas_list(SOCRATES, atmos.SOCRATES_VERSION)
            gas_select = Dict{Symbol,Any}()
            if !atmos.load_all_opacities
                soc_kwargs = Base.kwarg_decl(first(methods(SOCRATES.set_spectrum)))
                no_flag =[g for g in atmos.gas_names if (g in soc_gases) &&
                                                !(Symbol("l_"*lowercase(g)) in soc_kwargs)]
                if isempty(no_flag)
                    for g in atmos.gas_names
                        if Symbol("l_"*lowercase(g)) in soc_kwargs
                            gas_select[Symbol("l_"*lowercase(g))] = true
                        end
                    end
                else
                    @warn "SOCRATES cannot select $(join(no_flag, ", ")) when loading the " *
                            "spectral file, so all gases will be loaded"
                    atmos.load_all_opacities = true
                end
            end
            set_spectrum_kwargs = Dict{Symbol,Any}(:spectrum=>atmos.spectrum,
                                        :spectral_file=>atmos.control.spectral_file, gas_select...)
            if startswith(atmos.SOCRATES_VERSION, "24")
                set_spectrum_kwargs[:l_all_gasses] = atmos.load_all_opacities
            else
                set_spectrum_kwargs[:l_all_gases] = atmos.load_all_opacities
            end
            SOCRATES.set_spectrum(; set_spectrum_kwargs...)

            if !atmos.load_all_opacities
                # Every gas of the atmosphere that is in the spectral file must be kept
                in_file = spectrum.spectrum_gas_names(atmos.spectrum, soc_gases)
                loaded  = spectrum.absorbing_gas_names(atmos.spectrum, in_file)
                dropped = [g for g in atmos.gas_names if (g in in_file) && !(g in loaded)]
                if !isempty(dropped)
                    @error "Gases $(join(dropped, ", ")) were not loaded from the spectral file"
                    @error "    Set `load_all_opacities=true` to load all gas opacities"
                    return false
                end
                n_cont = spectrum.remove_unused_continua!(atmos.spectrum, in_file, atmos.gas_names)
                @info "Loaded $(length(loaded))/$(atmos.spectrum.Gas.n_absorb) gas opacities"
                @debug "    Removed $(atmos.spectrum.Gas.n_absorb - length(loaded)) unused gases"
                @debug "    Removed $n_cont unused continua"
            end

            # Remove temporary star file if it exists
            rm(socstar, force=true)

            #########################################
            # diagnostics
            #########################################
            atmos.control.l_actinic_flux = Bool(atmos.spectrum.Basic.l_present[2])
            atmos.control.l_photolysis_rate = atmos.spectrum.Photol.n_pathway > 0
            atmos.control.l_flux_div = atmos.spectrum.Photol.n_pathway > 0

            #########################################
            # parameters
            #########################################

            if atmos.all_channels
                n_channel = atmos.spectrum.Basic.n_band
            else
                n_channel = 1
            end

            atmos.nbands = atmos.spectrum.Basic.n_band
            atmos.bands_max = zeros(Float64, atmos.nbands)
            atmos.bands_min = zeros(Float64, atmos.nbands)
            atmos.bands_cen = zeros(Float64, atmos.nbands)
            atmos.bands_wid = zeros(Float64, atmos.nbands)

            for i in 1:atmos.nbands
                atmos.bands_min[i] = atmos.spectrum.Basic.wavelength_short[i]
                atmos.bands_max[i] = atmos.spectrum.Basic.wavelength_long[i]
            end

            @. atmos.bands_cen = 0.5 * (atmos.bands_max + atmos.bands_min)
            @. atmos.bands_wid = abs(atmos.bands_max - atmos.bands_min)

            # modules_gen/dimensions_field_cdf_ucf.f90
            npd_direction = 1                   # Maximum number of directions for radiances
            npd_layer = atmos.nlev_c            # Number of layers
            npd_column = 24                     # Maximum number of cloudy subcolumns
            npd_profile = 1

            # BRDF reflections
            npd_max_order = 101                 # Maximum order of spherical harmonics used
            npd_brdf_basis_fnc = 2              # Number of BRDF basis functions
            npd_brdf_trunc = 5                  # Order of BRDF truncation

            # prescribed aerosol optical properties
            npd_profile_aerosol_prsc = 9        # Size allocated for profiles
            npd_opt_level_aerosol_prsc = 170    # Size allocated for levels

            # prescribed cloudy optical properties
            npd_profile_cloud_prsc = 9          # Size allocated for profiles
            npd_opt_level_cloud_prsc = 170      # Size allocated for levels

            # modules_gen/dimensioms_fixed_pcf.f90
            npd_cloud_component        =  4     # Number of components of clouds.
            npd_cloud_type             =  4     # Number of permitted types of clouds.
            npd_overlap_coeff          = 18     # Number of overlap coefficients for cloud
            npd_source_coeff           =  2     # Number of coefficients for two-stream sources
            npd_region                 =  1     # Number of regions in a layer

            atmos.dimen.nd_profile                = npd_profile
            atmos.dimen.nd_flux_profile           = npd_profile
            atmos.dimen.nd_2sg_profile            = npd_profile
            atmos.dimen.nd_radiance_profile       = npd_profile
            atmos.dimen.nd_j_profile              = 1
            atmos.dimen.nd_layer                  = npd_layer
            atmos.dimen.nd_layer_clr              = npd_layer
            atmos.dimen.id_cloud_top              = 1
            atmos.dimen.nd_channel                = n_channel
            atmos.dimen.nd_column                 = npd_column
            atmos.dimen.nd_max_order              = npd_max_order
            atmos.dimen.nd_direction              = npd_direction
            atmos.dimen.nd_viewing_level          = npd_layer
            atmos.dimen.nd_brdf_basis_fnc         = npd_brdf_basis_fnc
            atmos.dimen.nd_brdf_trunc             = npd_brdf_trunc
            atmos.dimen.nd_profile_aerosol_prsc   = npd_profile_aerosol_prsc
            atmos.dimen.nd_profile_cloud_prsc     = npd_profile_cloud_prsc
            atmos.dimen.nd_opt_level_aerosol_prsc = npd_opt_level_aerosol_prsc
            atmos.dimen.nd_opt_level_cloud_prsc   = npd_opt_level_cloud_prsc
            atmos.dimen.nd_cloud_component        = npd_cloud_component
            atmos.dimen.nd_cloud_type             = npd_cloud_type
            atmos.dimen.nd_overlap_coeff          = npd_overlap_coeff
            atmos.dimen.nd_source_coeff           = npd_source_coeff
            atmos.dimen.nd_region                 = npd_region
            atmos.dimen.nd_point_tile             = 1
            atmos.dimen.nd_tile                   = 1
            atmos.dimen.nd_subcol_gen             = 1
            atmos.dimen.nd_subcol_req             = 1
            atmos.dimen.nd_aerosol_mode           = 1

            # Set to true to enable custom surface emission through the
            #   variables `planck%flux_ground(l)` and `d_planck_flux_surface`.
            # Otherwise, set by bound.flux_ground array.
            atmos.control.l_flux_ground = false

            SOCRATES.allocate_atm(  atmos.atm,   atmos.dimen, atmos.spectrum)
            SOCRATES.allocate_cld(  atmos.cld,   atmos.dimen, atmos.spectrum)
            SOCRATES.allocate_aer(  atmos.aer,   atmos.dimen, atmos.spectrum)
            SOCRATES.allocate_bound(atmos.bound, atmos.dimen, atmos.spectrum)

            # Fill with zeros - will be set inside of radtrans function at call time
            fill!(atmos.bound.flux_ground, 0.0)


            ###########################################
            # Number of profiles, and profile coordinates
            ###########################################
            atmos.atm.n_layer =     npd_layer
            atmos.atm.n_profile =   1
            atmos.atm.lat[1] =      0.0 # SOCRATES is not made aware of these two values
            atmos.atm.lon[1] =      0.0 # ^

            ###########################################
            # Range of bands
            ###########################################

            atmos.control.last_band = atmos.spectrum.Basic.n_band
            atmos.control.first_band = 1
            n_band_active = atmos.control.last_band - atmos.control.first_band + 1

            # Map spectral bands into output channels
            if ( (n_channel*floor(n_band_active/n_channel) != n_band_active)  &&
                (atmos.spectrum.Var.n_sub_band >= n_channel) )
                # Number of bands not a multiple of channels so use sub-bands
                atmos.control.l_map_sub_bands = true
            end

            SOCRATES.allocate_control(atmos.control, atmos.spectrum)

            if n_channel == 1
                atmos.control.map_channel[1:atmos.spectrum.Basic.n_band] .= 1
            elseif n_channel == atmos.spectrum.Basic.n_band
                atmos.control.map_channel[1:atmos.spectrum.Basic.n_band] .= 1:n_channel
            else
                @error "n_channel $n_channel != 1 and != $n_band_active not supported "
                return false
            end

            # Calculate the weighting for the bands.
            fill!(atmos.control.weight_band, 1.0)

            # 'Entre treatment of optical depth for direct solar flux (0/1/2)'
            # '0: no scaling; 1: delta-scaling; 2: circumsolar scaling'
            atmos.control.i_direct_tau = SOCRATES.rad_pcf.ip_direct_delta_scaling
            atmos.control.n_order_forward = 2

            ############################################
            # Check Options
            ############################################

            if atmos.control.l_rayleigh
                if !Bool(atmos.spectrum.Basic.l_present[3])
                    @error "The spectral file contains no rayleigh scattering data"
                    return false
                end
            end

            if atmos.control.l_aerosol
                if !Bool(atmos.spectrum.Basic.l_present[11])
                    @error "The spectral file contains no aerosol data"
                    return false
                end
            end

            if atmos.control.l_cloud
                if !Bool(atmos.spectrum.Basic.l_present[10])
                    @error "The spectral file contains no droplet (block 10) data"
                    @error "    Disable clouds, or use a spectral file which contains droplet data"
                    return false
                end
                i_st_water = DROP_TYPE_WATER
                if !Bool(atmos.spectrum.Drop.l_drop_type[i_st_water])
                    @error "The spectral file contains no data for droplet type $i_st_water"
                    return false
                end
                if atmos.spectrum.Drop.i_drop_parm[i_st_water] != SOCRATES.rad_pcf.ip_drop_pade_2
                    @error "Droplet type $i_st_water in the spectral file does not use the " *
                            "expected Pade parametrisation ($(SOCRATES.rad_pcf.ip_drop_pade_2))"
                    return false
                end
            end

            if atmos.control.l_gas
                if !Bool(atmos.spectrum.Basic.l_present[5])
                    @error "The spectral file contains no gaseous absorption data"
                    return false
                end
            end

            if atmos.control.l_continuum
                if !Bool(atmos.spectrum.Basic.l_present[9])
                    @error "The spectral file contains no continuum absorption data"
                    return false
                end
            end

            if atmos.control.l_cont_gen
                if !Bool(atmos.spectrum.Basic.l_present[19])
                    @error "The spectral file contains no generalised continuum absorption data"
                    return false
                end
            end


            ################################
            # Gaseous absorption
            #################################

            if atmos.overlap_method == "ro"
                # random overlap
                atmos.control.i_gas_overlap = SOCRATES.rad_pcf.ip_overlap_random

            elseif atmos.overlap_method == "ee"
                # equivalent extinction with correct scaling
                atmos.control.i_gas_overlap = SOCRATES.rad_pcf.ip_overlap_k_eqv_scl

            elseif atmos.overlap_method == "rorr"
                # random overlap with resorting and rebinning
                atmos.control.i_gas_overlap = SOCRATES.rad_pcf.ip_overlap_random_resort_rebin

            else
                @error "Invalid overlap method $(atmos.overlap_method)"
                return false
            end

            for j in atmos.control.first_band:atmos.control.last_band
                atmos.control.i_gas_overlap_band[j] = atmos.control.i_gas_overlap
            end

            # Optimise calculation when only one sub-band is used
            atmos.control.l_grey_single = true

            # Check supported gases
            atmos.gas_soc_num       = atmos.spectrum.Gas.n_absorb               # number of gases
            atmos.gas_soc_names     = spectrum.spectrum_gas_names(atmos.spectrum, soc_gases)

            # Warn user if all absorbers are condensable, which risks opacity going to zero
            loaded = spectrum.absorbing_gas_names(atmos.spectrum, atmos.gas_soc_names)
            if isempty(loaded)
                @warn "No atmosphere gases contain opacity data in the spectral file"
            elseif issubset(loaded, atmos.condensates)
                @warn "All absorbers are marked as condensable!"
                @warn "    Opacity will be zero if they all rainout of the atmosphere."
            end

        end # end socrates-only

        # VMRs are provided to SOCRATES when radtrans is called
        # For now, they are just stored inside the atmos struct

        # Metallicities provided?
        if !isempty(atmos.metal_orig)
            @info "Composition will be set by metallicity. Elem molar ratios:"
            for e in keys(atmos.metal_orig)
                @info @sprintf("    %-4s %.5f",e,atmos.metal_orig[e])
            end
        end

        # Print info on the gases, and check whether they are 'safe' or not
        gas_flags::String = ""
        g::String = ""
        @info "Allocating atmosphere with initial composition:"
        for i in 1:atmos.gas_num
            g = atmos.gas_names[i]
            gas_flags = ""
            atmos.gas_safe[g] = true

            # flag as not included in radtrans
            if (atmos.rt_scheme == RT_SOCRATES) && !(g in atmos.gas_soc_names)
                gas_flags *= "NO_OPACITY "
                atmos.gas_safe[g] = false
            end

            # flag as condensable
            if g in atmos.condensates
                gas_flags *= "COND "
                atmos.gas_safe[g] = false
            end

            # flag as containing stub thermo data
            if atmos.gas_dat[g].stub
                gas_flags *= "NO_THERMO "
                atmos.gas_safe[g] = false
            end

            # print info for this gas
            gas_flags *= String(Symbol(atmos.gas_dat[g].eos))*" "
            if !isempty(gas_flags)
                gas_flags = "($(gas_flags[1:end-1]))"
            end
            @info @sprintf("    %3d %-8s %6.2e %s", i, g, atmos.gas_vmr[g][end], gas_flags)
        end

        # There must be at least one 'safe' gas
        if !any(values(atmos.gas_safe)) && check_safe_gas
            @error "None of the supplied gases are considered 'safe'"
            @error "There must be at least one gas which satisfies criteria:"
            @error "    a) is dry, i.e. non-condensable"
            @error "    b) has opacity"
            @error "    c) has thermodynamic data"
            return false
        end

        # Calc layer properties using initial temperature profile.
        #    Can generate weird issues since the TOA temperature may be large
        #    large but pressure small, which gives it a low density. With the
        #    hydrostatic integrator, this can cause dr to blow up, especially
        #    with a low MMW gas. Should be okay as long as the T(p) provided
        #    by the user is more reasonable.
        calc_layer_props!(atmos)

        ################################
        # Aerosol processes
        #################################

        if atmos.rt_scheme == RT_SOCRATES

            SOCRATES.allocate_aer_prsc(atmos.aer, atmos.dimen, atmos.spectrum)

            # Use minimal prescribed-optics dimensions unless explicit prescribed optics are provided.
            atmos.dimen.nd_profile_aerosol_prsc   = 1
            atmos.dimen.nd_opt_level_aerosol_prsc = 1
            atmos.dimen.nd_phf_term_aerosol_prsc  = 1
            fill!(atmos.aer.n_opt_level_prsc, 1)
            fill!(atmos.aer.n_phase_term_prsc, 1)
            fill!(atmos.aer.pressure_prsc, 0.0)
            fill!(atmos.aer.absorption_prsc, 0.0)
            fill!(atmos.aer.scattering_prsc, 0.0)
            fill!(atmos.aer.phase_fnc_prsc, 0.0)

            # Initialize aerosol fields used by SOCRATES classic aerosol parametrizations.
            fill!(atmos.aer.mix_ratio, 0.0)
            fill!(atmos.aer.mean_rel_humidity, atmos.aerosol_relhumid)
            # MODE optical properties
            fill!(atmos.aer.mode_mix_ratio, 0.0)
            fill!(atmos.aer.mode_absorption, 0.0)
            fill!(atmos.aer.mode_scattering, 0.0)
            fill!(atmos.aer.mode_asymmetry, 0.0)
            atmos.aer.n_mode = 0

            for i = 1:atmos.spectrum.Dim.nd_aerosol_mr
                atmos.aer.mr_type_index[i] = i
            end

            # Configure aerosols
            #      default to no aerosol effect
            fill!(atmos.aer.mr_source, SOCRATES.rad_pcf.ip_aersrc_classic_roff)
            fill!(atmos.aer.mix_ratio, 0.0)
            #      set properties
            if atmos.control.l_aerosol
                # loop over aerosols in spectral file
                for i = 1:atmos.spectrum.Aerosol.n_aerosol_mr
                    # get name of this aerosol
                    type_id = Int64(atmos.spectrum.Aerosol.type_aerosol[i])
                    name = aerosol_type_name(atmos, type_id)

                    # store name from index (for updating aerosol profiles in the future)
                    atmos.aerosol_names[i] = name

                    # Enable aerosol
                    atmos.aer.mr_source[i] = SOCRATES.rad_pcf.ip_aersrc_classic_ron

                    # Add array if not requested by user already
                    if !haskey(atmos.aerosol_arr_l, name)
                        atmos.aerosol_arr_l[name] = zeros(Float64, atmos.nlev_c)
                        if haskey(atmos.aerosol_arr_r, name)
                            @warn "Aerosol '$name' mismatched in arrays!"
                        end
                        atmos.aerosol_arr_r[name] = zeros(Float64, atmos.nlev_c)
                    end
                end

                # warn if user has requested unsupported aerosol
                for name in keys(atmos.aerosol_arr_l)
                    if !(name in atmos.aerosol_names)
                        @warn "Requested aerosol '$name' not found in spectral file"
                        list_available_aerosols(atmos)
                    end
                end
            end

            #######################################
            # Clouds
            # see src/aux/input_cloud_cdf.f
            #######################################

            # Prescribed-optics dimensions (input_cloud_cdf: set to 1 when no .opt files are used).
            atmos.dimen.nd_profile_cloud_prsc   = 1   # number of cloud profiles with prescribed optics
            atmos.dimen.nd_opt_level_cloud_prsc = 1   # number of pressure levels for prescribed optics
            atmos.dimen.nd_phf_term_cloud_prsc  = 1   # number of prescribed phase-function terms

            if atmos.control.l_cloud
                # Cloud representation (input_cloud_cdf/set_cld): 1=homogeneous mixed phase.
                atmos.control.i_cloud_representation = SOCRATES.rad_pcf.ip_cloud_homogen

                # Vertical cloud solver option (input_cloud_cdf): max-random mixed-column treatment.
                atmos.control.i_cloud     = SOCRATES.rad_pcf.ip_cloud_mix_max

                # Cloud overlap assumption for the mixed-column solver.
                atmos.control.i_overlap   = SOCRATES.rad_pcf.ip_max_rand

                # Sub-grid condensate inhomogeneity switch (0/1 style selector in SOCRATES).
                atmos.control.i_inhom     = SOCRATES.rad_pcf.ip_homogeneous

                # Microphysical optical parametrization IDs from spectrum metadata (water and ice).
                atmos.control.i_st_water  = DROP_TYPE_WATER
                atmos.control.i_cnv_water = DROP_TYPE_WATER
                atmos.control.i_st_ice    = 11
                atmos.control.i_cnv_ice   = 11
            else
                # Disable cloud solver path entirely in SOCRATES.
                atmos.control.i_cloud = SOCRATES.rad_pcf.ip_cloud_off
            end

            SOCRATES.allocate_cld_prsc(atmos.cld, atmos.dimen, atmos.spectrum)

            # Defaults for prescribed cloud optical metadata
            atmos.cld.n_opt_level_drop_prsc       = 1       # vertical levels for droplet prescribed optics
            atmos.cld.n_phase_term_drop_prsc      = 1       # phase-function moments for droplets
            atmos.cld.n_opt_level_ice_prsc        = 1       # vertical levels for ice prescribed optics
            atmos.cld.n_phase_term_ice_prsc       = 1       # phase-function moments for ice
            fill!(atmos.cld.drop_pressure_prsc,     0.0)    # droplet optics pressure grid [Pa]
            fill!(atmos.cld.drop_absorption_prsc,   0.0)    # droplet absorption coefficient
            fill!(atmos.cld.drop_scattering_prsc,   0.0)    # droplet scattering coefficient
            fill!(atmos.cld.drop_phase_fnc_prsc,    0.0)    # droplet prescribed phase function
            fill!(atmos.cld.ice_pressure_prsc,      0.0)    # ice optics pressure grid [Pa]
            fill!(atmos.cld.ice_absorption_prsc,    0.0)    # ice absorption coefficient
            fill!(atmos.cld.ice_scattering_prsc,    0.0)    # ice scattering coefficient
            fill!(atmos.cld.ice_phase_fnc_prsc,     0.0)    # ice prescribed phase function
            atmos.cld.dp_corr_strat             =   0.0     # decorrelation scale for stratiform cloud overlap
            atmos.cld.dp_corr_conv              =   0.0     # decorrelation scale for convective cloud overlap

            # Set area, mixing ratio, and size to zero
            fill!(atmos.cld.w_cloud            , 0.0)
            fill!(atmos.cld.condensed_mix_ratio, 0.0)
            fill!(atmos.cld.condensed_dim_char , 0.0)
            if atmos.control.l_cloud
                atmos.cld.n_condensed       = 1  # one condensate component in AGNI cloud mode
                atmos.cld.type_condensed[1] = SOCRATES.rad_pcf.ip_clcmp_st_water # stratiform liquid water
                atmos.cld.n_cloud_type      = 1  # one cloud-fraction field read by RT core
                if atmos.control.i_cloud_representation == SOCRATES.rad_pcf.ip_cloud_homogen
                    # set_cld/input_cloud_cdf: homogeneous representation expects ip_cloud_type_homogen.
                    atmos.cld.i_cloud_type[1] = SOCRATES.rad_pcf.ip_cloud_type_homogen
                else
                    # for split water/ice representations this would be water-cloud type.
                    atmos.cld.i_cloud_type[1] = SOCRATES.rad_pcf.ip_cloud_type_water
                end
                atmos.cld.i_condensed_param[1] = SOCRATES.rad_pcf.ip_drop_pade_2 # optical parameterization ID
                atmos.cld.condensed_n_phf[1] = atmos.spectrum.Drop.n_phf[atmos.control.i_st_water] # available phase-function order

                # Coefficient table for selected droplet parametrization (input_cloud_cdf lines ~550-565).
                fill!(atmos.cld.condensed_param_list, 0.0)

                # Pade cloud parametrisation (see set_n_cloud_parameter.F90)
                n_cloud_parameter = 16 #  ip_drop_pade_2 (Pade approximation of the second order)

                # Set cloud parameters (see socrates_set_cld.F90, Line 275 ish)
                for j in 1:atmos.nbands
                    for k in 1:n_cloud_parameter
                        atmos.cld.condensed_param_list[k, 1, j] = atmos.spectrum.Drop.parm_list[k, j,
                                                                        atmos.cld.i_condensed_param[1]]
                    end
                end

                # Frac_cloud is the partitioning across different cloud types (sum to 1 where cloudy).
                #      this is NOT the area of the grid covered by clouds.
                # Set to zero by default
                fill!(atmos.cld.frac_cloud, 0.0)
                # Set to 1 for a single cloud type, across whole profile
                atmos.cld.frac_cloud[1,:,1] .= 1.0

            else
                # Explicitly clear cloud metadata when clouds are disabled.
                atmos.cld.n_condensed  = 0
                atmos.cld.n_cloud_type = 0

                fill!(atmos.cld.condensed_n_phf, 0)
                fill!(atmos.cld.i_condensed_param, 0)
                fill!(atmos.cld.type_condensed, 0)
                fill!(atmos.cld.i_cloud_type, 0)
                fill!(atmos.cld.frac_cloud, 0.0)
            end

            # Allocate arrays for planck function thermal emission calculator
            SOCRATES.allocate_planck(atmos.planck, atmos.dimen)

        end # end socrates only

        ###########################################
        # Surface properties
        ###########################################
        # allocate reflectance and emissivity arrays
        atmos.surf_r_arr = zeros(Float64, atmos.nbands) # spherical reflectivity
        atmos.surf_e_arr = ones(Float64, atmos.nbands)  # hemispherical emissivity

        if atmos.surface_material == "greybody"
            # grey albedo
            # Kirchoff's law: set emissivity equal to 1-albedo (spectrally)
            fill!(atmos.surf_r_arr, atmos.albedo_s)
            fill!(atmos.surf_e_arr, 1.0-atmos.albedo_s)

        else
            # spectral albedo and emissivity
            # Hapke2012: https://doi.org/10.1017/CBO9781139025683
            # Hammond2024: https://arxiv.org/abs/2409.04386

            # AGNI is flexible in accepting multiple forms of two-column surface data
            #   first column is WL in nm
            #   second column describes the optical properties 'value'
            # Options for second column:
            #    r = spherical reflectance (AKA Bond albedo), converted to e in code
            #    e = hemispherical emissivity, converted to r in code
            #    w = single scattering albedo, converted to r and e in code
            # Which of these 3 are provided must be indicated on 1st data line of file

            # reflectivity: r_hh = r_s = r0 * (1 - γ/(3+3γ) )
            # emissivity: e_h = 1- r_s
            # r0 is the diffusive reflectance = (1 − γ)/(1 + γ)
            # γ is the albedo factor = sqrt(1 − w)
            # w is the single-scattering albedo

            # try to find a matching file
            atmos.surface_material = abspath(atmos.surface_material)
            if !isfile(atmos.surface_material)
                @error "Could not find surface albedo file '$(atmos.surface_material)'"
                @error "    Get it by running: \$ ./src/get_data.sh surfaces"
                return false
            end

            # read spectral surface radiative properties from file
            (_srf_data::Array{Float64,2}, _srf_head) =
                        readdlm(atmos.surface_material, Float64; header=true, comments=true)

            _srf_w::Array{Float64, 1} = _srf_data[:,1]     # wavelength [nm]
            _srf_v::Array{Float64, 1} = _srf_data[:,2]     # value [dimensionless]

            # extrapolate to 0 wavelength with constant value
            pushfirst!(_srf_w, 0.0)
            pushfirst!(_srf_v, _srf_v[1])

            # extrapolate to large wavelength with constant value
            push!(_srf_w, 1e10)
            push!(_srf_v, _srf_v[end])

            # convert wl array from [nm] to [m]
            @. _srf_w = _srf_w / 1e9

            # sort data
            _srf_mask = sortperm(_srf_w)
            _srf_w = _srf_w[_srf_mask]
            _srf_v = _srf_v[_srf_mask]

            # create linear interpolator on the data
            _srf_i = extrapolate(interpolate((_srf_w,),_srf_v,Gridded(Linear())),Flat())

            # calculate r and e depending on what 'value' in the file actually represents
            if _srf_head[1] == "r"
                @debug "Reading surface data, spherical reflectance (r_hh, r_s)"
                for i in 1:atmos.nbands
                    atmos.surf_r_arr[i] = _srf_i(atmos.bands_cen[i])
                end
                @. atmos.surf_e_arr = 1.0 - atmos.surf_r_arr

            elseif _srf_head[1] == "e"
                @debug "Reading surface data, hemispherical emissivity (e_h)"
                for i in 1:atmos.nbands
                    atmos.surf_e_arr[i] = _srf_i(atmos.bands_cen[i])
                end
                @. atmos.surf_r_arr = 1.0 - atmos.surf_e_arr


            elseif _srf_head[1] == "w"
                @debug "Reading surface data, single scattering albedo (w)"
                γ::Float64 = 0.0
                for i in 1:atmos.nbands
                    γ = sqrt( 1 - _srf_i(atmos.bands_cen[i]) )
                    atmos.surf_r_arr[i] = (1−γ)/(1+γ) *(1 - γ/(3+3γ) )
                end
                @. atmos.surf_e_arr = 1.0 - atmos.surf_r_arr

            else
                @error "Unexpected format for surface data"
                @error "File path: $(atmos.surface_material)"
                @error "File header: $_srf_head"
                @error "Try downloading the data again using `src/get_data.sh`"
                return false
            end

            # set dummy value for the scalar variable containing the grey albedo
            atmos.albedo_s = Statistics.median(atmos.surf_r_arr)
        end


        #######################################
        # Output arrays
        #######################################
        atmos.flux_d_lw =         zeros(Float64, atmos.nlev_l)
        atmos.flux_u_lw =         zeros(Float64, atmos.nlev_l)
        atmos.flux_n_lw =         zeros(Float64, atmos.nlev_l)

        atmos.flux_d_sw =         zeros(Float64, atmos.nlev_l)
        atmos.flux_u_sw =         zeros(Float64, atmos.nlev_l)
        atmos.flux_n_sw =         zeros(Float64, atmos.nlev_l)

        atmos.flux_d =            zeros(Float64, atmos.nlev_l)
        atmos.flux_u =            zeros(Float64, atmos.nlev_l)
        atmos.flux_n =            zeros(Float64, atmos.nlev_l)

        atmos.band_d_lw =         zeros(Float64, (atmos.nlev_l,atmos.nbands))
        atmos.band_u_lw =         zeros(Float64, (atmos.nlev_l,atmos.nbands))
        atmos.band_n_lw =         zeros(Float64, (atmos.nlev_l,atmos.nbands))

        atmos.band_d_sw =         zeros(Float64, (atmos.nlev_l,atmos.nbands))
        atmos.band_u_sw =         zeros(Float64, (atmos.nlev_l,atmos.nbands))
        atmos.band_n_sw =         zeros(Float64, (atmos.nlev_l,atmos.nbands))


        atmos.surf_flux =         zeros(Float64, atmos.nbands)

        atmos.tau_band  =         zeros(Float64, (atmos.nlev_l,atmos.nbands))
        atmos.contfunc_band =     zeros(Float64, (atmos.nlev_c,atmos.nbands))
        atmos.tau_p =            zeros(Float64, atmos.nbands)
        atmos.tau_r =            zeros(Float64, atmos.nbands)

        atmos.flux_sens =         0.0

        atmos.mask_l =            falses(atmos.nlev_l)      # Phase change
        atmos.mask_c =            falses(atmos.nlev_l)      # Dry convection

        atmos.phs_wrk_df =        zeros(Float64, atmos.nlev_c)  # flux difference
        atmos.phs_wrk_fl =        zeros(Float64, atmos.nlev_l)  # edge fluxes
        atmos.flux_l =            zeros(Float64, atmos.nlev_l)  # Latent heat / phase change
        atmos.flux_cdct =         zeros(Float64, atmos.nlev_l)  # Conduction

        atmos.flux_cdry =         zeros(Float64, atmos.nlev_l)  # Dry convection
        atmos.Kzz =               zeros(Float64, atmos.nlev_l)  # eddy diffusion coeff [m2 s-1]
        atmos.w_conv =            zeros(Float64, atmos.nlev_l)  # convective velocity [m s-1]
        atmos.λ_conv =            zeros(Float64, atmos.nlev_l)  # mixing length [m]

        atmos.flux_tot =          zeros(Float64, atmos.nlev_l)
        atmos.flux_dif =          zeros(Float64, atmos.nlev_c)
        atmos.flux_deep =         zeros(Float64, atmos.nlev_l)  # Deep atmospheric heating flux
        atmos.heating_rate =      zeros(Float64, atmos.nlev_c)
        # Timescale diagnostics are NaN ("not computed") until a solver calculates them
        atmos.timescale_conv =    fill(NaN, atmos.nlev_c)
        atmos.timescale_rad =     fill(NaN, atmos.nlev_c)
        atmos.timescale_cond =    fill(NaN, atmos.nlev_c)
        atmos.diagnostic_Ra =     zeros(Float64, atmos.nlev_c)

        # RFM values will be overwritten at runtime
        atmos.rfm_npts =          4
        atmos.rfm_wn =            zeros(Float64, atmos.rfm_npts)
        atmos.rfm_fl =            zeros(Float64, atmos.rfm_npts)

        # Mark as allocated
        atmos.is_alloc = true
        @debug "Allocate complete"

        return true
    end  # end of allocate

    """
    **Calculate properties within each layer of the atmosphere (e.g. density, mmw).**

    Function will return false if hydrostatic calculcation fails. This is usually when
    the atmosphere becomes unbound.

    Arguments:
        - `atmos::Atmos_t`          the atmosphere struct instance to be used.

    Returns:
        - `ok::Bool`                function result is ok
    """
    function calc_layer_props!(atmos::atmosphere.Atmos_t)::Bool
        if !atmos.is_param
            @error("Atmosphere struct has not been setup")
            return false
        end

        # Status
        ok::Bool = true

        # MMW
        calc_profile_mmw!(atmos)

        # Heat capacity and thermal conductivity
        calc_profile_cpkc!(atmos)

        # Set density at each level
        calc_profile_density!(atmos)

        # Add the effect of the molecules S3 to S8 on density and heat capacity
        for i in 1:atmos.nlev_c
            calc_single_sulfur!(atmos, i)
        end

        # Perform hydrostatic integration
        ok = ok && calc_profile_radius!(atmos)

        # Calculate scale height at each layer
        calc_profile_Hp!(atmos)

        return ok
    end

    """
    **Calculate radii, gravities, and masses for all layers.**

    Performs hydrostatic integration from the ground upwards.
    Requires density, temperature, pressure to have already been set.

    Does not account for surface ocean height.

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be used.

    Returns:
    - `bound::Bool`             atmosphere is strongly bound by gravity
    """
    function calc_profile_radius!(atmos::atmosphere.Atmos_t)::Bool

        # Calculate net surface acceleration [m s-2]
        a_surf::Float64 = atmos.grav_surf -
                            phys.cent_accel(atmos.axial_period, atmos.rp, atmos.col_lat)

        # Reset arrays
        fill!(atmos.r         ,    atmos.rp)
        fill!(atmos.rl        ,    atmos.rp)
        fill!(atmos.g         ,    atmos.grav_surf)
        fill!(atmos.gl        ,    atmos.grav_surf)
        fill!(atmos.a         ,    a_surf)
        fill!(atmos.al        ,    a_surf)
        fill!(atmos.m         ,    atmos.interior_mass)
        fill!(atmos.ml        ,    atmos.interior_mass)
        fill!(atmos.layer_thick,   1.0)
        fill!(atmos.layer_σ ,      1.0)
        fill!(atmos.layer_isbound, true)

        # Check config...
        if atmos.hydrograv_constg && atmos.hydrograv_selfg
            @warn "Incompatible gravity parameters have been set:"
            @warn "    constant with height (constg=$constg)"
            @warn "    atmos self-attraction (selfg=$selfg)"
        end

        # Temporary values
        nsub::Int64 = round(Int64, atmos.hydrograv_steps/atmos.nlev_c, RoundUp)
        maxdr::Float64 = atmos.hydrograv_maxdr / 2 # we do 2 integrations per layer
        isbound::Bool = true
        m_atm::Float64 = 0.0    # mass of atmosphere below the current layer [kg]
        a_σ::Float64 = 0.0      # net acceleration used to calculate layer mass [m s-2]

        # Integrate from surface upwards
        for i in range(start=atmos.nlev_c, stop=1, step=-1)

            # Set maximum dr for this layer
            if atmos.rl[i+1] > atmos.hill_radius
                maxdr = atmos.hydrograv_hilldr / 2
                isbound = false
                atmos.layer_isbound[i] = false
            end

            # ------------
            # Integrate from lower edge to centre
            atmos.r[i], atmos.g[i], atmos.m[i] =
                integ_hydrograv(atmos.rl[i+1],
                                    atmos.gl[i+1], atmos.al[i+1],
                                    atmos.ml[i+1], atmos.pl[i+1],
                                    atmos.p[i], atmos.layer_ρ[i], nsub;
                                    constg = atmos.hydrograv_constg,
                                    selfg = atmos.hydrograv_selfg)

            #   check for divergence: when the scale height greatly exceeds the radius
            isbound &= isfinite(atmos.r[i]) && (atmos.r[i] > atmos.rl[i+1]) && isfinite(atmos.g[i])

            #   apply radius limiter
            if !isbound || (atmos.r[i] > atmos.rl[i+1] + maxdr)
                atmos.r[i] = atmos.rl[i+1] + maxdr
                atmos.layer_isbound[i] = false
            end
            atmos.r[i] = max(atmos.r[i], atmos.rl[i+1] + atmos.hydrograv_mindr)

            #   apply gravity limiter
            if atmos.hydrograv_constg
                atmos.g[i]  = atmos.grav_surf
            end
            if !isbound || (atmos.g[i] < atmos.hydrograv_ming)
                atmos.g[i] = atmos.hydrograv_ming
                atmos.layer_isbound[i] = false
            end
            if !isfinite(atmos.m[i])
                atmos.m[i] = atmos.ml[i+1]
            end

            # calculate net acceleration at layer centre
            atmos.a[i] = atmos.g[i] -
                            phys.cent_accel(atmos.axial_period, atmos.r[i], atmos.col_lat)

            # ------------
            # Integrate from centre to upper edge
            atmos.rl[i], atmos.gl[i], atmos.ml[i] =
                integ_hydrograv(atmos.r[i],
                                    atmos.g[i], atmos.a[i],
                                    atmos.m[i], atmos.p[i],
                                    atmos.pl[i], atmos.layer_ρ[i], nsub;
                                    constg = atmos.hydrograv_constg,
                                    selfg = atmos.hydrograv_selfg)

            #   check for divergence, as above
            isbound &= isfinite(atmos.rl[i]) && (atmos.rl[i] > atmos.r[i]) && isfinite(atmos.gl[i])

            #   apply radius limiter
            if !isbound || (atmos.rl[i] > atmos.r[i] + maxdr)
                atmos.rl[i] = atmos.r[i] + maxdr
                atmos.layer_isbound[i] = false
            end
            atmos.rl[i] = max(atmos.rl[i], atmos.r[i] + atmos.hydrograv_mindr)

            #   apply gravity limiter
            if atmos.hydrograv_constg
                atmos.gl[i] = atmos.grav_surf
            end
            if !isbound || (atmos.gl[i] < atmos.hydrograv_ming)
                atmos.gl[i] = atmos.hydrograv_ming
                atmos.layer_isbound[i] = false
            end
            if !isfinite(atmos.ml[i])
                atmos.ml[i] = atmos.m[i]
            end

            #  calculate net acceleration at layer upper edge
            atmos.al[i] = atmos.gl[i] -
                            phys.cent_accel(atmos.axial_period, atmos.rl[i], atmos.col_lat)

            # Store: Layer geometrical thickness [m]
            atmos.layer_thick[i] = atmos.rl[i] - atmos.rl[i+1]

            # Mass of layer, per unit area [kg m-2], from hydrostatic balance dp = -ρ a dr.
            if atmos.layer_isbound[i]
                a_σ = atmos.a[i]
            else
                # Gravity in unbound layers has been set to the floor value - handle this.
                if atmos.hydrograv_constg
                    # acceleration equal to surface
                    a_σ = atmos.grav_surf
                elseif atmos.hydrograv_selfg
                    # acceleration equal to enclosed mass
                    a_σ = phys.grav_accel(atmos.interior_mass + m_atm, atmos.r[i])
                else
                    # acceleration equal to enclosed non-atmospheric mass
                    a_σ = phys.grav_accel(atmos.interior_mass, atmos.r[i])
                end
                a_σ -= phys.cent_accel(atmos.axial_period, atmos.r[i], atmos.col_lat)
            end

            # Calculate layer mass per unit area using acceleration
            if isfinite(a_σ) && (a_σ > atmos.hydrograv_ming)
                atmos.layer_σ[i] = (atmos.pl[i+1] - atmos.pl[i]) / a_σ
            else
                # no meaningful acceleration, so use the mass within the layer
                atmos.layer_σ[i] = atmos.layer_ρ[i] * atmos.layer_thick[i]
            end

            # Accumulate atmosphere mass
            m_atm += atmos.layer_σ[i] * 4 * pi * atmos.r[i]^2

            # Check if layer is bound
            isbound &= atmos.layer_isbound[i]
        end

        return isbound
    end

    """
    **Integrate hydrostatic and gravity equations across a pressure interval.**

    Uses the classic fourth-order Runge-Kutta method.

    Internally, this function integrates from p0 to p1, which means that the pressure is
    decreasing across the interval. The gravity is updated at each integration step,
    and is offset by the centrifugal acceleration.

    Arguments:
    - `r0::Float64`     radius   at start of interval [m]
    - `g0::Float64`     gravity  at start of interval [m s-2]
    - `a0::Float64`     net accel at start of interval (grav - cent) [m s-2]
    - `m0::Float64`     mass enc at start of interval [kg]
    - `p0::Float64`     pressure at start of interval [Pa]
    - `p1::Float64`     pressure at end   of interval [Pa]
    - `rho::Float64`    density throughout interval, constant [kg m-3]
    - `n::Int64`        number of steps for integration (n >= 2)

    Optional keyword arguments:
    - `constg::Bool`    constant gravity with height?
    - `selfg::Bool`     include self-gravity of the atmosphere?

    Returns:
    - `rj::Float64`     radius   at end of interval [m]
    - `gj::Float64`     gravity  at end of interval [kg]
    - `mj::Float64`     mass enc at end of interval [kg]
    """
    function integ_hydrograv(r0::Float64,
                                g0::Float64, a0::Float64,
                                m0::Float64, p0::Float64,
                                p1::Float64,
                                rho::Float64,
                                n::Int64;
                                constg::Bool = CFG_hydrograv_constg,
                                selfg::Bool  = CFG_hydrograv_selfg
                                )::Tuple{Float64,Float64,Float64}

        # Work variables
        pj::Float64 = p0    # rolling pressure (decreasing)
        rj::Float64 = r0    # rolling radius   (increasing)
        gj::Float64 = g0    # rolling gravity  (incr, decr, or constant)
        mj::Float64 = m0    # rolling mass     (increasing)

        # Get centripetal acceleration's rotation factor, (2 pi cosθ / period)^2
        # Backing-out the factor this way avoids extra trig function calls.
        cent_fact::Float64 = (g0 - a0)/r0  # units: s-2

        # Get gravitational acceleration at r
        function _grav(r)
            if constg
                # gravity is constant
                return g0
            else
                if selfg
                    # gravity changes with mass and radius
                    # approximate mass as constant for this part of the integration
                    return phys.grav_accel(mj, r)
                else
                    # gravity changes with radius only
                    return g0 * (r0/r)^2
                end
            end
        end

        # Get net acceleration at r
        function _accel(r)
            return _grav(r) - r*cent_fact
        end

        # Derivative to integrate
        #   dr/dp = -1 / (rho * a(r))
        function _drdp(p,r)
            return -1 / (rho * _accel(r))
        end

        # Parameters
        nstep::Int64 = max(2,n)
        dp::Float64  = (p1-p0)/nstep # this will be negative
        dp2::Float64 = dp/2
        k1::Float64  = 0.0; k2::Float64 = 0.0
        k3::Float64  = 0.0; k4::Float64 = 0.0

        # Loop over sub-levels between p0 and p1 (exactly nstep steps, ending at p1)
        for _ in 1:nstep

            # Integrate radius ...
            k1 = _drdp(pj,       rj)
            k2 = _drdp(pj + dp2, rj + k1*dp2)
            k3 = _drdp(pj + dp2, rj + k2*dp2)
            k4 = _drdp(pj + dp,  rj + k3*dp)
            rj += dp/6 * (k1 + 2*k2 + 2*k3 + k4)

            # Integrate mass enclosed ...
            mj += 4 * pi * rj^2 * (-1 * dp) / _accel(rj)

            # Integrate pressure (negative change )
            pj += dp

            # Update gravity
            gj = _grav(rj)
        end

        return (rj, gj, mj)
    end

    """
    **Calculate mean molecular weight for all layers.**

    MMW stored as kg/mol.

    Arguments:
        - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    """
    function calc_profile_mmw!(atmos::atmosphere.Atmos_t)
        fill!(atmos.layer_μ, 0.0)
        for gas in atmos.gas_names
            @. atmos.layer_μ += atmos.gas_vmr[gas] * atmos.gas_dat[gas].mmw
        end
        return nothing
    end

    """
    **Calculate specific heat capacity and thermal conductivity for all layers.**

    Specific heat per unit mass: J K-1 kg-1.
    Thermal conductivity: W m-1 K-1.

    Arguments:
        - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    """
    function calc_profile_cpkc!(atmos::atmosphere.Atmos_t)
        # Loop over layers
        @inbounds for i in 1:atmos.nlev_c
            calc_single_cpkc!(atmos, i)
        end
        return nothing
    end

    """
    **Calculate specific heat capacity and thermal conductivity of a single layer.**

    ## Specific heat per unit mass

    J K-1 kg-1, the mass-weighted sum over gases.

    ## Thermal conductivity

    W m-1 K-1, from the Wassiljewa mixing rule with the
    Mason-Saxena (Wilke) coefficients on mole fractions,
    `k = Σ_i x_i k_i / Σ_j x_j Φ_ij`,

    where `Φ_ij = [1 + (η_i/η_j)^(1/2) (M_j/M_i)^(1/4)]² / sqrt(8 (1 + M_i/M_j))`.

    - Poling, Prausnitz & O'Connell 2001, The Properties of Gases and Liquids
    - https://idaes-pse.readthedocs.io/en/stable/explanations/components/property_package/general/transport_properties/thermal_conductivity_wms.html
    - https://en.wikipedia.org/wiki/Viscosity_models_for_mixtures?useskin=vector#Classic_mixing_rules_for_gas

    ## Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    - `idx::Int64`          index of the layer
    """
    function calc_single_cpkc!(atmos::atmosphere.Atmos_t, idx::Int64)
        # Reset
        mmr::Float64 = 0.0
        atmos.layer_cp[idx] = 0.0
        atmos.layer_kc[idx] = 0.0

        # Heat capacity
        for gas in atmos.gas_names
            mmr = atmos.gas_vmr[gas][idx] * atmos.gas_dat[gas].mmw/atmos.layer_μ[idx]
            atmos.layer_cp[idx] += mmr * species.get_Cp(atmos.gas_dat[gas], atmos.tmp[idx])
        end

        # Per-gas mole fraction, conductivity, viscosity, molar mass
        ngas::Int = length(atmos.gas_names)
        x  = zeros(Float64, ngas)
        kc = zeros(Float64, ngas)
        η  = zeros(Float64, ngas)
        mw = zeros(Float64, ngas)
        for (i, gas) in enumerate(atmos.gas_names)
            x[i] = atmos.gas_vmr[gas][idx]
            x[i] > 0.0 || continue # skip gases with zero mole fraction
            kc[i] = species.get_Kc(atmos.gas_dat[gas], atmos.tmp[idx])
            η[i]  = species.get_Visc(atmos.gas_dat[gas], atmos.tmp[idx])
            mw[i] = atmos.gas_dat[gas].mmw
        end

        # Wassiljewa mixing rule
        denom::Float64 = 0.0
        for i in 1:ngas
            x[i] > 0.0 || continue # skip gases with zero mole fraction
            denom = 0.0
            for j in 1:ngas
                # skip vmr=0 gases
                x[j] > 0.0 || continue

                # Mason-Saxena (Wilke) coefficients
                # n = viscosity
                # mw = molar mass
                denom += x[j] * (1.0 + sqrt(η[i]/η[j]) * (mw[j]/mw[i])^0.25)^2 /
                                    sqrt(8.0 * (1.0 + mw[i]/mw[j]))
            end

            # add up species
            atmos.layer_kc[idx] += x[i] * kc[i] / denom
        end
        return nothing
    end

    """
    **Calculate the mass-density for all layers.**

    Requires temperature, pressure, mmw to be already have been set.

    Arguments:
        - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    """
    function calc_profile_density!(atmos::atmosphere.Atmos_t)
        # Loop over levels
        @inbounds for i in 1:atmos.nlev_c
            calc_single_density!(atmos, i)
        end
        return nothing
    end

    """
    **Calculate the mass-density of a single layer.**

    Requires temperature, pressure, mmw to be already have been set.

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    - `idx::Int64`          index of the layer
    """
    function calc_single_density!(atmos::atmosphere.Atmos_t, idx::Int64)
        atmos.layer_ρ[idx] = density.calc_rho_mix(
                                    [atmos.gas_dat[gas] for gas in atmos.gas_names],
                                    [atmos.gas_vmr[gas][idx] for gas in atmos.gas_names],
                                    atmos.tmp[idx], atmos.p[idx],
                                    atmos.layer_μ[idx]
                                )
        return nothing
    end

    """
    **Correct a single layer for the reactions between S2 and S8.**

    Sets the moles of true gas per mole of the stored gas and its temperature derivative, and
    the share of S2. The heat capacity of the gas S2 is replaced by that of the
    reacting vapour, and the volume of the sulfur follows its number of molecules.

    Call this once after `calc_single_cpkc!` and `calc_single_density!`, which it corrects.
    It changes nothing without the option `sulfur_vapour` and in a layer without sulfur.

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    - `idx::Int64`          index of the layer
    """
    function calc_single_sulfur!(atmos::atmosphere.Atmos_t, idx::Int64)
        atmos.sulfur_vapour || return nothing

        x::Float64 = atmos.gas_vmr["S2"][idx]
        T::Float64 = atmos.tmp[idx]
        n, share, δ, C_S = sulfur.sulfur_split(T, atmos.p[idx], x)
        atmos.layer_n[idx], atmos.layer_S2[idx], atmos.layer_δ[idx] = n, share, δ
        x > 0.0 || return nothing

        S2 = atmos.gas_dat["S2"]
        atmos.layer_cp[idx] += (C_S - x * S2.mmw * species.get_Cp(S2, T)) / atmos.layer_μ[idx]
        atmos.layer_ρ[idx] = 1 / (1 / atmos.layer_ρ[idx] +
                                    (n - 1) * phys.R_gas * T / (atmos.p[idx] * atmos.layer_μ[idx]))
        return nothing
    end

    """
    **Mean molar mass of the true gas in a layer.**

    `layer_μ` is the mass of 1 mole of the stored gas, in which all sulfur vapour is S2.

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    - `idx::Int64`          index of the layer

    Returns:
    - `mmw::Float64`        mean molar mass [kg mol-1]
    """
    function true_mmw(atmos::atmosphere.Atmos_t, idx::Int64)::Float64
        return atmos.layer_μ[idx] / atmos.layer_n[idx]
    end

    """
    **Whether the gas holds sulfur vapour that can condense.**

    AGNI then calculates no latent heat of S2: its saturation curve holds the heat of the reactions
    from S8 to S2, which `layer_cp` already counts.

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.

    Returns:
    - `condenses::Bool`     true with `sulfur_vapour`, S2 in the condensates and sulfur in the gas
    """
    function sulfur_condenses(atmos::atmosphere.Atmos_t)::Bool
        return atmos.sulfur_vapour && ("S2" in atmos.condensates) && any(>(0), atmos.gas_vmr["S2"])
    end

    """
    **Temperature at which a gas begins to condense in the composition of a layer.**

    With `sulfur_vapour`, the dew temperature of S2 comes from the saturation of S2 to S8 together.
    That of another gas is exact to 1 step of its saturation table.

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    - `gas::String`         name of the gas
    - `p::Float64`          total pressure [Pa]
    - `idx::Int64`          index of the layer

    Returns:
    - `Tdew::Float64`       dew temperature [K]
    """
    function dew_temperature(atmos::atmosphere.Atmos_t, gas::String, p::Float64, idx::Int64)::Float64
        x::Float64 = atmos.gas_vmr[gas][idx]
        if atmos.sulfur_vapour && (gas == "S2")
            return sulfur.sulfur_dew_temperature(p, x)
        end
        Tdew::Float64 = species.get_Tdew(atmos.gas_dat[gas], p * x)
        atmos.sulfur_vapour || return Tdew

        # The true partial pressure x p / n depends on the dew temperature itself through n
        for _ in 1:40
            T_last = Tdew
            n = sulfur.sulfur_split(T_last, p, atmos.gas_vmr["S2"][idx])[1]
            Tdew = species.get_Tdew(atmos.gas_dat[gas], p * x / n)
            Tdew == T_last && break
        end
        return Tdew
    end

        """
    **Calculate the scale height for all layers.**

    Requires temperature, pressure, mmw to be already have been set.

    Arguments:
        - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    """
    function calc_profile_Hp!(atmos::atmosphere.Atmos_t)
        @inbounds for i in 1:atmos.nlev_c
            calc_single_Hp!(atmos, i)
        end
        return nothing
    end

    """
    **Calculate the scale height of a single layer.**

    Requires temperature, pressure, mmw to be already have been set.

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.
    - `idx::Int64`          index of the layer
    """
    function calc_single_Hp!(atmos::atmosphere.Atmos_t, idx::Int64)
        if atmos.real_gas
            atmos.layer_Hp[idx] = atmos.p[idx] / (atmos.layer_ρ[idx] * atmos.g[idx])
        else
            atmos.layer_Hp[idx] = phys.R_gas * atmos.tmp[idx] / (true_mmw(atmos, idx) * atmos.g[idx])
        end
        return nothing
    end

    """
    **Set atmosphere properties such that it is effectively transparent.**

    This will modify the surface pressure and disable gas opacity in SOCRATES.
    These changes cannot be reversed directly. To undo them, it is best to create and
    allocate a new atmosphere struct.

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be used.
    """
    function make_transparent!(atmos::atmosphere.Atmos_t)

        # Turn off clouds
        fill!(atmos.cloud_arr_r, 0.0)
        fill!(atmos.cloud_arr_l, 0.0)
        fill!(atmos.cloud_arr_f, 0.0)

        # Set all gases to use ideal gas EOS
        # Avoid issues with partial pressures near zero
        for g in atmos.gas_names
            atmos.gas_dat[g].eos = species.EOS_IDEAL
        end

        # Set surface pressure to be very small, but still larger than TOA pressure
        atmos.p_boa       = atmos.p_toa*1.10
        atmos.transspec_p = atmos.p_toa*1.05
        atmos.transspec_r = atmos.rp
        generate_pgrid!(atmos)

        # Set hill radius to infinity
        atmos.hill_radius = BIGFLOAT

        # The column has been collapsed to near-zero thickness
        atmos.hydrograv_constg = true

        # Set temperatures to be small, except the surface
        fill!(atmos.tmp[1:end-1],  atmos.tmp_floor)
        fill!(atmos.tmpl[1:end-1], atmos.tmp_floor)

        # Turn off gas opacity and rayleigh scattering
        atmos.control.l_continuum = false
        atmos.control.l_cont_gen  = false
        atmos.control.l_gas       = false
        atmos.control.l_rayleigh  = false
        atmos.control.l_cloud     = false

        # Flag as transparent
        atmos.transparent = true

        return nothing
    end

    """
    **Set cell-edge temperatures from cell-centre values.**

    Uses interpolation within the bulk of the column and extrapolation for the
    topmost edge.

    Arguments:
    - `atmos::Atmos_t`            the atmosphere struct instance to be used.
    """
    function set_tmpl_from_tmp!(atmos::atmosphere.Atmos_t)

        # Interpolate temperature to bulk cell-edge values (log-linear)
        itp = extrapolate( interpolate( (log10.(atmos.p[:]),),
                                        atmos.tmp,Gridded(Linear())
                                        ),Line())
        @. atmos.tmpl = itp(log10(atmos.pl))

        # Clamp
        clamp!(atmos.tmpl, atmos.tmp_floor, atmos.tmp_ceiling)

        return nothing
    end

    """
    **Get interleaved cell-centre and cell-edge PTR grid.**

    Arguments:
    - `atmos::Atmos_t`      the atmosphere struct instance to be used.

    Returns:
    - `arr_P::Array`        pressure array [Pa]
    - `arr_T::Array`        temperature array [K]
    - `arr_R::Array`        radius array [m]
    """
    function get_interleaved_ptr(atmos::atmosphere.Atmos_t)
        arr_R::Array{Float64, 1} = zeros(Float64, atmos.nlev_c + atmos.nlev_l)
        arr_T::Array{Float64, 1} = zeros(Float64, atmos.nlev_c + atmos.nlev_l)
        arr_P::Array{Float64, 1} = zeros(Float64, atmos.nlev_c + atmos.nlev_l)
        idx::Int64 = 1

        # top
        arr_R[1] = atmos.rl[1]
        arr_T[1] = atmos.tmpl[1]
        arr_P[1] = atmos.pl[1]

        # middle
        for i in 1:atmos.nlev_c
            idx = (i-1)*2
            arr_T[idx+1] = atmos.tmpl[i]
            arr_T[idx+2] = atmos.tmp[i]

            arr_P[idx+1] = atmos.pl[i]
            arr_P[idx+2] = atmos.p[i]

            arr_R[idx+1] = atmos.rl[i]
            arr_R[idx+2] = atmos.r[i]
        end

        # bottom
        arr_R[end] = atmos.rl[end]
        arr_T[end] = atmos.tmpl[end]
        arr_P[end] = atmos.pl[end]

        return arr_P, arr_T, arr_R
    end


    """
    **Get the name of an aerosol from its type number in the spectral file.**

    Type numbers defined by SOCRATES map to their standard suffix. Larger type numbers are
    used for aerosols whose properties were calculated at runtime.

    Arguments:
    - `atmos::atmosphere.Atmos_t`   the atmosphere struct instance
    - `type_id::Int`                aerosol type number

    Returns:
    - `name::String`                name of the aerosol
    """
    function aerosol_type_name(atmos::atmosphere.Atmos_t, type_id::Int)::String
        if haskey(atmos.aerosol_custom_types, type_id)
            return atmos.aerosol_custom_types[type_id]
        elseif 1 <= type_id <= length(SOCRATES.input_head_pcf.aerosol_suffix)
            return SOCRATES.input_head_pcf.aerosol_suffix[type_id]
        else
            @warn "Unrecognised aerosol type number $type_id in spectral file"
            return "type$(type_id)"
        end
    end

    """
    **List available aerosol species.**

    Arguments:
    - `atmos::atmosphere.Atmos_t`       the atmosphere struct instance to check

    Returns:
    - `aerosol_names::Array{String, 1}`  list of available aerosol species
    """
    function list_available_aerosols(atmos::atmosphere.Atmos_t)::Array{String, 1}

        aerosol_names = String[]

        if atmos.control.l_aerosol
            @info "Available aerosol species:"
            for i = 1:atmos.spectrum.Aerosol.n_aerosol_mr
                type_id = Int64(atmos.spectrum.Aerosol.type_aerosol[i])
                name = aerosol_type_name(atmos, type_id)
                if haskey(atmos.aerosol_custom_types, type_id)
                    title = "Mie: " * atmos.aerosol_optics[name]["nk_file"]
                else
                    title = SOCRATES.input_head_pcf.aerosol_title[type_id]
                end
                @info @sprintf("    %10s - %s", name, strip(title))
                push!(aerosol_names, name)
            end
            if isempty(atmos.aerosol_arr_l)
                @info "    [none]"
            end

            @info "Supported but unavailable species (method \"mon\"):"
            for (i,name) in enumerate(SOCRATES.input_head_pcf.aerosol_suffix)
                if !(name in aerosol_names)
                    title = SOCRATES.input_head_pcf.aerosol_title[i]
                    @info @sprintf("    %10s - %s", name, strip(title))
                end
            end

            @info "Materials available for method \"mie\":"
            @info "    " * join(aerosol_optics.list_materials(atmos.REFRACTIVE_DIR), ", ")
        else
            @info "Aerosol treatment is disabled; no aerosol species available"
        end

        return aerosol_names
    end

    """
    **Calculate condensate mass mixing ratio at a specific layer.**

    Arguments:
    - `atmos::atmosphere.Atmos_t`   atmosphere struct instance to be used.
    - `c::String`                   condensate species to calculate for (e.g. "H2O")
    - `i::Int64`                    layer index

    Returns:
    - `cond_mmr::Float64`           condensate `c` mass mixing ratio at layer `i`
    """
    function calc_cond_mmr(atmos::atmosphere.Atmos_t, c::String, i::Int64)::Float64
        if atmos.cond_yield[c][i] > 0.0
            return atmos.cond_yield[c][i]*atmos.cloud_alpha / atmos.layer_σ[i]
        else
            return 0.0
        end
    end

    """
    **Set water cloud profile based on saturation.**

    Arguments:
    - `atmos::atmosphere.Atmos_t`   the atmosphere struct instance to be used.
    - `from_yield::Bool`            set cloud properties based on condensation yield
    - `mmr_sf::Float64`             scaling factor to apply to cloud MMR

    Returns:
    - `any_cloud::Bool`  whether any clouds are present
    """
    function set_cloud!(atmos::atmosphere.Atmos_t;
                            from_yield::Bool=true,
                            mmr_sf::Float64=1.0)::Bool

        # Do we have water?
        if !("H2O" in atmos.condensates)
            return false
        end

        # Reset profiles
        fill!(atmos.cloud_arr_r, 0.0)
        fill!(atmos.cloud_arr_f, 0.0)
        fill!(atmos.cloud_arr_l, 0.0)
        any_cloud::Bool = false

        # Loop through layers and set cloud properties based on condensation yield
        for i in 1:atmos.nlev_c-1
            # liquid water content (take ratio of mass surface densities [kg/m^2])
            if from_yield
                # set by condensation yield
                atmos.cloud_arr_l[i] = calc_cond_mmr(atmos, "H2O", i)
            else
                # set by mask
                atmos.cloud_arr_l[i] = atmos.gas_sat["H2O"][i] ? atmos.cloud_val_l : 0.0
            end
            any_cloud |= atmos.cloud_arr_l[i] > 0.0
        end

        # Scale
        atmos.cloud_arr_l .*= mmr_sf
        clamp!(atmos.cloud_arr_l, 0.0, 1.0)

        # If any of the regions are cloudy, none of the layers can have l=0,
        #    because this causes numerical problems in SOCRATES.
        #    So we set them to a small value.
        if any_cloud
            atmos.cloud_arr_l[atmos.cloud_arr_l .< CLOUD_MMR_FLOOR] .= CLOUD_MMR_FLOOR
        end

        # Set droplet radius and area fraction (fixed values)
        atmos.cloud_arr_r[atmos.cloud_arr_l .> 0.0] .= atmos.cloud_val_r
        atmos.cloud_arr_f[atmos.cloud_arr_l .> 0.0] .= atmos.cloud_val_f

        # Clamp
        clamp!(atmos.cloud_arr_f, 0.0, 1.0)
        if any(atmos.cloud_arr_r .< 0.0)
            @warn "Negative cloud particle size"
        end

        return any_cloud
    end

    """
    **Set aerosol MMR profiles for a given species.**

    Aerosol in the singular form.

    Arguments:
    - `atmos::atmosphere.Atmos_t`   the atmosphere struct instance to be used
    - `species::String`             the name of the aerosol species to set
    - `mmr`                         the mixing ratio to assign (1D array, or Float, or species String)
    - `pmin::Float64`               the minimum pressure to set aerosol at [Pa]
    - `pmax::Float64`               the maximum pressure to set aerosol at[Pa]
    - `mmr_sf::Float64`             scaling factor to apply to aerosol MMR

    Returns:
    - `any_aerosol::Bool`           whether aerosol is present after setting

    """
    function set_aerosol!(atmos::atmosphere.Atmos_t, species::String,
                            mmr::Union{Array{Float64, 1}, Float64, String} = 0.0;
                            pmin::Float64 = 0.0, pmax::Float64 = 1e9,
                            mmr_sf::Float64 = 1.0)::Bool


        # Reset
        fill!(atmos.aerosol_arr_l[species], 0.0)
        fill!(atmos.aerosol_arr_r[species], 0.0)

        # Mask for pressure range
        idx_mask = (atmos.p .>= pmin) .& (atmos.p .<= pmax)

        # Set mixing ratio profile for aerosol
        if isa(mmr, String)
            # set by species mmr
            if mmr in atmos.condensates
                for i in collect(1:atmos.nlev_c)[idx_mask]
                    atmos.aerosol_arr_l[species][i] = atmosphere.calc_cond_mmr(atmos, mmr, i)
                end
            end
        elseif isa(mmr, Float64)
            # constant profile
            atmos.aerosol_arr_l[species][idx_mask] .= mmr
        else
            # 1D profile
            if length(mmr) != length(atmos.p)
                @warn "Length of input mmr array does not match number of layers"
            end
            atmos.aerosol_arr_l[species][idx_mask] .= mmr[idx_mask]
        end

        # Scale and clamp
        atmos.aerosol_arr_l[species] .*= mmr_sf
        clamp!(atmos.aerosol_arr_l[species], 0.0, 1.0)

        # Set constant size
        if haskey(atmos.aerosol_optics, species)
            fill!(atmos.aerosol_arr_r[species], atmos.aerosol_optics[species]["r_eff"])
        else
            fill!(atmos.aerosol_arr_r[species], atmos.aerosol_val_r)
        end

        return any(atmos.aerosol_arr_l[species] .> 0.0) # Return whether aerosol is present
    end

    """
    **Loop over all available aerosols and set profiles based on condensate yields.**]

    Aerosols in the plural form.

    Arguments:
    - `atmos::atmosphere.Atmos_t`   the atmosphere struct instance to be used
    - `mmr_sf::Float64`         scaling factor to apply to all aerosol MMR profiles

    Returns:
    - `any_aerosol::Bool`           whether any aerosols are present after setting
    """
    function set_aerosols!(atmos::atmosphere.Atmos_t; mmr_sf::Float64 = 1.0)::Bool

        any_aerosol::Bool = false

        # loop through available aerosols
        for aer in atmos.aerosol_names
            # do we have it mapped to something?
            if !haskey(atmos.aerosol_setby, aer)
                continue
            end

            # is it set by a condensate?
            # yes...
            if atmos.aerosol_setby[aer] != "value"
                any_aerosol |= atmosphere.set_aerosol!(
                                    atmos, aer, atmos.aerosol_setby[aer];
                                    mmr_sf=mmr_sf
                                )
            end
            # no...
            #     do not update it
        end

        # any present?
        return any_aerosol
    end



    """
    **Find pressure and radius where optical depth τ=τ_ref, for each spectral band.**

    Uses the optical depth profiles stored in `atmos.tau_band` and determines the
    layer where τ is closest to `atmos.transspec_ref_tau`. Values are stored
    in `atmos.tau_p` [Pa] and `atmos.tau_r` [m].

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be used.

    Returns:
    - `tau_p::Array{Float64,1}` pressure at which τ=τ_ref for each band [Pa]
    - `tau_r::Array{Float64,1}` radius at which τ=τ_ref for each band [m]
    """
    function calc_tau_isolines!(atmos::atmosphere.Atmos_t)::Tuple{Array{Float64,1}, Array{Float64,1}}

        # Reset
        fill!(atmos.tau_p, 0.0)
        fill!(atmos.tau_r, 0.0)

        if !atmos.is_alloc
            @warn "Atmosphere arrays have not been allocated"
            return (atmos.tau_p, atmos.tau_r)
        end

        # Loop over bands and find the layer where tau is closest to transspec_ref_tau
        itau::Int64 = 1
        for ba in 1:atmos.nbands
            itau = findmin(abs.(atmos.tau_band[:,ba] .- atmos.transspec_ref_tau))[2]
            atmos.tau_p[ba] = atmos.pl[itau]
            atmos.tau_r[ba] = atmos.rl[itau]
        end

        return (atmos.tau_p, atmos.tau_r)
    end

    """
    **Calculate index of photosphere simply from a reference pressure.**

    This is a simple method that does not require optical depth profiles.

    Arguments:
    - `atmos::Atmos_t`           the atmosphere struct instance to be used.
    - `p_ref::Float64`           reference pressure [Pa]

    Returns:
    - `Int64`                    index of photosphere
    """
    function _iphot_from_prs!(atmos::atmosphere.Atmos_t, p_ref::Float64)::Int64
        if !atmos.is_alloc
            @warn "Atmosphere arrays have not been allocated"
            return 1
        end
        @debug "Calculating photosphere using p=$(p_ref*1e-5) bar"
        return findmin(abs.(atmos.pl .- p_ref))[2]
    end

    """
    **Calculate index of photosphere at a reference wavelength.**

    Assuming that `atmos.tau_p` has already been determined using `calc_tau_isolines!`,
    this method finds the index of the photosphere at the reference wavelength.

    Arguments:
    - `atmos::Atmos_t`              the atmosphere struct instance to be used.
    - `ref_wl::Float64`             reference wavelength [m]

    Returns:
    - `Int64`                       index of photosphere
    """
    function _iphot_from_tau(atmos::atmosphere.Atmos_t, ref_wl::Float64)::Int64
        if !atmos.is_alloc
            @warn "Atmosphere arrays have not been allocated"
            return 1
        end

        @debug "Calculating photosphere using τ=$(atmos.transspec_ref_tau) at λ=$(ref_wl*1e6) μm"

        # Ensure valid range of wavelengths
        ref_wl = clamp(ref_wl, minimum(atmos.bands_cen), maximum(atmos.bands_cen))

        # Find band index for this wavelength
        iband::Int64 = findmin(abs.(atmos.bands_cen .- ref_wl))[2]

        # Find pressure level where tau=tau_ref, and return index
        return _iphot_from_prs!(atmos, atmos.tau_p[iband])
    end

    """
    **Calculate index of photosphere from contribution function.**

    This is retained as a legacy method.

    Estimates the location of the photosphere by finding the median of the contribution
    function in each band (0.2 μm to 150 μm), and then finding the pressure level at which
    these median values are maximised.

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be used.

    Returns:
    - `iphot::Int64`          index of photosphere
    """
    function _iphot_from_cff(atmos::atmosphere.Atmos_t)::Int64

        if !atmos.is_alloc
            @warn "Atmosphere arrays have not been allocated"
            return 1
        end

        @debug "Calculating photosphere using contribution function (legacy method)"

        # Params
        wl_min::Float64  = 0.2 * 1e-6 # 200 nanometer
        wl_max::Float64  = 150 * 1e-6 # 150 micron
        p_min::Float64   = 10.0       # 10 Pa = 1e-4 bar


        # tracking
        cff_max::Float64 = 0.0
        cff_try::Float64 = 0.0
        transspec_i::Int64   = 1

        # get band indices
        wl_imin = findmin(abs.(atmos.bands_cen .- wl_min))[2]
        wl_imax = findmin(abs.(atmos.bands_cen .- wl_max))[2]

        # reversed?
        if wl_imin > wl_imax
            wl_imin, wl_imax = wl_imax, wl_imin
        end

        # loop over levels
        for i in 1:atmos.nlev_c
            if atmos.p[i] < p_min
                continue
            end

            # maximum contfunc in this band
            cff_try = Statistics.median(atmos.contfunc_band[i,wl_imin:wl_imax])

            # is this more than the existing maximum?
            if cff_try > cff_max
                cff_max = cff_try
                transspec_i = i
            end
        end

        return transspec_i
    end

    """
    **Estimate the index of the photosphere.**

    This is the layer that is probed in transmission, and is used to calculate the
    observed radius and bulk density. This is a wrapper function that updates the
    `transspec_*` properties of the atmosphere struct.

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be updated.
    - `setby::String`           method to use for estimating photosphere ("tau" or "prs")

    Returns:
    - `idx::Int64`              index of photosphere
    """
    function estimate_photosphere!(atmos::atmosphere.Atmos_t; setby::String="tau")::Int64

        idx::Int64 = 1

        # Update tau isolines (p and r at tau=ref_tau)
        calc_tau_isolines!(atmos)

        # Set photosphere index based on pressure level
        if setby == "prs"
            idx = _iphot_from_prs!(atmos, atmos.transspec_ref_p)
            atmos.transspec_p = atmos.transspec_ref_p

        # Otherwise, use tau profiles to find photosphere at reference wavelength
        elseif setby == "tau"

            # check optical depths are defined
            if any(atmos.tau_band[2:end, :] .>= SMALLFLOAT)
                idx = _iphot_from_tau(atmos, atmos.transspec_ref_wl)
            else
                @warn "Optical depth profiles are zero; cannot calculate photosphere from τ"
                idx = 2
            end

            atmos.transspec_p = atmos.pl[idx]
        end

        # get the observed height
        atmos.transspec_r    = atmos.rl[idx]
        atmos.transspec_tmp  = atmos.tmpl[idx]
        atmos.transspec_grav = atmos.gl[idx]


        # get the observed layer properties
        if idx > atmos.nlev_c
            atmos.transspec_μ = true_mmw(atmos, atmos.nlev_c)
        elseif idx > 1
            atmos.transspec_μ = 0.5 * (true_mmw(atmos, idx) + true_mmw(atmos, idx-1))
        else
            atmos.transspec_μ = true_mmw(atmos, idx)
        end

        # get mass of whole atmosphere
        atmos.transspec_m = atmos.p_boa * 4 * pi * atmos.rp^2 / atmos.grav_surf

        # add mass of the interior component
        atmos.transspec_m += atmos.interior_mass

        # get density of all enclosed by observed layer
        # store this in the atmosphere struct
        atmos.transspec_rho = 3.0 * atmos.transspec_m / (4.0 * pi * atmos.transspec_r^3)

        return idx
    end


    """
    **Calculate planet's bulk density.**

    This function is retained for legacy API compatibility. The main calculation of the
    bulk density is done by `estimate_photosphere!`.

    Arguments:
    - `atmos::Atmos_t`          the atmosphere struct instance to be used.

    Returns:
    - `transspec_rho::Float64`  the bulk density observed in transmission
    """
    function calc_observed_rho!(atmos::atmosphere.Atmos_t)::Float64
        estimate_photosphere!(atmos)
        return atmos.transspec_rho
    end

end
