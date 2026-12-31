# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0
# Core file containing functions for running the model

module AGNI

    # Include system libraries
    using LoggingExtras
    using Printf
    import TOML:parsefile

    # Include local jl files (submodule load-ordering matters here)
    include("interface/blake.jl"); import .blake; export blake
    include("interface/paths.jl"); import .paths; export paths
    include("phys/consts.jl"); import .consts; export consts
    include("phys/formulae.jl"); import .formulae; export formulae
    include("interface/style.jl"); import .style; export style
    include("phys/species.jl"); import .species; export species
    include("phys/density.jl"); import .density; export density
    include("phys/phys.jl"); import .phys; export phys
    include("phys/guillot.jl"); import .guillot; export guillot
    include("phys/moist.jl"); import .moist; export moist
    include("energy/mie.jl"); import .mie; export mie
    include("energy/aerosol_optics.jl"); import .aerosol_optics; export aerosol_optics
    include("energy/spectrum.jl"); import .spectrum; export spectrum
    include("state/atmosphere.jl"); import .atmosphere; export atmosphere
    include("state/diagnostics.jl"); import .diagnostics; export diagnostics
    include("compose/ocean.jl"); import .ocean; export ocean
    include("compose/fastchem.jl"); import .fastchem; export fastchem
    include("compose/chemistry.jl"); import .chemistry; export chemistry
    include("energy/rfm.jl"); import .rfm; export rfm
    include("interface/setpt.jl"); import .setpt; export setpt
    include("interface/save.jl"); import .save; export save
    include("interface/load.jl"); import .load; export load
    include("energy/energy.jl"); import .energy; export energy
    include("state/multicol.jl"); import .multicol; export multicol
    include("interface/plotting.jl"); import .plotting; export plotting
    include("solver/solver.jl"); import .solver; export solver

    # Constants
    CFG_PATH_DEFAULT::String = joinpath(paths.RES_DIR, "config", "default.toml")

    """
    **Create a logger object and return it**

    Arguments:
    - `outpath::String`     output file (empty to disable file logging)

    Optional arguments:
    - `to_term::Bool`       log to terminal?

    Returns:
    - `logger_both`         logger object
    """
    function make_logger(outpath::String; to_term::Bool=true)

        # Formatting
        color::Int64 = 39
        level::String = "UNSET"
        term_io::IO = stdout

        # Setup file logger
        to_file::Bool = !isempty(outpath)
        if to_file
            # remove old file
            if isfile(outpath)
                rm(outpath)
            end

            # configure
            logger_file = FormatLogger(outpath; append=false) do io, args
                if args.level == LoggingExtras.Info
                    level = "INFO"
                elseif args.level == LoggingExtras.Warn
                    level = "WARN"
                elseif args.level == LoggingExtras.Debug
                    level = "DEBUG"
                elseif args.level == LoggingExtras.Error
                    level = "ERROR"
                end
                @printf(io, "[ %-5s ] %s \n", level, args.message)
            end;
        end

        # Setup terminal logger
        if to_term
            logger_term = FormatLogger() do io, args
                if args.level == LoggingExtras.Info
                    color = 32
                    level = "INFO"
                elseif args.level == LoggingExtras.Warn
                    color = 93
                    level = "WARN"
                elseif args.level == LoggingExtras.Debug
                    color = 96
                    level = "DEBUG"
                elseif args.level == LoggingExtras.Error
                    color = 91
                    term_io = stderr
                    level = "ERROR"
                end
                # Set color, set bold, print level, unset bold, unset color, message
                @printf(term_io, "[\033[%dm\033[1m %-5s \033[21m\033[0m] %s\n",
                                    color, level, args.message)
            end;
        end

        # Return logger object
        if to_file && to_term
            return TeeLogger(logger_file, logger_term)
        elseif to_term
            return logger_term
        elseif to_file
            return logger_file
        else
            println(stderr, "Warning: using NullLogger to log all messages")
            return NullLogger()
        end
    end

    """
    **Setup terminal logging and file logging**

    Arguments:
    - `outpath::String`     output file (empty to disable file logging)
    - `verbosity::Int64`    verbosity (0: silent, 1: normal, 2: debug)
    """
    function setup_logging(outpath::String, verbosity::Int64)

        # If silent
        if verbosity==0
            global_logger(MinLevelLogger(current_logger(), Logging.Error))
            return nothing
        end

        # Make the logger
        logger_both = make_logger(outpath)
        global_logger(logger_both)

        # Disable debug
        if verbosity == 1
            disable_logging(Logging.Debug)
        end

        return nothing
    end

    """
    **Open and validate config file.**

    Arguments:
    - `cfg_path::String`        path to configuration file

    Returns:
    - `cfg_dict::Dict`          dictionary containing the configuration
    """
    function open_config(cfg_path::String)::Dict

        # open file
        cfg_dict = parsefile(cfg_path)

        # check headers
        headers = ["plots", "planet", "files", "execution", "physics", "title"]
        for h in headers
            if !haskey(cfg_dict, h)
                error("Key $h is missing from configuration file at '$cfg_path'")
            end
        end

        # check that output dir is named
        if !haskey(cfg_dict["files"],"output_dir") || (cfg_dict["files"]["output_dir"]=="")
            error("Output directory is missing from configuration file at '$cfg_path'")
        end
        out_path = abspath(cfg_dict["files"]["output_dir"])

        # check if this is a dangerous path
        if !paths.is_safe_dir(out_path)
            error("Output directory is unsafe; cannot be used!\n       Got: $out_path")
        end

        # looks good
        return cfg_dict
    end

    """
    **Run AGNI using a configuration dictionary**

    Runs AGNI according to requirements in the configuration dict.
    Will also save and plot the output as requested.

    Arguments:
    - `cfg_dict::Dict`          dictionary containing the configuration

    Returns:
    - `return_success::Bool`    flag for model success
    """
    function run_from_config(cfg::Dict)::Bool
        # Read configuration options from dict
        @info "Using configuration '$(cfg["title"])'"

        # Check that config has these always-required keys
        req_keys = Dict()
        req_keys["files"] = ["output_dir","input_sf"]
        req_keys["planet"] = ["radius","surface_material","instellation","s0_fact","albedo_b","zenith_angle","tmp_surf"]
        req_keys["execution"] = ["num_levels","solver"]
        req_keys["physics"] = ["continua", "rayleigh","cloud","rainout","oceans","overlap_method","thermo_funct","convection_crit"]
        for (k,v) in req_keys
            for kk in v
                if !haskey(cfg[k],kk)
                    @error "Config: missing required key `$k.$kk`"
                    return false
                end
            end
        end

        # Output folder
        output_dir = abspath(cfg["files"]["output_dir"])
        @debug "Output directory: $output_dir"

        #    planet structure
        radius::Float64        = cfg["planet"]["radius"]
        gravity::Float64       = 0.0
        mass::Float64          = 0.0
        if haskey(cfg["planet"],"gravity")
            gravity = cfg["planet"]["gravity"]
        end
        if haskey(cfg["planet"],"mass")
            mass = cfg["planet"]["mass"]
            if gravity > 0.0
                # overspecified
                @error "Config: provide `planet.mass` OR `planet.gravity`, not both"
                return false
            end
            # convert mass to gravity
            gravity = phys.grav_accel(mass, radius)
        end

        # surface reflectance properties
        albedo_s::Float64      = 0.0
        surface_mat::String    = cfg["planet"]["surface_material"]
        if surface_mat == "greybody"
            if !haskey(cfg["planet"],"albedo_s")
                @error "Config: surface is greybody, `albedo_s` must be provided"
                return false
            end
            albedo_s = cfg["planet"]["albedo_s"]
        end

        #    composition stuff (defaults to be overwritten)
        condensates::Array{String,1}        = String[]
        demixing::Bool                      = atmosphere.CFG_demixing
        chem::Bool                          = atmosphere.CFG_chem
        rainout::Bool                       = atmosphere.CFG_rainout
        oceans::Bool                        = atmosphere.CFG_oceans
        coldtrap::Bool                      = atmosphere.CFG_coldtrap
        evap_efficiency::Float64            = atmosphere.CFG_evap_efficiency
        p_surf::Float64                     = 0.0
        p_top::Float64                      = 0.0
        pp_dict::Dict{String, Float64}      = Dict{String, Float64}()
        mf_dict::Dict{String, Float64}      = Dict{String, Float64}()
        mf_path::String                     = ""
        metallicities::Dict{String, Float64}= Dict{String, Float64}()
        transparent::Bool                   = false
        real_gas::Bool                      = atmosphere.CFG_real_gas
        helium_table::Bool                  = atmosphere.CFG_helium_table

        # transparent atmosphere?
        if haskey(cfg["composition"], "transparent")
            transparent = Bool(cfg["composition"]["transparent"])
        end
        if transparent
            @info "Transparent atmosphere requested"

            # set dummy values
            mf_dict  = Dict("H2"=>1.0)
            p_surf   = 1e-3
            p_top    = 1e-5

        # not transparent
        else
            p_top = Float64(cfg["composition"]["p_top"])
            real_gas = Bool(cfg["physics"]["real_gas"])
            chem = Bool(cfg["physics"]["chemistry"])
            rainout = Bool(cfg["physics"]["rainout"])
            oceans  = Bool(cfg["physics"]["oceans"])
            condensates = cfg["composition"]["condensates"]

            if !(get(cfg["physics"], "helium_table", false) isa Bool)
                @error "Config: physics.helium_table must be true or false"
                return false
            end
            helium_table = get(cfg["physics"], "helium_table", helium_table)
            if haskey(cfg["physics"], "coldtrap")
                coldtrap = Bool(cfg["physics"]["coldtrap"])
            end
            if haskey(cfg["physics"], "evap_efficiency")
                evap_efficiency = Float64(cfg["physics"]["evap_efficiency"])
            end
            if haskey(cfg["physics"], "demixing")
                demixing = Bool(cfg["physics"]["demixing"])
            end

            comp_set_by::Int64 = 0

            # composition set by VMRs and Psurf
            if haskey(cfg["composition"],"p_surf")

                p_surf = cfg["composition"]["p_surf"]

                # from dict in cfg file
                if haskey(cfg["composition"],"vmr_dict")
                    comp_set_by += 1
                    mf_dict = cfg["composition"]["vmr_dict"]
                end

                # from csv file to be read-in
                if haskey(cfg["composition"], "vmr_file")
                    comp_set_by += 1
                    mf_path = cfg["composition"]["vmr_file"]
                end

                # set using metallicity ratios
                if haskey(cfg["composition"], "metallicities")
                    comp_set_by += 1
                    metallicities = cfg["composition"]["metallicities"]

                    # this requires fastchem to be used, to determine the VMRs
                    if !chem
                        @error "Config: must enable FastChem if providing metallicities"
                        return false
                    end

                    # set dummy VMRs for initialising atmosphere struct object
                    mf_dict = Dict("H2"=>0.6, "H2O"=>0.1, "CO2"=>0.1, "N2"=>0.1, "H2S"=>0.1)

                end

                if comp_set_by == 0
                    @error "Config: if providing p_surf, must also provide VMRs"
                    return false
                elseif comp_set_by != 1
                    @error "Config: provide only one of `vmr_dict`, `vmr_file`, `metallicities`"
                    return false
                end

            # composition set by partial pressures
            elseif haskey(cfg["composition"], "p_dict")
                # set composition from partial pressures (converted to mixing ratios)
                pp_dict = cfg["composition"]["p_dict"]
                p_surf = 0.0
                for k in keys(pp_dict)
                    p_surf += pp_dict[k]
                end
                for k in keys(pp_dict)
                    mf_dict[k] = pp_dict[k]/p_surf
                end

                if haskey(cfg["composition"], "vmr_file") || haskey(cfg["composition"], "vmr_dict")
                    @error "Config: cannot provide partial pressures and mixing ratios"
                    return false
                end

            # most provide either VMR or partial pressures, if not transparent
            else
                @error "Must provide either `p_dict` OR `p_surf` in config"
                @error "    Neglect these keys only when transparent=true"
                return false
            end
        end

        #    chemistry
        if chem &&  transparent
            @error "Config: chemistry is incompatible with transparent atmosphere mode"
            return false
        end
        use_all_vols::Bool = false
        use_all_gases::Bool = false
        if chem
            # check if any input gases are in vap_list
            #    if so, enable all gas species (vaps + vols)
            for g in keys(mf_dict)
                if g in consts.vaps_standard
                    use_all_gases = true
                end
            end
            # if chemistry is enabled, always include all volatile species
            use_all_vols = true
        end

        #    gases loaded into SOCRATES from the spectral file
        load_all_opacities = get(cfg["physics"], "load_all_opacities", atmosphere.CFG_load_all_opacities)
        if !(load_all_opacities isa Bool)
            @error "Config: physics.load_all_opacities must be true or false"
            return false
        end
        if chem && !load_all_opacities
            @warn "Config: chemistry is enabled, so all gases in the spectral file will be loaded"
            load_all_opacities = true
        end

        #    RFM radtrans
        rfm_parfile::String = consts.UNSET_STR
        rfm_wn_min::Float64 = atmosphere.CFG_rfm_wn_min
        rfm_wn_max::Float64 = atmosphere.CFG_rfm_wn_max
        if haskey(cfg["files"],"rfm_parfile")
            rfm_parfile = cfg["files"]["rfm_parfile"]
            if haskey(cfg["execution"],"rfm_wn_min") && haskey(cfg["execution"],"rfm_wn_max")
                rfm_wn_min = Float64(cfg["execution"]["rfm_wn_min"])
                rfm_wn_max = Float64(cfg["execution"]["rfm_wn_max"])
            else
                @error "Config: RFM calculation enabled (rfm_parfile=$rfm_parfile)"
                @error "        You must also provide `rfm_wn_min` AND `rfm_wn_max`"
                return false
            end
        end

        #    double grey radtrans opacities
        κ_grey_lw::Float64 = atmosphere.CFG_κ_grey_lw  # this will be over-written
        κ_grey_sw::Float64 = atmosphere.CFG_κ_grey_sw  # ^
        just_greygas::Bool = (lowercase(cfg["files"]["input_sf"]) == "greygas")
        if just_greygas || cfg["execution"]["grey_start"]
            if all(k in keys(cfg["physics"]) for k in ["grey_sw","grey_lw"])
                κ_grey_lw = Float64(cfg["physics"]["grey_lw"])
                κ_grey_sw = Float64(cfg["physics"]["grey_sw"])
            else
                @error "Config: Grey-gas calculation enabled but opacities are not set"
                @error "        You must also provide `grey_lw` AND `grey_sw`"
                return false
            end
        end

        # star stuff
        star_file::String   = cfg["files" ]["input_star"]
        star_Teff::Float64  = Float64(get(cfg["planet"], "star_Teff", -1.0))

        #    solver stuff
        incl_convect::Bool     = cfg["physics"]["convection"]
        incl_conduct::Bool     = cfg["physics"]["conduction"]
        incl_sens::Bool        = cfg["physics"]["sensible_heat"]
        incl_latent::Bool      = cfg["physics"]["latent_heat"]
        sol_type::Int64        = cfg["execution"]["solution_type"]
        conv_atol::Float64     = cfg["execution"]["converge_atol"]
        conv_rtol::Float64     = cfg["execution"]["converge_rtol"]
        conv_type::Int64       = Int64(get(cfg["execution"], "converge_type", 1))

        #    plotting stuff
        plt_EXT::String        = lowercase(get(cfg["plots"], "extension", "png"))
        plt_glo::Bool          = get(cfg["plots"], "globe", false)
        plt_tmp::Bool          = get(cfg["plots"], "temperature", false)
        plt_ani::Bool          = get(cfg["plots"], "animate", false) && plt_tmp
        plt_flx::Bool          = get(cfg["plots"], "fluxes", false)
        plt_vmr::Bool          = get(cfg["plots"], "mixing_ratios", false) && !transparent
        plt_hgt::Bool          = get(cfg["plots"], "height", false) && !transparent
        plt_emt::Bool          = get(cfg["plots"], "emission", false) && !just_greygas
        plt_alb::Bool          = get(cfg["plots"], "albedo", false) && !just_greygas
        plt_cld::Bool          = get(cfg["plots"], "cloud", false) && !transparent && !just_greygas
        plt_aop::Bool          = get(cfg["plots"], "aerosol_optics", false) && !transparent && !just_greygas
        plt_cff::Bool          = get(cfg["plots"], "contribution", false) && !transparent && !just_greygas
        plt_tau::Bool          = get(cfg["plots"], "optical_depth", false) && !transparent && !just_greygas
        if !( plt_EXT in plotting.ALLOWED_EXTS )
            @error "Config: Plot extension must be one of $(plotting.ALLOWED_EXTS)"
            return false
        end

        #    latent heating
        if incl_latent && !rainout
            @error "Config: must enable rainout if also including latent heating"
            return false
        end

        # Read OPTIONAL configuration options from dict
        #     sensible heat at the surface
        roughness::Float64 = atmosphere.CFG_surf_roughness
        windspeed::Float64 = atmosphere.CFG_surf_windspeed
        if incl_sens && !transparent
            if ! all(k in keys(cfg["planet"]) for k in ["roughness","wind_speed"])
                @error "Config: sensible heating included"
                @error "        you must provide `planet.roughness` and `planet.wind_speed`"
                return false
            end
            roughness  = cfg["planet"]["roughness"]
            windspeed = cfg["planet"]["wind_speed"]
        end
        #     conductive skin case
        skin_k::Float64 = atmosphere.CFG_skin_k
        skin_d::Float64 = atmosphere.CFG_skin_d
        tmp_magma::Float64 = atmosphere.CFG_tmp_magma
        if sol_type == 2
            if ! all(k in keys(cfg["planet"]) for k in ["skin_k","skin_d","tmp_magma"])
                @error "Config: solution_type $sol_type selected"
                @error "        you must provide `planet.skin_k`, `planet.skin_d`, `planet.tmp_magma`"
                return false
            end
            skin_k      = cfg["planet"]["skin_k"]
            skin_d      = cfg["planet"]["skin_d"]
            tmp_magma   = cfg["planet"]["tmp_magma"]
        end
        #     effective temperature case
        flux_int::Float64 = atmosphere.CFG_flux_int
        if sol_type == 3
            if ! haskey(cfg["planet"],"flux_int")
                @error "Config: solution_type $sol_type selected"
                @error "        you must provide `planet.flux_int`"
                return false
            end
            flux_int = cfg["planet"]["flux_int"]
        end
        #     target OLR case
        target_olr::Float64 = atmosphere.CFG_target_olr
        if sol_type == 4
            if ! haskey(cfg["planet"],"target_olr")
                @error "Config: solution_type $sol_type selected"
                @error "        you must provide `planet.target_olr`"
                return false
            end
            target_olr = cfg["planet"]["target_olr"]
        end

        # Optional IO folder
        io_dir::String = get(cfg["files"], "io_dir", atmosphere.UNSET_STR)
        res_dir::String = get(cfg["files"], "res_dir", atmosphere.UNSET_STR)

        # Optional aerosols: each is a table [composition.aerosols.<name>]
        aerosol_species::Dict = Dict{String,Any}()
        if haskey(cfg["composition"], "aerosols")
            aer_cfg = cfg["composition"]["aerosols"]
            if !isa(aer_cfg, AbstractDict) || !all(v->isa(v, AbstractDict), values(aer_cfg))
                @error "Config: composition.aerosols must contain one table per aerosol. See AGNI documentation."
                return false
            end
            for (k, v) in aer_cfg
                aerosol_species[string(k)] = v
            end
        end

        # Axial rotation period and lon/lat, for centripetal acceleration
        axial_period::Float64 = atmosphere.CFG_axial_period
        longitude::Float64    = atmosphere.CFG_longitude
        latitude::Float64     = atmosphere.CFG_latitude
        if haskey(cfg["planet"], "axial_period")
            axial_period = Float64(cfg["planet"]["axial_period"])
        end

        # moist convection includes the latent heat, so do not count it twice
        mlt_moist::Bool = get(cfg["physics"], "convection_moist", atmosphere.CFG_mlt_moist)
        if mlt_moist && incl_convect && (incl_latent || !rainout)
            @error "Config: `convection_moist` requires `rainout=true` and `latent_heat=false`"
            return false
        end

        # Create atmosphere structure
        @debug "Instantiate atmosphere"
        atmos::atmosphere.Atmos_t = atmosphere.Atmos_t()

        # Setup atmosphere
        @debug "Setup atmosphere "
        if !atmosphere.setup!(atmos, paths.ROOT_DIR, output_dir,
                                String(cfg["files" ]["input_sf"]),
                                Float64(cfg["planet"]["instellation"]),
                                Float64(cfg["planet"]["s0_fact"]),
                                Float64(cfg["planet"]["albedo_b"]),
                                Float64(cfg["planet"]["zenith_angle"]),
                                Float64(cfg["planet"]["tmp_surf"]),
                                gravity, radius,
                                Int64(cfg["execution"]["num_levels"]),
                                p_surf,
                                p_top,
                                mf_dict, mf_path;

                                IO_DIR=io_dir,
                                res_dir=res_dir,
                                condensates=condensates,
                                coldtrap=coldtrap,
                                evap_efficiency=evap_efficiency,
                                metallicities=metallicities,
                                flag_gcontinuum   = cfg["physics"]["continua"],
                                flag_rayleigh     = cfg["physics"]["rayleigh"],
                                flag_aerosol      = get(cfg["physics"], "aerosol", atmosphere.CFG_flag_aerosol),
                                flag_cloud        = cfg["physics"]["cloud"],
                                aerosol_species   = aerosol_species,
                                benchmark_rt      = get(cfg["execution"], "benchmark_rt", atmosphere.CFG_benchmark_rt),
                                overlap_method    = cfg["physics"]["overlap_method"],
                                load_all_opacities = load_all_opacities,
                                real_gas          = real_gas,
                                helium_table      = helium_table,
                                demixing          = demixing,
                                thermo_functions  = cfg["physics"]["thermo_funct"],
                                use_all_vols      = use_all_vols,
                                use_all_gases     = use_all_gases,
                                surf_roughness=roughness, surf_windspeed=windspeed,
                                surf_level_density = Float64(get(cfg["execution"], "surf_level_density",
                                                                atmosphere.CFG_surf_level_density)),
                                skin_d=skin_d, skin_k=skin_k, tmp_magma=tmp_magma,
                                target_olr=target_olr,
                                flux_int=flux_int,
                                axial_period=axial_period,
                                longitude=longitude, latitude=latitude,
                                surface_material=surface_mat, albedo_s=albedo_s,
                                mlt_criterion=only(cfg["physics"]["convection_crit"][1]),
                                mlt_moist=mlt_moist,
                                mlt_kstop=get(cfg["physics"], "convection_kstop", atmosphere.CFG_mlt_kstop),
                                rfm_parfile=rfm_parfile,
                                κ_grey_lw=κ_grey_lw,
                                κ_grey_sw=κ_grey_sw
                        )
            @error "Could not setup atmosphere object"
            return false
        end

        # Allocate atmosphere
        if !atmosphere.allocate!(atmos,star_file; stellar_Teff=star_Teff)
            @error "Could not allocate atmosphere object"
            return false
        end

        # Frame dir
        if plt_ani
            @debug "Will animate"
            if !paths.is_safe_dir(atmos.FRAMES_DIR)
                @error "Frame directory is unsafe! Got: $(atmos.FRAMES_DIR)"
                return false
            end
            rm(atmos.FRAMES_DIR,force=true,recursive=true)
            mkdir(atmos.FRAMES_DIR)
        end

        # Configure deep atmospheric heating
        incl_deep::Bool = haskey(cfg["physics"],"deep_heating")
        if incl_deep
            dh = cfg["physics"]["deep_heating"]
            if ! all(k in keys(dh) for k in ["Pmid","Pwid","flux_rel","flux_abs","norm_method","domain","power_mode"])
                @error "Config: deep heating enabled but parameters are not set"
                @error "        you must provide `Pmid`, `Pwid`, `flux_rel`, `flux_abs`, `norm_method`, `domain`, and `power_mode`"
                return false
            end

            # Pass values, converting Bar->Pa where needed
            atmosphere.set_deep_heating!(atmos,
                                            Float64(dh["Pmid"])*1e5, Float64(dh["Pwid"]),
                                            Float64(dh["flux_rel"]), Float64(dh["flux_abs"]),
                                            dh["norm_method"],
                                            dh["domain"],
                                            dh["power_mode"]; verbose=true) || return false
        end


        # Set temperatures as appropriate
        if transparent
            # Make the atmosphere transparent. Also sets pressures to be small and turns
            #    off the gas opacity, scattering, continuum, etc.
            @debug "Making atmosphere transparent"
            atmosphere.make_transparent!(atmos)
        else
            # Set T(p) by looping over requests in the config.
            #     Each request may be a command, or an argument following a command
            if !setpt.request!(atmos, cfg["execution"]["initial_state"])
                @error "Could not set initial temperature profile"
                return false
            end
        end

        # Write initial state
        save.write_profile(atmos, joinpath(atmos.OUT_DIR,"prof_initial.csv"))

        # Run chemistry in the first instance
        chem_state = chemistry.calc_composition!(atmos, oceans, chem, rainout)
        if chem_state == 1
            @error "Chemistry failed!"
            return false
        end

        # Configure globe multicolumn calculation
        globe::Union{multicol.Globe_t,Nothing} = nothing
        is_multicol = haskey(cfg["planet"],"globe")
        if is_multicol

            # do not allow with single-column deep heating mode
            if atmos.deepheat_power_mode != "off"
                @error "Config: multi-column simulation incompatible with single-column deep heating mode"
                return false
            end
            incl_deep = true # need these fluxes to be calculated

            @info "Performing multi-column simulation"
            globe = multicol.Globe_t()

            # check that required keys are present
            if !haskey(cfg["planet"]["globe"], "lons") || !haskey(cfg["planet"]["globe"], "lats")
                @error "Config: must provide `globe.lons` and `globe.lats` for multicolumn simulation"
                return false
            end

            # construct globe object
            @debug "Setup globe"
            if !multicol.construct!(globe, atmos,
                                cfg["planet"]["globe"]["lons"],
                                cfg["planet"]["globe"]["lats"],
                                # TODO: arrays below should be calcualted in the multicol module, not provided by the user
                                cfg["planet"]["globe"]["redist_flux"],
                                cfg["planet"]["globe"]["redist_Pmid"] .* 1e5,
                                cfg["planet"]["globe"]["redist_Pwid"];
                                area_fraction=get(cfg["planet"]["globe"],
                                                  "area_fraction", nothing)
                                )
                @error "Could not construct globe object"
                return false
            end
        end


        # Loop over requested solvers
        return_success::Bool = true
        allowed_solvers::Array{String,1} = ["newton", "gauss", "levenberg"]
        sol = strip(lowercase(cfg["execution"]["solver"]))
        if isempty(sol)
            sol = "none"
        end
        @info "Solving with '$sol'"

        # No solve - just calc fluxes at the end
        if sol == "none"
            # Set cloud and aerosol profiles from condensation yields
            multicol.call_agnostic!( is_multicol ? globe : atmos,
                                    atmosphere.set_cloud!; from_yield=true)
            multicol.call_agnostic!( is_multicol ? globe : atmos,
                                    atmosphere.set_aerosols!)

            # Calculate fluxes and heating rates
            flux_checked = multicol.call_agnostic!(is_multicol ? globe : atmos,
                                    energy.calc_fluxes!,
                                    radiative=true, latent_heat=incl_latent,
                                    convective=incl_convect, sens_heat=incl_sens,
                                    conductive=incl_conduct,
                                    deep=incl_deep,
                                    calc_cf=Bool(cfg["plots"]["contribution"]),
                                    calc_hr=true)

            if is_multicol
                return_success &= (flux_checked && multicol.check_redist(globe))
            end

        # Transparent atmosphere solver
        elseif sol == "transparent"
            return_success &= solver.solve_transparent!(atmos, sol_type=sol_type,
                                conv_atol=conv_atol,
                                conv_rtol=conv_rtol,
                                max_steps=Int64(cfg["execution"]["max_steps"]))

        # Use the nonlinear requested solver
        elseif sol in allowed_solvers
            modplot::Int64 = 0
            if cfg["plots"]["at_runtime"]
                modplot = 1
            end
            method_idx = findfirst(==(sol), allowed_solvers)

            # Store kwargs in dict
            sol_kwargs::Dict{Symbol,Any} = Dict(
                :sol_type       => Int64(sol_type),
                :conduct        => Bool(incl_conduct),
                :chem           => Bool(chem),
                :convect        => Bool(incl_convect),
                :latent         => Bool(incl_latent),
                :sens_heat      => Bool(incl_sens),
                :deep           => Bool(incl_deep),
                :max_steps      => Int64(cfg["execution"]["max_steps"]),
                :max_runtime    => Float64(cfg["execution"]["max_runtime"]),
                :conv_atol      => Float64(conv_atol),
                :conv_rtol      => Float64(conv_rtol),
                :method         => Int64(method_idx),
                :rainout        => Bool(rainout),
                :oceans         => Bool(oceans),
                :dx_max         => Float64(cfg["execution"]["dx_max"]),
                :ls_method      => Int64(cfg["execution"]["linesearch"]),
                :conv_type      => Int64(conv_type),
                :easy_start     => Bool(cfg["execution"]["easy_start"]),
                :grey_start     => Bool(cfg["execution"]["grey_start"]),
                :modplot        => Int64(modplot),
                :save_frames    => Bool(plt_ani),
                :perturb_all    => Bool(cfg["execution"]["perturb_all"]),
                :broyden        => Bool(get(cfg["execution"], "broyden", false)),
                :dx_clip        => Bool(get(cfg["execution"], "dx_clip", false)),
                :dx_damp        => Float64(get(cfg["execution"], "dx_damp", 0.0)),
                :fd_rel         => Float64(get(cfg["execution"], "fd_rel", 1e-4)),
                :fd_abs         => Float64(get(cfg["execution"], "fd_abs", 1e-5)),
            )

            if is_multicol
                return_success &= solver.solve_globe!(globe,
                                            cfg["execution"]["globe_iters"];
                                            sol_kwargs...)
            else
                return_success &= solver.solve_energy!(atmos; sol_kwargs...)
            end

        # Invalid selection
        else
            @warn "Invalid solver '$sol'"
            return_success = false
        end

        @info "    done"
        if atmos.benchmark
            @info "Radiative transfer benchmarking statistics..."
            @info "    total evals: $(atmos.num_rt_eval) in $(atmos.tim_rt_eval/1e9) secs"
            @info "    performance: $(atmos.tim_rt_eval/atmos.num_rt_eval/1e9*1e3) ms/eval"
            @info @sprintf("    outgoing LW: %.3e W/m^2", atmos.flux_u_lw[1])
            @info @sprintf("    outgoing SW: %.3e W/m^2", atmos.flux_u_sw[1])
            @info @sprintf("    absorbed SW: %.3e W/m^2", atmos.flux_d_sw[1])
        end

        # RFM calculation?
        if atmos.flag_rfm
            @info "Running RFM line-by-line radiative transfer..."
            return_success &= rfm.run_rfm(atmos, rfm_wn_min, rfm_wn_max)
            @info "    done"
        end

        # Print information about ocean formation, if any
        for c in atmos.condensates
            if atmos.ocean_tot[c] > eps(0.0)
                @info @sprintf("Surface liquid %s mass: %.2e kg/m^2", c, atmos.ocean_tot[c])
            end
        end
        atmos.ocean_layers = ocean.dist_surf_liq(atmos.ocean_tot,
                                                    atmos.ocean_ob_frac,
                                                    atmos.ocean_cs_height,
                                                    atmos.rp)
        atmos.ocean_topliq = ocean.get_topliq(atmos.ocean_layers)
        atmos.ocean_maxdepth = ocean.get_maxdepth(atmos.ocean_layers)
        atmos.ocean_areacov = ocean.get_areacov(atmos.ocean_layers, atmos.ocean_ob_frac)
        if oceans
            @info @sprintf("Oceans cover %d%% area, max depth %g km",
                            atmos.ocean_areacov*100, atmos.ocean_maxdepth/1e3)
        end

        # Calculate and print information about photosphere
        atmosphere.calc_observed_rho!(atmos)
        @info @sprintf("Photosphere located at τ=%.2f and λ=%.2f μm",
                            atmos.transspec_ref_tau, atmos.transspec_ref_wl*1e6)
        @info @sprintf("    pressure: %.2f mbar, temperature: %.2f K",
                            atmos.transspec_p*0.01, atmos.transspec_tmp)
        @info @sprintf("    radius: %.2f R⊕, bulk density: %4.1f kg/m^3",
                             atmos.transspec_r/consts.R_earth, atmos.transspec_rho)

        # Print info about exobase
        diagnostics.estimate_exobase!(atmos)
        @info @sprintf("Exobase pressure %s %.2e bar",
                            atmos.exobase_in_domain ? "=" : "<",
                            atmos.exobase_p/1e5)

        # Paths and objects for saving/plotting
        if is_multicol
            arr_cols = globe.atmos_arr
            arr_sfxs = [@sprintf(".col%03d", i) for i in 1:length(globe.atmos_arr)]
        else
            arr_cols = [atmos]
            arr_sfxs = [""]
            if plt_glo
                @warn "Globe plotting requested for single-column simulation"
                plt_glo = false
            end
        end

        # Write arrays
        @info "Writing results"
        for (a,s) in zip(arr_cols, arr_sfxs)
            save.write_ncdf(a, joinpath(atmos.OUT_DIR,"atm$s.nc"))
        end

        # Make plots
        @info "Plotting results"
        plt_glo && plotting.plot_globe(globe, joinpath(atmos.OUT_DIR,"plot_globe.$plt_EXT"))
        plt_ani && plotting.animate(atmos.OUT_DIR, atmos.FRAMES_DIR)

        for (a,s) in zip(arr_cols, arr_sfxs)
            plt_cld && plotting.plot_cloud(a,       joinpath(a.OUT_DIR,"plot_cloud$s.$plt_EXT"))
            plt_aop && plotting.plot_aerosol_optics(a, joinpath(a.OUT_DIR,"plot_aerosol_optics$s.$plt_EXT"))
            plt_vmr && plotting.plot_vmr(a,         joinpath(a.OUT_DIR,"plot_vmrs$s.$plt_EXT"), size_x=600)
            plt_cff && plotting.plot_contfunc1(a,   joinpath(a.OUT_DIR,"plot_contfunc1$s.$plt_EXT"))
            plt_cff && plotting.plot_contfunc2(a,   joinpath(a.OUT_DIR,"plot_contfunc2$s.$plt_EXT"))
            plt_tau && plotting.plot_tau(a,        joinpath(a.OUT_DIR,"plot_tau$s.$plt_EXT"))
            plt_hgt && plotting.plot_radius(a,      joinpath(a.OUT_DIR,"plot_radius$s.$plt_EXT"))
            plt_tmp && plotting.plot_pt(a,          joinpath(a.OUT_DIR,"plot_ptprofile$s.$plt_EXT"), incl_magma=(sol_type==2))

            plt_flx && plotting.plot_fluxes(a, joinpath(a.OUT_DIR,"plot_fluxes$s.$plt_EXT"),
                                                incl_mlt=incl_convect, incl_eff=(sol_type==3),
                                                incl_cdct=incl_conduct, incl_latent=incl_latent,
                                                incl_deep=incl_deep)
            plt_emt && plotting.plot_emission(a, joinpath(a.OUT_DIR,"plot_emission$s.$plt_EXT"))
            plt_alb && plotting.plot_albedo(a, joinpath(a.OUT_DIR,"plot_albedo$s.$plt_EXT"))
        end


        # Deallocate atmosphere
        @debug "Deallocating memory"
        if is_multicol
            multicol.deconstruct!(globe)
        else
            atmosphere.deallocate!(atmos)
        end

        return return_success
    end


    """
    **Main function to be called by executable file.**

    This function parses the cfg file provided by the call arguments, sets up the output
    folders, and configures the logger. It then calls the `run_from_config` function.

    Returns:
    - `return_success::Bool`        flag for model success
    """
    function main(; cfg_path::String=consts.UNSET_STR)::Bool

        # Record start time
        tbegin = time()

        # Variables
        output_dir::String = consts.UNSET_STR
        clean_output::Bool = false

        # Open and validate config file
        if cfg_path == consts.UNSET_STR
            if length(ARGS)>0
                cfg_path = ARGS[1]
            else
                cfg_path = CFG_PATH_DEFAULT
            end
            @debug "Using configuration file at '$cfg_path'"
        end
        if !ispath(cfg_path)
            error("Cannot find configuration file at '$cfg_path'")
        end
        cfg = open_config(cfg_path)

        # Output folder (make if doesn't exist)
        output_dir = abspath(cfg["files"]["output_dir"])
        clean_output = Bool(cfg["execution"]["clean_output"])
        if clean_output || !isdir(output_dir)
            if !paths.is_safe_dir(output_dir)
                error("Output directory is unsafe! Got: $output_dir")
            end
            rm(output_dir,force=true,recursive=true)
            mkdir(output_dir)
        end

        # Logging
        verbosity::Int64 = cfg["execution"]["verbosity"]
        setup_logging(joinpath(output_dir, "agni.log"), verbosity)

        # Hello
        @debug "Hello"

        # Copy configuration file
        cp(cfg_path, joinpath(output_dir, "agni.toml"), force=true)

        # Run the model
        return_success = run_from_config(cfg)

        # Temp folders
        if clean_output && return_success
            @debug "Cleaning output folder"

            # chemistry
            dir_fastchem = joinpath(output_dir,"fastchem")
            fsrc = joinpath(dir_fastchem,"chemistry.dat")
            if isfile(fsrc)
                cp(fsrc, joinpath(output_dir,  "fc_gas.dat"), force=true)
            end
            fsrc = joinpath(dir_fastchem,"condensates.dat")
            if isfile(fsrc)
                cp(fsrc, joinpath(output_dir,  "fc_con.dat"), force=true)
            end
            rm(dir_fastchem,force=true,recursive=true)

            # other
            rm(joinpath(output_dir,"frames"),force=true,recursive=true)
            rm(joinpath(output_dir,"rfm"),   force=true,recursive=true)
        end

        # Finish up
        runtime = round(time() - tbegin, digits=2)
        @info @sprintf("Model runtime: %.2f seconds", runtime)
        @debug "Goodbye"

        return return_success
    end
    export main

end
