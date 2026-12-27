# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0


"""
**Module and functions for performing radiative transfer with RFM**

The RFM (Reference Forward Model) is a line-by-line radiative transfer code developed
by Anu Dudhia at Oxford. This module contains writies the required input files, runs it,
and parses the output to update the radiative fluxes in AGNI for post-processing.
"""
module rfm

    # Import modules
    using LoggingExtras
    using Printf

    # Local files
    import ..atmosphere
    import ..paths
    import ..sulfur

    # Species supported by RFM (https://eodg.atm.ox.ac.uk/RFM/rfm_spec.html#gaslist)
    const RFM_GASES::Array{String} = [
        # HITRAN
        "H2O", "CO2", "O3", "N2O", "CO", "CH4", "O2", "NO", "SO2", "NO2", "NH3", "HNO3",
        "OH", "HF", "HCl", "HBr", "HI", "ClO", "OCS", "H2CO", "HOCl", "N2", "HCN", "CH3Cl",
        "H2O2", "C2H2", "C2H6", "PH3", "COF2", "SF6", "H2S", "HCOOH", "HO2", "O", "ClONO2",
        "HOBr", "C2H4", "CH3OH", "CH3Br", "CH3CN", "CF4", "C4H2", "HC3N", "H2", "CS",
        "SO3", "C2N2", "COCl2", "SO", "CH3F", "GeH4", "CS2", "CH3I", "NF3", "C3H4", "CH3",
        # Extra
        "ClONO2", "N2O5", "SF6", "CCl4", "HNO4", "SF5CF3", "BrONO2", "ClOOCl", "CH3OH",
        ]

    """
    **Write atmospheric profile for RFM from current state.**

    Parameters:
    - `atmos::atmosphere.Atmos_t`       atmosphere data struct
    """
    function write_profile(atmos::atmosphere.Atmos_t)
        @debug "Write profile for RFM"

        # Convert arrays
        t_arr::Array{Float64} = reverse(atmos.tmpl) # K
        p_arr::Array{Float64} = reverse(atmos.pl) / 1e5  * 1e3 # mbar
        z_arr::Array{Float64} = reverse(atmos.rl .- atmos.rl[end]) / 1e3 # km

        # file counters
        ir::Int64 = 0
        nr::Int64 = 5

        # header
        outstr::String =  ""
        outstr *= "         $(atmos.nlev_l) ! Profile Levels\n"

        # height profile
        outstr *= "*HGT [km]\n"
        for i in 1:atmos.nlev_l
            # line break
            if ir >= nr
                ir=1
                outstr *= "\n"
            else
                ir += 1
            end
            # write next value
            outstr *= @sprintf(" %11.7f",z_arr[i])
        end

        # pressure profile
        ir=0
        outstr *="\n"
        outstr *= "*PRE [mb]\n"
        for i in 1:atmos.nlev_l
            if ir >= nr
                ir=1
                outstr *= "\n"
            else
                ir += 1
            end
            outstr *= @sprintf(" %.6e",p_arr[i])
        end

        # temperature profile
        ir=0
        outstr *= "\n"
        outstr *= "*TEM [K]\n"
        for i in 1:atmos.nlev_l
            if ir >= nr
                ir=1
                outstr*="\n"
            else
                ir += 1
            end
            outstr *= @sprintf(" %8.3f", t_arr[i])
        end


        # moles of true gas and share of S2 in the sulfur vapour, at the T and P of each level
        n_arr = ones(Float64, atmos.nlev_l)
        s_arr = ones(Float64, atmos.nlev_l)
        if atmos.sulfur_vapour
            x_S = vcat(atmos.gas_vmr["S2"][1], atmos.gas_vmr["S2"])
            split_l = reverse(sulfur.sulfur_split.(atmos.tmpl, atmos.pl, x_S))
            n_arr, s_arr = getindex.(split_l, 1), getindex.(split_l, 2)
        end

        # gases
        for g in atmos.gas_names

            # get mixing ratio and extend, then for the true gas; of the sulfur vapour, only S2 has lines
            x_arr = reverse(atmos.gas_vmr[g])
            push!(x_arr, x_arr[end])
            x_arr ./= n_arr
            if g == "S2"
                x_arr .*= s_arr
            end

            # clamp range
            clamp!(x_arr, 0.0, 1.0)

            # convert units to ppmv
            x_arr *= 1e6

            # reduce VMR by small fraction so that total VMR is not >1
            x_arr *= 1-1e-7

            # write profile for this  gas
            ir=0
            outstr *="\n"
            outstr *= "*$g [ppmv]\n"
            for i in 1:atmos.nlev_l
                if ir >= nr
                    ir=1
                    outstr*="\n"
                else
                    ir += 1
                end
                outstr *= @sprintf(" %9.7e",x_arr[i])
            end
        end
        outstr *= "\n "

        # write profile to file
        open(joinpath(atmos.rfm_work,"profile.atm"),"w") do hdl
            write(hdl,outstr)
        end
    end

    """
    **Write driver for RFM from current state.**

    See documentation for explanation of each section:
        https://eodg.atm.ox.ac.uk/RFM/sum/rfm_sections.html

    Parameters:
    - `atmos::atmosphere.Atmos_t`       atmosphere data struct
    - `numin::Float64`                  minimum wavenumber [cm-1]
    - `numax::Float64`                  maximum wavenumber [cm-1]
    - `nures::Float64`                  resolution on wavenumber [cm-1]
    """
    function write_driver(atmos::atmosphere.Atmos_t,
                            numin::Float64, numax::Float64, nures::Float64)

        @debug "Write driver file for RFM"

        # Validate wavenumber parameters
        if numin > numax
            numin, numax = numax, numin
        end
        if nures > 1.0
            @warn "Clipping wavenumber resolution to 1 cm^-1"
            nures = 1.0
        end
        numax = max(numax, numin+nures*2) # must do at least two points

        # Header
        outstr::String = "*HDR\n  RFM flux observing downwards from TOA \n"

        # Flags
        outstr *= "*FLG\n  NAD RAD SFC \n"

        # Spectral regions
        outstr *= @sprintf("*SPC\n  %.4f %.4f %.4f \n", numin, numax, nures)

        # Gases
        outstr *= "*GAS\n  "
        for g in atmos.gas_names
            if g in RFM_GASES
                outstr *= "$g(1) "
            end
        end
        outstr *= "\n"

        # Path to profile
        outstr *= "*ATM\n  $(joinpath(atmos.rfm_work,"profile.atm")) \n"

        # Secant of viewing angle
        outstr *= "*SEC\n  $(secd(atmos.zenith_degrees)) \n"

        # Surface properties
        outstr *= "*SFC\n"
        outstr *= "  temsfc=$(atmos.tmp_surf) \n"
        outstr *= "  emssfc=$(1-atmos.albedo_s) \n"
        outstr *= "  hgtsfc=0.0 \n"

        # LbL par file (HITRAN format)
        outstr *= "*HIT\n  $(atmos.rfm_parfile) \n"

        # Output file
        outstr *= "*OUT\n  radfil=$(joinpath(atmos.rfm_work, "fluxes.asc")) \n"

        # End driver table
        outstr *= "*END\n "

        # write driver content to file
        driver_path = joinpath(atmos.rfm_work,"rfm.drv")
        open(driver_path,"w") do hdl
            write(hdl,outstr)
        end
    end

    """
    **Run RFM radiative transfer with nadir-viewing geometry**

    Parameters:
    - `atmos::atmosphere.Atmos_t`   atmosphere data struct
    - `numin::Float64`              minimum wavenumber [cm-1]
    - `numax::Float64`              maximum wavenumber [cm-1]
    - `nures::Float64`              resolution on wavenumber [cm-1]
    - `keeplog::Bool`               whether to keep RFM log file

    Returns:
    - `succ::Bool`                  success?
    """
    function run_rfm(atmos::atmosphere.Atmos_t,
                        numin::Float64, numax::Float64;
                        nures::Float64=1.0,
                        keeplog::Bool=false)::Bool
        # Write required files
        write_profile(atmos)
        write_driver(atmos, numin, numax, nures)

        # Locate executable
        #     Options for Julia ARCH variable:
        #     https://github.com/JuliaLang/julia/blob/f6d725adbf6d03a0ddd85ac5a2594be6ef8db69a/src/Makefile#L45
        if Sys.isapple() && Sys.ARCH == :aarch64
            @debug "Run RFM (MacOS binary)"
            execpath = joinpath(atmos.BLOBS_DIR, "rfm-arm64-macos")
        elseif Sys.islinux() && Sys.ARCH == :x86_64
            @debug "Run RFM (Linux binary)"
            execpath = joinpath(atmos.BLOBS_DIR, "rfm-amd64-linux")
        else
            @warn "Only Linux(x86_64) and MacOS(ARM64) architectures are supported"
            return false
        end

        # Log file path
        rfm_log = joinpath(atmos.rfm_work, "rfm.log")
        rm(rfm_log, force=true) # remove old log if exists

        # Construct command
        cmd = `$execpath` # path to RFM executable
        cmd = setenv(cmd, dir=atmos.rfm_work) # run inside working directory
        cmd = pipeline(cmd, stdout=rfm_log) # pipe output to logfile

        # Run subprocess
        try
            run(cmd)
        catch err
            @warn "Failed to run RFM" exception=(err, catch_backtrace())
            return false
        end

        # Check that log file doesn't contain error messages
        logstr = read(rfm_log, String)
        if any([occursin(s, logstr) for s in ["F-", "error", "fail"]])
            @warn "Failed to run RFM. Check log file for details: $rfm_log"
            return false
        elseif !keeplog
            rm(rfm_log, force=true) # remove log file if successful
        end

        # Get output from RFM
        return read_fluxes(atmos)
    end

    """
    **Read radiative fluxes calculated by RFM**
    """
    function read_fluxes(atmos::atmosphere.Atmos_t)::Bool
        @debug "Read fluxes from RFM"

        # output file path
        outpath = joinpath(atmos.rfm_work, "fluxes.asc")
        if !isfile(outpath)
            @warn "Could not find RFM output file: $outpath"
            return false
        end

        # file header info
        numin::Float64  = 0.0       # min wavenumber from file [cm-1]
        nures::Float64  = 0.0       # wavenumber resolution from file [cm-1]

        # read the file
        headstr::String = ""   # ASCII, header info
        datastr::String = ""   # ASCII, full flux data
        open(outpath,"r") do f
            # loop through lines
            idx::Int64 = -1
            linestr::String = ""   # string containing content from line
            while !eof(f)
                # read next line
                linestr = readline(f)

                # skip comments
                if startswith(linestr,'!')
                    continue
                end
                idx += 1

                # first line is header
                if idx == 0
                    headstr = linestr
                    continue
                end

                # all other lines are data ...
                datastr *= chomp(strip(linestr))
            end
        end # close fluxes file

        # parse header
        atmos.rfm_npts = parse(Int, split(headstr)[1])
        numin = parse(Float64, split(headstr)[2])
        nures = parse(Float64, split(headstr)[3])

        # check grid regularity
        if nures <= 0
            @warn "Cannot parse irregular wavenumber grid"
            return false
        end

        # set wavenumber array
        atmos.rfm_wn = collect(Float64, range(start=numin,length=atmos.rfm_npts,step=nures))

        # set flux array
        atmos.rfm_fl = zero(atmos.rfm_wn)
        for (idx,val) in enumerate(split(datastr))
            atmos.rfm_fl[idx] = parse(Float64, val)
        end

        # convert flux units to [erg/(s cm2 cm-1)]
        atmos.rfm_fl *= 1e-9 * 1e7 * pi

        return true
    end

end # end module
