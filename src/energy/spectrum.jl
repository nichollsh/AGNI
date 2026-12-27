# This file is part of AGNI. License is Apache-2.0: https://apache.org/licenses/LICENSE-2.0


"""
**Contains the spectrum module, for updating the SOCRATES spectral files**

Specifically for SOCRATES. Inserts solar flux, thermal source function, and scattering
data into the spectral files using SOCRATES utilities.
"""
module spectrum

    using LoggingExtras
    using Printf
    using LinearAlgebra
    import Interpolations: interpolate, Gridded, Linear, Flat, extrapolate, Extrapolation
    import DelimitedFiles:readdlm

    import ..paths: RAD_DIR, get_avail_space
    import ..consts: SMALLFLOAT, BIGFLOAT
    import ..phys
    include(joinpath(RAD_DIR, "julia", "gen", "input_head_pcf.jl"))

    # Constants
    const PRECISION_DEFAULT::String = "double"
    const THERMAL_MIN::Float64 = 25.0
    const THERMAL_MAX::Float64 = 6000.0     # K
    const THERMAL_STP::Float64 = 5.0        # this substantially impacts the `prep_spec` runtime

    """
    **Get the version of SOCRATES being used.**

    Arguments:
    - `RAD_DIR::String`  Path to SOCRATES directory

    Returns:
    - `version::String`  Version string from SOCRATES `version` file
    """
    function get_socrates_version(RAD_DIR::String)::String
        version_file::String = joinpath(RAD_DIR, "version")
        if !isfile(version_file)
            @warn "SOCRATES version not found: '$(version_file)'"
            return UNSET_STR
        end
        return readchomp(version_file)
    end

    """
    **Get SOCRATES precision as a string**

    Arguments:
    - `SOCRATES`        The main module of the SOCRATES julia library

    Returns:
    - `prec::String`    Floating point precision (quad, double, single)
    """
    function get_socrates_precision(SOCRATES)::String
        if !isdefined(SOCRATES, :SOCRATES_REAL_BYTES)
            @warn "SOCRATES precision not defined; assuming double"
            return PRECISION_DEFAULT
        end

        if SOCRATES.SOCRATES_REAL_BYTES == 16
            return "quad"
        elseif SOCRATES.SOCRATES_REAL_BYTES == 8
            return PRECISION_DEFAULT
        elseif SOCRATES.SOCRATES_REAL_BYTES == 4
            return "single"
        else
            @warn "SOCRATES precision unrecognised; assuming double"
            return PRECISION_DEFAULT
        end
    end

    """
    **Count the number of gaseous absorbers in a SOCRATES spectral file.**

    Arguments:
    - `spec_file::String`   Path to spectral file

    Returns:
    - `num_gases::Int64`    Number of gaseous absorbers, or -1 if not found
    """
    function count_gases(spec_file::String)::Int

        if !isfile(spec_file)
            @warn "Spectral file not found: '$spec_file'"
            return -1
        end

        # Read file and search for the gas count line
        @debug "Counting gaseous absorbers in spectral file"
        lines = readlines(spec_file)
        for line in lines
            if contains(line, "Total number of gaseous absorbers")
                # Extract the number from the line
                # Format: "Total number of gaseous absorbers =     6"
                parts = split(line, "=")
                if length(parts) == 2
                    num_str = strip(parts[2])
                    try
                        return parse(Int, num_str)
                    catch
                        @warn "Could not parse gas count from line: '$line'"
                        return -1
                    end
                else
                    @warn "Unexpected format for gas count line: '$line'"
                    return -1
                end
            end
        end

        @warn "Could not find 'Total number of gaseous absorbers' in spectral file"
        return -1
    end

    """
    **Format a row of the aerosol list in block 0 of a SOCRATES spectral file.**

    SOCRATES reads these rows with the Fortran format `(i5, 7x, i5, 7x, a)`.

    Arguments:
    - `index::Int`      Index of the aerosol within the spectral file
    - `type::Int`       Aerosol type number
    - `title`           Aerosol name

    Returns:
    - `row::String`     Formatted row
    """
    function format_aerosol_row(index::Int, type::Int, title::AbstractString)::String
        if !(0 < index < 100000) || !(0 < type < 100000)
            error("Aerosol index ($index) and type ($type) must be in the range 1-99999")
        end
        return @sprintf("%5d%7s%5d%7s%s ", index, "", type, "", title)
    end

    """
    **Read the band edges from a SOCRATES spectral file.**

    Parses block 1 of the spectral file directly, so that it can be used before the file is
    loaded into SOCRATES.

    Arguments:
    - `spec_file::String`   Path to spectral file

    Returns:
    - `bands::Matrix{Float64}`  Band edges [m], with size (nbands, 2)
    """
    function read_band_edges(spec_file::String)::Matrix{Float64}
        if !isfile(spec_file)
            error("Spectral file not found: '$spec_file'")
        end
        lines = readlines(spec_file)
        i0 = findfirst(l->startswith(l, "*BLOCK: TYPE =    1"), lines)
        isnothing(i0) && error("Could not find block 1 in spectral file '$spec_file'")

        rows = Vector{Float64}[]
        for l in lines[i0+1:end]
            startswith(l, "*END") && break
            vals = tryparse.(Float64, split(l))
            if (length(vals) == 3) && !any(isnothing, vals)
                push!(rows, [vals[2], vals[3]])
            end
        end
        isempty(rows) && error("Could not parse band edges from '$spec_file'")
        return permutedims(hcat(rows...))
    end

    """
    **Get the names of all gases known to SOCRATES.**

    Arguments:
    - `SOCRATES`                    SOCRATES module
    - `socrates_version::String`    Version of SOCRATES

    Returns:
    - `header_gas::Vector{String}`  Gas names, indexed by SOCRATES gas type
    """
    function socrates_gas_list(SOCRATES, socrates_version::String)::Vector{String}
        if startswith(socrates_version, "24")
            return String.(SOCRATES.input_head_pcf.header_gas)
        else
            return String.(SOCRATES.gas_list_pcf.header_gas)
        end
    end

    """
    **Get the names of the gases in a spectrum loaded into SOCRATES.**

    Arguments:
    - `spec`                        Spectrum loaded into SOCRATES (`StrSpecData`)
    - `header_gas::Vector{String}`  Names of all gases known to SOCRATES, from `socrates_gas_list`

    Returns:
    - `names::Vector{String}`       Gas names, in the order of the spectral file
    """
    function spectrum_gas_names(spec, header_gas::Vector{String})::Vector{String}
        return [header_gas[spec.Gas.type_absorb[i]] for i in 1:spec.Gas.n_absorb]
    end

    """
    **Get the names of the gases that absorb in at least one band of a loaded spectrum.**

    When SOCRATES loads only some gases of a spectral file, it removes the other gases from the
    list of absorbers in each band, while keeping them in the list of gases.

    Arguments:
    - `spec`                        Spectrum loaded into SOCRATES (`StrSpecData`)
    - `names::Vector{String}`       Gas names of the spectrum, from `spectrum_gas_names`

    Returns:
    - `absorbing::Vector{String}`   Names of the gases that absorb in at least one band
    """
    function absorbing_gas_names(spec, names::Vector{String})::Vector{String}
        gas = spec.Gas
        absorbing = Set{Int}()
        for b in 1:spec.Basic.n_band, j in 1:gas.n_band_absorb[b]
            push!(absorbing, gas.index_absorb[j, b])
        end
        return [names[i] for i in sort!(collect(absorbing))]
    end

    """
    **Remove the generalised continua of other gases from a loaded spectrum.**

    SOCRATES keeps all continua when it loads only some gases of a spectral file, so this
    removes from each band the continua whose two gases are not both in `keep_gases`. A band
    whose major absorber is a continuum that would be removed is left unchanged.

    Arguments:
    - `spec`                        Spectrum loaded into SOCRATES (`StrSpecData`)
    - `names::Vector{String}`       Gas names of the spectrum, from `spectrum_gas_names`
    - `keep_gases::Vector{String}`  Gases whose continua are kept

    Returns:
    - `n_removed::Int`              Number of continua removed, summed over bands
    """
    function remove_unused_continua!(spec, names::Vector{String},
                                        keep_gases::Vector{String})::Int
        cont = spec.ContGen
        if cont.n_cont < 1
            return 0
        end
        used(ic) = (names[cont.index_cont_gas_1[ic]] in keep_gases) &&
                   (names[cont.index_cont_gas_2[ic]] in keep_gases)
        n_removed::Int = 0
        for b in 1:spec.Basic.n_band
            n = cont.n_band_cont[b]
            keep = [cont.index_cont[j, b] for j in 1:n if used(cont.index_cont[j, b])]
            if (cont.l_cont_major[b] != 0) && (isempty(keep) || keep[1] != cont.index_cont[1, b])
                continue
            end
            for (j, ic) in enumerate(keep)
                cont.index_cont[j, b] = ic
            end
            cont.n_band_cont[b] = length(keep)
            n_removed += n - length(keep)
        end
        return n_removed
    end

    """
    **Append aerosols with runtime-calculated optical properties to a spectral file.**

    Adds each aerosol to the list in block 0, and appends a block of type 11 (dry aerosol,
    one phase function moment) with the provided band-averaged properties. This must be
    applied after any modifications made using `prep_spec`, since `prep_spec` does not
    recognise aerosol type numbers outside of those defined by SOCRATES.

    Arguments:
    - `work_file::String`           Path to spectral file to modify in-place
    - `names::Vector{String}`       Aerosol names
    - `types::Vector{Int}`          Aerosol type numbers
    - `k_abs::Vector{Vector{Float64}}`  Mass absorption coefficients per band [m2 kg-1]
    - `k_sca::Vector{Vector{Float64}}`  Mass scattering coefficients per band [m2 kg-1]
    - `g::Vector{Vector{Float64}}`      Asymmetry parameters per band

    Returns:
    - `success::Bool`               function executed successfully
    """
    function append_custom_aerosols!(work_file::String, names::Vector{String},
                                        types::Vector{Int},
                                        k_abs::Vector{Vector{Float64}},
                                        k_sca::Vector{Vector{Float64}},
                                        g::Vector{Vector{Float64}})::Bool
        if !isfile(work_file)
            @warn "Spectral file not found: '$work_file'"
            return false
        end
        nadd = length(names)
        if any(length.([types, k_abs, k_sca, g]) .!= nadd)
            @warn "Inconsistent number of aerosols passed to append_custom_aerosols!"
            return false
        end
        if nadd == 0
            return true
        end

        lines = readlines(work_file)

        # Number of bands
        i_nb = findfirst(l->startswith(l, "Number of spectral bands"), lines)
        if isnothing(i_nb)
            @warn "Could not find number of bands in spectral file"
            return false
        end
        nband = parse(Int, strip(split(lines[i_nb], "=")[2]))

        # Validate properties
        for i in 1:nadd
            if any(length.([k_abs[i], k_sca[i], g[i]]) .!= nband)
                @warn "Aerosol '$(names[i])' properties do not match number of bands ($nband)"
                return false
            end
            if !all(isfinite, k_abs[i]) || !all(isfinite, k_sca[i]) || !all(isfinite, g[i])
                @warn "Aerosol '$(names[i])' has non-finite optical properties"
                return false
            end
            if any(k_abs[i] .< 0.0) || any(k_sca[i] .< 0.0) || any(abs.(g[i]) .> 1.0)
                @warn "Aerosol '$(names[i])' has unphysical optical properties"
                return false
            end
        end

        # Existing aerosol count
        i_na = findfirst(l->startswith(l, "Total number of aerosols"), lines)
        if isnothing(i_na)
            # Create header, before the first *END
            i_end = findfirst(l->startswith(l, "*END"), lines)
            if isnothing(i_end)
                @warn "Could not find first '*END' when adding aerosol header"
                return false
            end
            insert!(lines, i_end, "List of indexing numbers of aerosols.")
            insert!(lines, i_end+1, "Index       Aerosol(type number and name)")
            insert!(lines, 4, "Total number of aerosols =    0")
            i_na = 4
        end
        n_old = parse(Int, strip(split(lines[i_na], "=")[2]))

        # Aerosol list in block 0
        i_hd = findfirst(l->startswith(l, "Index       Aerosol"), lines)
        if isnothing(i_hd)
            @warn "Could not find aerosol list in spectral file"
            return false
        end
        for i in 1:nadd
            insert!(lines, i_hd + n_old + i, format_aerosol_row(n_old+i, types[i], names[i]))
        end
        lines[i_na] = @sprintf("Total number of aerosols = %5d", n_old + nadd)

        # Append block 11 for each aerosol
        for i in 1:nadd
            push!(lines, "*BLOCK: TYPE =   11: SUBTYPE =    0: VERSION =    2")
            push!(lines, "Scattering parameters for dry aerosols.")
            push!(lines, @sprintf("Index of species = %5d  %s", n_old+i, names[i]))
            push!(lines, "Number of terms in phase function =     1")
            push!(lines, "Band        Absorption          Scattering          Phase fnc")
            push!(lines, "            (m2.kg-1)           (m2.kg-1)")
            for b in 1:nband
                push!(lines, @sprintf("%5d     %16.9E    %16.9E    %16.9E",
                                        b, k_abs[i][b], k_sca[i][b], g[i][b]))
            end
            push!(lines, "*END")
        end

        open(work_file, "w") do f
            write(f, join(lines, "\n"))
            write(f, "\n")
        end
        return true
    end

    """
    **Insert aerosol header information into a SOCRATES spectral file.**

    Arguments:
    - `work_file::String`          Path to spectral file to modify in-place
    - `species::Array{String,1}`   List of aerosol species names

    Returns:
    - `success::Bool`              function executed successfully
    """
    function insert_aerosol_header(work_file::String, species::Array{String,1})::Bool

        # Read file into memory
        lines = readlines(work_file)

        # Check that file does not already contain aerosol header information
        for l in lines
            if contains(l, "aerosols")
                @warn "Spectral file already contains aerosol header information"
                return false
            end
        end

        # Loop through aerosols
        block0_lines = [
            "List of indexing numbers of aerosols.",
            "Index       Aerosol(type number and name)",
        ]
        num_aer = 0
        for (i,s) in enumerate(input_head_pcf.aerosol_suffix)
            if s in species
                num_aer += 1
                push!(block0_lines,
                        format_aerosol_row(num_aer, i, strip(input_head_pcf.aerosol_title[i])))
            end
        end

        # List number of aerosols near the top of file
        insert!(lines, 4, "Total number of aerosols =    $num_aer")

        # Match previous insertion before first `*BLOCK: TYPE =    1`.
        block_idx = -1
        for l in lines
            if startswith(l, "*END")
                block_idx = findfirst(==(l), lines)
                break
            end
        end
        if block_idx < 1
            @warn "Could not find first '*END' when injecting aerosol header"
            return false
        end

        # Insert aerosol header lines into file
        foreach(l -> insert!(lines, block_idx, l), reverse(block0_lines))

        # Overwrite with modified file
        open(work_file, "w") do f
            write(f, join(lines, "\n"))
            write(f, "\n")
        end
        return true
    end

    """
    **Generate blackbody stellar spectrum.**

    Arguments:
    - `Teff::Float64`       Star's photospheric effective temperature
    - `S0::Float64`         Bolometric instellation received by planet [W m-2]

    Returns:
    - `wl::Array`           Wavelength array [nm]
    - `fl::Array`           Flux array [erg s-1 cm-2 nm-1]
    """
    function blackbody_star(Teff::Float64, S0::Float64)::Tuple{Array{Float64,1}, Array{Float64,1}}

        @debug "Generate blackbody stellar spectrum"

        # Generate wavelength array (1 nm linear spacing from 0.5 nm to 100 μm)
        wl::Array{Float64, 1} = collect(Float64, range(start=1.0, stop=100e3, step=1.0))
        fl::Array{Float64, 1} = zero(wl)

        # Calculate fluxes at star surface [W m-2 nm-1]
        fl[:] .= phys.evaluate_planck.(wl[:], Teff)

        # Convert to [erg s-1 cm-2 nm-1]
        fl *= 1e7

        # Calculate scaling factor to account for Rstar and Separation
        #    S0 = σT^4 * (R/a)^2
        # Apply scaling factor to fl array, to get spectrum at planet's TOA
        fl *= S0 / ( phys.σSB * Teff^4)

        # Limit range on fl to prevent numerical problems
        clamp!(fl, SMALLFLOAT, BIGFLOAT)

        return wl, fl
    end

    """
    **Load stellar spectrum from a text file.**

    Doesn't matter where the flux is scaled to, because SOCRATES will normalise it.

    Arguments:
    - `path::String`        Path to the file

    Returns:
    - `wl::Array`           Wavelength array [nm]
    - `fl::Array`           Flux array [erg s-1 cm-2 nm-1]
    """
    function load_from_file(path::String)::Tuple{Array{Float64,1}, Array{Float64,1}}

        @debug "Read stellar spectrum from file"

        if isfile(path)
            spec_data = readdlm(abspath(path), Float64; header=false, skipstart=2)
        else
            @warn "Cannot find stellar spectrum at '$path'"
            return zeros(Float64, 1), zeros(Float64, 1)
        end

        return spec_data[:,1], spec_data[:,2]
    end


    """
    **Write a stellar spectrum in the SOCRATES format.**

    Will down-bin spectrum if the resolution is too high.

    Arguments:
    - `wl::Array`           Wavelength array [nm]
    - `fl::Array`           Flux array [erg s-1 cm-2 nm-1]
    - `star_file::String`   Path to output file
    - `nbins_max::Int64`    Maximum number of points in the spectrum

    Returns:
    - `success::Bool`       function executed successfully
    """
    function write_to_socrates_format(wl::Array{Float64,1}, fl::Array{Float64,1},
                                        star_file::String, nbins_max::Int64=99900)::Bool

        len_wl::Int64 = length(wl)
        len_fl::Int64 = length(fl)
        socrates_nbins_max::Int64 = Int64(1e5 - 3)  # do not change this
        tgt_bins::Int64 = min(nbins_max, len_wl, socrates_nbins_max)

        # Validate
        if len_wl != len_fl
            @warn "Stellar wavelength and flux arrays have different lengths"
            return false
        end
        if len_wl < 2
            @warn "Loaded stellar spectrum is too short!"
            return false
        end
        if minimum(wl) < SMALLFLOAT
            @warn "Minimum wavelength is too small"
            return false
        end
        if wl[2] < wl[1]
            @warn "Stellar wavelength array must be strictly ascending"
            return false
        end
        clamp!(fl, SMALLFLOAT, BIGFLOAT)  # Clamp values

        # warn about non-critical problems
        if len_wl < 500
            @warn "Loaded stellar spectrum is very short!"
        end

        # Ensure that wl array has no duplicates
        # https://discourse.julialang.org/t/unique-indices-method-similar-to-matlab/34446/3
        unique_mask::Array{Int64} = unique(z -> wl[z], 1:length(wl))
        wl = wl[unique_mask]
        fl = fl[unique_mask]

        # Bin data to required number of bins...

        # Log data first
        lfl = log10.(fl)
        lwl = log10.(wl)

        # Downsample spectrum onto N=tgt_bins, logwavelength space
        itp = extrapolate(interpolate((lwl,),lfl, Gridded(Linear())), Flat())
        bin_c = collect(range(start=lwl[1],  stop=lwl[end], length=tgt_bins))
        bin_v = zeros(Float64, tgt_bins)
        @. bin_v = itp(bin_c)

        # new arrrays
        owl = zeros(Float64, tgt_bins)
        ofl = zeros(Float64, tgt_bins)
        @. owl = 10.0 .^ bin_c
        @. ofl = 10.0 .^ bin_v

        # Convert units
        owl *= 1.0e-9  # [nm] -> [m]
        ofl *= 1.0e6   # [erg s-1 cm-2 nm-1] -> [W m-3]

        # Write file
        @debug "Writing stellar spectrum to SOCRATES format"
        len_new::Int64 = length(owl)
        open(star_file, "w") do f

            # Header
            write(f, "Star spectrum at TOA. Created by AGNI. \n")
            write(f, "      WAVELENGTH        IRRADIANCE\n")
            write(f, "          (m)               (W/m3)\n")
            write(f, "*BEGIN_DATA\n")

            # Body
            for i in 1:len_new
                @printf(f, "      %1.7e      %1.7e\n", owl[i],ofl[i])
            end

            # Footer
            write(f, "*END\n")
            write(f, " ")
        end

        return true
    end


    """
    **Insert a stellar spectrum, Rayleigh coeffs, and aerosol properties into a SOCRATES spectral file.**

    Will not overwrite the original file.

    Inserts stellar spectrum first, then Rayleigh coefficients, then aerosol properties.
    The aerosol .avg files must already exist. The stellar spectrum must already exist.

    Arguments:
    - `RAD_DIR::String`          Path to SOCRATES directory.
    - `orig_file::String`        Path to original spectral file.
    - `star_file::String`        Path to file containing stellar spectrum in SOC format.
    - `outp_file::String`        Path to output spectral file.
    - `insert_rscatter::Bool`    Calculate Rayleigh scattering coefficients?
    - `insert_aerosol::Bool`     Insert aerosol parametrizations?
    - `aerosol_avg_files::Dict`  Paths to aerosol .avg files (if `insert_aerosol=true`)

    Returns:
    - `success::Bool`            function executed successfully
    """
    function insert_blocks(RAD_DIR::String,
                            orig_file::String, star_file::String, outp_file::String,
                            insert_rscatter::Bool, insert_aerosol::Bool;
                            aerosol_avg_files::Dict{String,String}=Dict())::Bool

        # Validate thermal source function parameters
        if any([THERMAL_MIN < 0.0, THERMAL_MAX < 0.0, THERMAL_STP <= 0.0])
            @warn "THERMAL_MIN, THERMAL_MAX, and THERMAL_STP must be positive"
            return false
        end
        if (THERMAL_MAX - THERMAL_MIN) < THERMAL_STP
            @warn "THERMAL_MAX - THERMAL_MIN must be greater than THERMAL_STP"
            return false
        end
        thermal_num = Int64(floor((THERMAL_MAX - THERMAL_MIN) / THERMAL_STP)) + 1
        @debug "Source function tabulated from $(THERMAL_MIN) K to $(THERMAL_MAX) K"
        @debug "    Using steps of $(THERMAL_STP) K, with N=$(thermal_num) points"

        # Inputs to prep_spec
        prep_spec = abspath(RAD_DIR,"bin","prep_spec")
        @debug "Using prep_spec at: "*prep_spec
        star_inputs = [
            # ask prep_spec to tabulate the thermal source function
            "6","n","T",
            @sprintf("%.0f %.0f", THERMAL_MIN, THERMAL_MAX), # temperature min and max
            @sprintf("%.0f", thermal_num), # number of temperature points

            # ask prep_spec to insert a stellar spectrum from the provided file
            "2","n",star_file,

            # exit prep_spec
            "y"
            ]

        # Check files exist
        if !isfile(orig_file)
            @warn "Original spectral file not found: '$orig_file'"
            return false
        end
        if !isfile(star_file)
            @warn "Stellar spectrum file not found: '$star_file'"
            return false
        end

        # Check file sizes
        total_size::Int64 = filesize(orig_file) + filesize(star_file)
        @debug "Total size of SOCRATES input files: $(total_size / 1e6) MB"

        # Copy original file to output file
        if get_avail_space(dirname(outp_file)) < total_size
            @warn "Not enough disk space to copy spectral file"
            return false
        end
        # The copies are real files with write permission, because prep_spec edits them
        for ext in ("", "_k")
            dest = cp(orig_file*ext, outp_file*ext; force=true, follow_symlinks=true)
            filemode(dest) & 0o200 == 0 && chmod(dest, filemode(dest) | 0o200)
        end

        # Count number of gaseous absorbers in file, for later use
        num_gases = count_gases(outp_file)
        if num_gases < 0
            @warn "Failed to parse gaseous absorbers in spectral file"
            return false
        end

        # Add all aerosol header information into spectral file
        if insert_aerosol
            insert_aerosol_header(outp_file, [s for s in keys(aerosol_avg_files)]) || return false
        end

        # Check that aerosol .avg files exist
        for avgfile in values(aerosol_avg_files)
            if !isfile(avgfile)
                @warn "Aerosol .avg file not found: '$avgfile'"
                return false
            end
        end

        # Write executable
        execpath::String = tempname() * "_agni_insert_stellar.sh"
        execlog::String = execpath * ".log"
        @debug "Wrapping script: $execpath"
        rm(execpath, force=true)
        open(execpath, "w") do f

            # exec prep_spec
            write(f, prep_spec*" <<-EOF\n")

            # paths
            write(f, outp_file*" \n")
            write(f, "a \n") # modify output file in-place

            # write(f, "n \n") # write to new file
            # write(f, outp_file*" \n")

            # write thermal source function + stellar spectrum
            for inp in star_inputs
                write(f, inp*" \n")
            end

            # write rayleigh coefficients
            todo_str = "Inserting stellar spectrum"
            if insert_rscatter
                todo_str *= ", Rayleigh coefficients"
                write(f, "3 \n")       #  block 3, please
                write(f, "c \n")       #  custom composition
                write(f, "a \n")       #  all gases

                # If there's only one gas, add an extra 'y' confirmation
                if (num_gases == 1) && !startswith(get_socrates_version(RAD_DIR), "24")
                    write(f, "y \n")
                end
            end

            # write aerosol properties
            if insert_aerosol
                todo_str *= ", aerosol properties"

                for avgfile in values(aerosol_avg_files)
                    write(f, "11 \n")
                    write(f, avgfile*" \n")
                    # write(f, "y \n")
                end
            end

            @info todo_str

            # exit prep_spec
            write(f, "-1 \n")
            write(f, "EOF\n")
            write(f, " ")
        end

        # Check file exists
        if !isfile(execpath)
            @warn "Failed to write executable script: '$execpath'"
            return false
        end

        # Run executable
        @debug "Running prep_spec now"
        try
            ps = run(pipeline(`bash $execpath`, stdout=execlog, stderr=execlog))

            if !success(ps)
                @warn "prep_spec failed with exit code $(ps.exitcode)"
                @warn "Command: bash $execpath"
                return false
            end

            # Check if command produced any output
            if !isfile(execlog)
                @warn "prep_spec failed to produce log file"
                @warn "Command: bash $execpath"
                return false
            end

            # Check that log does not contain errors
            logstr = read(execlog, String)
            if any([occursin(s, logstr) for s in ["F-", "error", "Error"]])
                @warn "prep_spec logged a failure"
                @warn "Command: bash $execpath"
                @warn "Log content: $logstr"
                return false
            end

        catch e
            @warn "Failed to run prep_spec: $e"
            @warn "Command: bash $execpath"
            return false
        end

        # Tidy up
        rm(execlog, force=true)
        rm(execpath, force=true)
        return true
    end


    """
    **Generate SOCRATES aerosol `.avg` files from monochromatic aerosol scattering files.**

    Uses `scatter_average_90` as documented in the SOCRATES user guide with
    solar-weighted averaging (`-S <solar> -w`). Does not modify the spectral file.

    Arguments:
    - `RAD_DIR::String`               Path to SOCRATES directory.
    - `orig_file::String`             Original spectral file
    - `species::Array{String,1}`      List of aerosol species
    - `output_dir::String`            Directory where output `.avg` files are written
    - `phase_moments::Int64`          Number of phase-function moments to retain
    - `star_file::String`             Solar spectrum file for SW-weighted averaging
    - `scattering_dir::String`        Directory containing scattering files (.mon)

    Returns:
    - `avg_files::Dict{String,String}` Mapping from aerosol species to generated `.avg` file paths.
    """
    function generate_aerosol_avg_files(RAD_DIR::String,
                                        orig_file::String,
                                        species::Array{String,1},
                                        output_dir::String,
                                        phase_moments::Int64,
                                        star_file::String,
                                        scattering_dir::String)::Dict{String,String}

        avg_files::Dict = Dict{String, String}()

        if !isfile(orig_file)
            @warn("Spectral file not found: '$orig_file'")
            return avg_files
        end
        if phase_moments < 1
            @warn("phase_moments must be >= 1, got $phase_moments")
            return avg_files
        end
        if isempty(star_file)
            @warn("star_file must be provided for scatter_average")
            return avg_files
        end

        if !isfile(star_file)
            @warn("Solar spectrum file not found: '$star_file'")
            return avg_files
        end

        scat_av_90 = joinpath(RAD_DIR, "bin", "scatter_average_90")

        # check mon files exist
        for s in species
            mon = abspath(joinpath(scattering_dir, s*".mon"))
            if !isfile(mon)
                @warn "Monochromatic aerosol data not found for '$s'"
                @warn "    Expected at: '$mon'"
                return avg_files
            end
        end

        # Write executable
        execpath::String = tempname() * "_agni_aerosol_scatter.sh"
        execlog::String = execpath * ".log"
        @debug "Wrapping script: $execpath"
        rm(execpath, force=true)
        open(execpath, "w") do f

            # loop over aerosol species
            for s in species
                @debug "    adding species $s"

                # exec scatter_average_90
                write(f, scat_av_90*" <<-EOF\n")

                # input spectral file
                write(f, orig_file*" \n")

                # input mon file
                write(f, abspath(joinpath(scattering_dir, s*".mon"))*" \n")

                # averaging parameters
                write(f, "3 \n") # spectrum weighting
                write(f, star_file*" \n") # solar spectrum for weighting
                write(f, "1 \n") # thin averaging (-w)
                write(f, "n \n") # no instrumental response required
                write(f, "y \n") # per block?

                # output avg file
                avg_files[s] = abspath(joinpath(output_dir, s*".avg"))
                rm(avg_files[s], force=true)
                write(f, avg_files[s]*" \n") # path to output file

                # number of phase moments
                write(f, "$phase_moments \n")
                write(f, "n \n") # not dependent on radius

                # exit scatter_average_90
                write(f, "EOF\n")
                write(f, " ")
            end
        end

        # Check that any species were processed
        if isempty(avg_files)
            @debug "No aerosol species processed."
            return avg_files
        end

        # Run executable
        @debug "Running scatter_average_90 now"
        try
            ps = run(pipeline(`bash $execpath`, stdout=execlog, stderr=execlog))

            # Check return code
            if !success(ps)
                @warn "scatter_average_90 failed with exit code $(ps.exitcode)"
                @warn "Command: bash $execpath"
                return avg_files
            end

            # Check if command produced any output
            if !isfile(execlog)
                @warn "scatter_average_90 failed to produce log file"
                @warn "Command: bash $execpath"
                return avg_files
            end

            # Check that log does not contain errors
            logstr = read(execlog, String)
            if any([occursin(s, logstr) for s in ["F-", "error", "Error"]])
                @warn "scatter_average_90 logged a failure"
                @warn "Command: bash $execpath"
                @warn "Log content: $logstr"
                return avg_files
            end

        catch e
            @warn "Failed to run scatter_average_90: $e"
            @warn "Command: bash $execpath"
            return avg_files
        end

        # Tidy up
        rm(execpath, force=true)
        rm(execlog, force=true)
        return avg_files
    end

end # end module spectrum
