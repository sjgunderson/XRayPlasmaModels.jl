struct Continuum{T<:AbstractFloat}
    energies::Vector{T}
    density::Vector{T}
end

struct Lines{E<:AbstractFloat,F<:AbstractFloat}
    energies::Vector{E}
    emissivities::Vector{F}
    elements::Vector{UInt8}
end

line_drivers(lines::Lines) = lines.elements

"""
    LineID(element, ion, upper_level, lower_level)

Identify an AtomDB transition by atomic number or element symbol, spectroscopic
ion stage, and one-based level indices. For example, O VII has ion stage 7.
"""
struct LineID
    element::Int16
    ion::Int16
    upper_level::Int32
    lower_level::Int32

    function LineID(element, ion::Integer, upper_level::Integer, lower_level::Integer)
        z = line_atomic_number(element)
        1 <= ion <= z + 1 || throw(ArgumentError("Invalid spectroscopic ion stage $ion for element $z"))
        1 <= upper_level <= typemax(Int32) && 1 <= lower_level <= typemax(Int32) ||
            throw(ArgumentError("AtomDB level indices must be positive 32-bit integers"))
        return new(z, ion, upper_level, lower_level)
    end
end

struct TemperatureSlice{C<:AbstractFloat,E<:AbstractFloat,F<:AbstractFloat}
    continua::Vector{Tuple{Int,Continuum{C}}}
    lines::Lines{E,F}
end

struct ResonanceLines
    indices::Vector{Int}
    stages::Vector{UInt8}
    oscillator_strengths::Vector{Float64}
    elements::Vector{Int}
end

include("nei_data.jl")

struct EquilibriumIonData
    path::String
    hdus::Dict{Int,HDU{Bintable}}
    tables::Dict{Int,Tuple{Vector{Float64},Matrix{Float64}}}
end

EquilibriumIonData(path, hdus) =
    EquilibriumIonData(path, hdus, Dict{Int,Tuple{Vector{Float64},Matrix{Float64}}}())

"""
    AtomDB(linefile, cocofile; constants=:codata2022)
    AtomDB(prefix; constants=:codata2022)
    AtomDB{C,E,F}(linefile, cocofile; constants=:codata2022)
    AtomDB{C,E,F}(prefix; constants=:codata2022)

Open an AtomDB CIE emissivity table pair on the Anders & Grevesse (`angr`)
abundance scale. A prefix is expanded to `prefix_line.fits` and
`prefix_coco.fits`. The constructor reads the temperature grid in keV.
Each temperature's emissivities are read on demand and cached in this object.

The default storage types are `Float32` for continuum energies and densities,
`Float64` for line energies, and `Float32` for line emissivities. Use the
typed constructors to select other concrete floating-point types for these
three quantities, respectively. Storage precision does not change the
temperature grid or the precision of model parameters and outputs.

CODATA 2022 is the default for line conversion, broadening, and cooling-flow
normalization. Pass `constants=:legacy` to reproduce the original values.
"""
struct AtomDB{C<:AbstractFloat,E<:AbstractFloat,F<:AbstractFloat}
    linefile::String
    cocofile::String
    line_hdus::Vector{HDU{Bintable}}
    continuum_hdus::Vector{HDU{Bintable}}
    temperatures::Vector{Float64}
    slices::Vector{Union{Nothing,TemperatureSlice{C,E,F}}}
    line_lists::Vector{Union{Nothing,Lines{E,F}}}
    line_ids::Vector{Union{Nothing,Vector{LineID}}}
    bolometric::Vector{Union{Nothing,NTuple{30,Float64}}}
    direct_bolometric::Vector{Union{Nothing,NTuple{30,Float64}}}
    constants::PlasmaConstants
    cache_lock::ReentrantLock
    nei::Union{Nothing,NEIData{C,E,F}}
    cie_ions::Union{Nothing,EquilibriumIonData}
    resonance_lines::Vector{Union{Nothing,ResonanceLines}}

    function AtomDB{C,E,F}(cie_files::Union{Nothing,Tuple{AbstractString,AbstractString}};
            constants::Symbol = DEFAULT_CONSTANTS_PRESET, nei = nothing, eigenfile = nothing,
            sedovfile = nothing, cie_eigenfile::Union{Nothing,AbstractString} = nothing) where {C,E,F}
        all(isconcretetype, (C, E, F)) ||
            throw(ArgumentError("AtomDB storage types must be concrete floating-point types"))
        physical = plasma_constants(constants)
        nei_data = load_nei_data(NEIData{C,E,F}, nei, eigenfile; sedovfile)
        if isnothing(cie_files)
            isnothing(nei_data) && throw(ArgumentError("Supply CIE or NEI AtomDB files"))
            linepath, cocopath = "", ""
            line_hdus, continuum_hdus = HDU{Bintable}[], HDU{Bintable}[]
            temperatures = Float64[]
        else
            linepath, cocopath = abspath.(cie_files)
            temperatures, line_hdus, continuum_hdus = read_atomdb_pair(linepath, cocopath)
        end
        cie_ions = if !isnothing(cie_eigenfile)
            isnothing(cie_files) && throw(ArgumentError("cie_eigenfile requires CIE emissivity files"))
            path = abspath(cie_eigenfile)
            EquilibriumIonData(path, read_eigen_index(path))
        elseif !isnothing(cie_files) && !isnothing(nei_data)
            EquilibriumIonData(nei_data.eigenfile, nei_data.eigen_hdus)
        else
            nothing
        end
        slices = Vector{Union{Nothing,TemperatureSlice{C,E,F}}}(nothing, length(temperatures))
        line_lists = Vector{Union{Nothing,Lines{E,F}}}(nothing, length(temperatures))
        line_ids = Vector{Union{Nothing,Vector{LineID}}}(nothing, length(temperatures))
        bolometric = Vector{Union{Nothing,NTuple{30,Float64}}}(nothing, length(temperatures))
        resonance_lines = Vector{Union{Nothing,ResonanceLines}}(nothing, length(temperatures))
        return new{C,E,F}(linepath, cocopath, line_hdus, continuum_hdus, temperatures,
            slices, line_lists, line_ids, bolometric, copy(bolometric), physical, ReentrantLock(),
            nei_data, cie_ions, resonance_lines)
    end
end

AtomDB(args...; options...) = AtomDB{Float32,Float64,Float32}(args...; options...)

AtomDB{C,E,F}(; options...) where {C,E,F} = AtomDB{C,E,F}(nothing; options...)

AtomDB{C,E,F}(linefile::AbstractString, cocofile::AbstractString; options...) where {C,E,F} =
    AtomDB{C,E,F}((linefile, cocofile); options...)

function AtomDB{C,E,F}(prefix::AbstractString; eigenfile = nothing,
        nei = isnothing(eigenfile) ? nothing : prefix, options...) where {C,E,F}
    cie = (prefix * "_line.fits", prefix * "_coco.fits")
    if !isnothing(nei) && !any(isfile, cie)
        return AtomDB{C,E,F}(nothing; nei, eigenfile, options...)
    end
    return AtomDB{C,E,F}(cie; nei, eigenfile, options...)
end

"""
    XRayPlasmaModels.load(prefix; constants=:codata2022)
    XRayPlasmaModels.load(linefile, cocofile; constants=:codata2022)
    XRayPlasmaModels.load(prefix; eigenfile)
    XRayPlasmaModels.load(prefix; cie_eigenfile)
    XRayPlasmaModels.load(; nei, eigenfile)
    XRayPlasmaModels.load(AtomDB, prefix; constants=:codata2022)

Open CIE and/or NEI emissivity tables as an `AtomDB`. With a prefix and an
eigenvector file, look for CIE and NEI tables under the same prefix. Use `nei`
to supply a different NEI prefix or a tuple of explicit NEI line and continuum paths.
Temperature slices and ion eigensystems are loaded on demand. Supply the
XSPEC `sedov.fits` profile as `sedovfile` to enable the Sedov models.
For resonance scattering with only CIE tables, use `cie_eigenfile` to read
equilibrium ion fractions. A combined CIE and NEI database can reuse `eigenfile`.

Pass `AtomDB{C,E,F}` as the first argument to select the storage types for
continuum values, line energies, and line emissivities, respectively.
"""
load(db_type::Type{<:AtomDB}, args...; options...) = db_type(args...; options...)

load(; options...) = load(AtomDB; options...)
load(prefix::AbstractString; options...) = load(AtomDB, prefix; options...)
load(linefile::AbstractString, cocofile::AbstractString; options...) =
    load(AtomDB, linefile, cocofile; options...)

function require_cie(db::AtomDB)
    isempty(db.temperatures) && throw(ArgumentError("This model requires AtomDB CIE line and continuum files"))
    return nothing
end

function read_atomdb_pair(linepath, cocopath)
    temperatures, line_hdus = read_atomdb_index(linepath, "Nline")
    continuum_temperatures, continuum_hdus = read_atomdb_index(cocopath, "NCont")
    temperatures == continuum_temperatures ||
        throw(ArgumentError("AtomDB line and continuum files have different temperature grids"))
    return temperatures, line_hdus, continuum_hdus
end

function atomdb_column(data, cards, name)
    normalized_name = uppercase(name)
    index = findfirst(key -> uppercase(String(key)) == normalized_name, keys(data))
    isnothing(index) && throw(KeyError(name))
    column = data[index]
    # Apply explicit FITS scaling while preserving unscaled integer columns.
    offset = get(cards, "TZERO$index", 0)
    scale = get(cards, "TSCAL$index", 1)
    iszero(offset) && isone(scale) && return column
    if column isa AbstractVector{<:AbstractVector}
        return map(row -> scale .* row .+ offset, column)
    end
    return scale .* column .+ offset
end

function read_atomdb_hdus(path)
    isfile(path) || throw(ArgumentError("AtomDB file does not exist: $path"))
    # Index headers now and defer table data until it is requested.
    return open(path, "r") do io
        try
            fits(io; scale = false)
        catch error
            # FITSFiles 0.3.2 interprets a legal one-axis TDIM '(n)' as a
            # scalar rather than a tuple. Retry with normalized TDIM values.
            if !(error isa MethodError && error.f === convert &&
                    error.args[1] === Tuple && error.args[2] isa Integer)
                rethrow()
            end
            seekstart(io)
            read_atomdb_hdus_with_vector_dims(io, path)
        end
    end
end

function read_atomdb_hdus_with_vector_dims(io, path)
    hdus = HDU[]
    modified_at = stat(io).mtime
    while !eof(io)
        cards, mandatory, reserved = read(io, FITSFiles.Card)
        type = FITSFiles.typeofhdu(mandatory)
        if type === Bintable
            for (name, value) in reserved
                if startswith(name, "TDIM") && value isa AbstractString
                    dimension = match(r"^\(\s*(\d+)\s*\)$", strip(value))
                    if !isnothing(dimension)
                        reserved[name] = "(" * only(dimension.captures) * ",)"
                    end
                end
            end
        end
        format = FITSFiles.DataFormat(type, missing, mandatory)
        cards = FITSFiles.verify!(type, cards, format, mandatory)
        fields = FITSFiles.FieldFormat(type, format, reserved, missing)
        data = if format.leng > 0
            start = position(io)
            bytes = sizeof(format.type) * format.leng
            block = FITSFiles.BLOCKLEN
            seek(io, start + block * cld(bytes, block))
            FITSFiles.LazyArray(path, modified_at, start, format, fields, (; scale = false))
        else
            missing
        end
        push!(hdus, HDU{type}(cards, data))
    end
    return hdus
end

function read_atomdb_index(path, count_column)
    hdus = read_atomdb_hdus(path)
    parameters = hdus["PARAMETERS"]
    data = parameters.data
    ismissing(data) && throw(ArgumentError("Invalid AtomDB temperature table in $path"))
    temperatures = Float64.(atomdb_column(data, parameters.cards, "kT"))
    counts = atomdb_column(data, parameters.cards, count_column)
    if isempty(temperatures) || !all(t -> isfinite(t) && t > 0, temperatures) ||
            !all(i -> temperatures[i] > temperatures[i - 1], 2:length(temperatures)) ||
            length(hdus) != length(temperatures) + 2 || any(<(0), counts)
        throw(ArgumentError("Invalid AtomDB temperature table in $path"))
    end

    by_version = Dict{Int,HDU{Bintable}}()
    for hdu in hdus
        if hdu isa HDU{Bintable} && uppercase(rstrip(get(hdu.cards, "EXTNAME", ""))) == "EMISSIVITY"
            by_version[get(hdu.cards, "EXTVER", 1)] = hdu
        end
    end
    all(i -> haskey(by_version, i), eachindex(temperatures)) ||
        throw(ArgumentError("Invalid AtomDB EMISSIVITY extensions in $path"))
    return temperatures, [by_version[i] for i in eachindex(temperatures)]
end

function ordered_line_energies(wavelengths, constants::PlasmaConstants)
    energies = constants.kev_angstrom ./ wavelengths
    return energies, sortperm(energies)
end

function read_lines(hdu::HDU{Bintable}, path, index, ::Type{Lines{E,F}},
        constants::PlasmaConstants) where {E,F}
    data = hdu.data
    ismissing(data) && return Lines{E,F}(E[], F[], UInt8[])
    wavelength = atomdb_column(data, hdu.cards, "Lambda")
    emissivities = atomdb_column(data, hdu.cards, "Epsilon")
    elements = atomdb_column(data, hdu.cards, "Element")
    if !all(x -> isfinite(x) && x > 0, wavelength) ||
            !all(f -> isfinite(f) && f >= 0, emissivities) ||
            !all(z -> 1 <= z <= 30, elements)
        throw(ArgumentError("Invalid CIE line record at temperature index $index in $path"))
    end

    # Sort before rounding so the line records and transition IDs stay aligned.
    energies, order = ordered_line_energies(wavelength, constants)
    return Lines{E,F}(E.(view(energies, order)), F.(emissivities[order]), UInt8.(elements[order]))
end

# FITSFiles stores variable-length records as vectors and fixed-width
# records along the first dimension.
continuum_rows(column::AbstractVector{<:AbstractVector}, _nrows) = column
continuum_rows(column::AbstractArray{<:Real}, nrows) = eachrow(reshape(column, nrows, :))

function read_continua(hdu::HDU{Bintable}, path, index, ::Type{T}) where {T<:AbstractFloat}
    continua = Tuple{Int,Continuum{T}}[]
    data = hdu.data
    ismissing(data) && return continua
    elements = atomdb_column(data, hdu.cards, "Z")
    ions = atomdb_column(data, hdu.cards, "rmJ")
    if !all(iszero, ions) || !all(z -> 1 <= z <= 30, elements) || !allunique(elements)
        throw(ArgumentError("Expected one CIE continuum row per element at temperature index $index in $path"))
    end
    return read_continuum_rows!(continua, hdu.cards, data, elements, elements, path, index)
end

function read_continuum_rows!(continua::Vector{Tuple{Int,Continuum{T}}}, cards, data,
        elements, component_indices, path, index) where {T}
    isempty(elements) && return continua
    for (count_column, energy_column, density_column) in (
            ("N_Cont", "E_Cont", "Continuum"), ("N_Pseudo", "E_Pseudo", "Pseudo"))
        counts = atomdb_column(data, cards, count_column)
        energies = continuum_rows(atomdb_column(data, cards, energy_column), length(elements))
        densities = continuum_rows(atomdb_column(data, cards, density_column), length(elements))
        for i in eachindex(elements)
            n = counts[i]
            energy_row, density_row = energies[i], densities[i]
            if !(isinteger(n) && 0 <= n <= length(energy_row) && n <= length(density_row))
                throw(ArgumentError("Invalid $count_column for Z=$(elements[i]) at temperature index $index in $path: " *
                    "declared $n points, found $(length(energy_row)) energies and $(length(density_row)) emissivities"))
            end
            iszero(n) && continue
            n = Int(n)
            e = Vector{T}(view(energy_row, 1:n))
            f = Vector{T}(view(density_row, 1:n))
            if !all(x -> isfinite(x) && x > 0, e) ||
                    !all(j -> e[j] > e[j - 1], 2:length(e)) ||
                    !all(x -> isfinite(x) && x >= 0, f)
                throw(ArgumentError("Invalid $density_column data at temperature index $index in $path"))
            end
            push!(continua, (Int(component_indices[i]), Continuum(e, f)))
        end
    end
    return continua
end

function temperature_lines(db::AtomDB{C,E,F}, index::Int) where {C,E,F}
    return lock(db.cache_lock) do
        lines = db.line_lists[index]
        if isnothing(lines)
            lines = read_lines(db.line_hdus[index], db.linefile, index, Lines{E,F}, db.constants)
            db.line_lists[index] = lines
        end
        return lines::Lines{E,F}
    end
end

function temperature_slice(db::AtomDB{C,E,F}, index::Int) where {C,E,F}
    return lock(db.cache_lock) do
        slice = db.slices[index]
        if isnothing(slice)
            load_temperature_slices!(db, (index,))
            slice = db.slices[index]
        end
        return slice::TemperatureSlice{C,E,F}
    end
end

function load_temperature_slices!(db::AtomDB{C,E,F}, indices) where {C,E,F}
    return lock(db.cache_lock) do
        for i in indices
            isnothing(db.slices[i]) || continue
            lines = db.line_lists[i]
            if isnothing(lines)
                lines = read_lines(db.line_hdus[i], db.linefile, i, Lines{E,F}, db.constants)
                db.line_lists[i] = lines
            end
            continua = read_continua(db.continuum_hdus[i], db.cocofile, i, C)
            db.slices[i] = TemperatureSlice(continua, lines)
        end
        return nothing
    end
end
