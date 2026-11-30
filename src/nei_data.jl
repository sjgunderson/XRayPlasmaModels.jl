struct NEILines{E<:AbstractFloat,F<:AbstractFloat}
    energies::Vector{E}
    emissivities::Vector{F}
    elements::Vector{UInt8}
    drivers::Vector{Int}
end

line_drivers(lines::NEILines) = lines.drivers

struct NEITemperatureSlice{C<:AbstractFloat,E<:AbstractFloat,F<:AbstractFloat}
    continua::Vector{Tuple{Int,Continuum{C}}}
    lines::NEILines{E,F}
    driver_elements::Vector{Int}
end

struct IonBalanceTable
    temperatures::Vector{Float64}
    equilibrium::Matrix{Float64}
    rates::Matrix{Float64}
    left::Matrix{Float64}
    right::Matrix{Float64}
end

struct SedovProfile
    emission_measure::Vector{Float64}
    zeta::Vector{Float64}
    density::Vector{Float64}
    temperature::Vector{Float64}
    ionization_coordinate::Vector{Float64}
end

struct NEIData{C<:AbstractFloat,E<:AbstractFloat,F<:AbstractFloat}
    linefile::String
    continuumfile::String
    eigenfile::String
    temperatures::Vector{Float64}
    line_hdus::Vector{HDU{Bintable}}
    continuum_hdus::Vector{HDU{Bintable}}
    eigen_hdus::Dict{Int,HDU{Bintable}}
    slices::Vector{Union{Nothing,NEITemperatureSlice{C,E,F}}}
    balances::Vector{Union{Nothing,IonBalanceTable}}
    resonance_lines::Vector{Union{Nothing,ResonanceLines}}
    sedov::Union{Nothing,SedovProfile}
    cache_lock::ReentrantLock
end

function load_nei_data(::Type{NEIData{C,E,F}}, nei, eigenfile; sedovfile = nothing) where {C,E,F}
    if isnothing(nei)
        isnothing(eigenfile) || throw(ArgumentError("Supply an NEI prefix or emissivity paths with eigenfile"))
        isnothing(sedovfile) || throw(ArgumentError("The Sedov profile requires NEI emissivity files"))
        return nothing
    end
    eigenfile isa AbstractString || throw(ArgumentError("NEI models require an eigenvector FITS file"))
    paths = nei isa AbstractString ? (nei * "_nei_line.fits", nei * "_nei_comp.fits") : nei
    paths isa Tuple{AbstractString,AbstractString} ||
        throw(ArgumentError("nei must be a filename prefix or a tuple of two FITS paths"))
    linepath, continuum_path = abspath.(paths)
    eigenpath = abspath(eigenfile)
    temperatures, lines, continua = read_atomdb_pair(linepath, continuum_path)
    eigen_hdus = read_eigen_index(eigenpath)
    slices = Vector{Union{Nothing,NEITemperatureSlice{C,E,F}}}(nothing, length(temperatures))
    balances = Vector{Union{Nothing,IonBalanceTable}}(nothing, length(ELEMENT_NAMES))
    resonance_lines = Vector{Union{Nothing,ResonanceLines}}(nothing, length(temperatures))
    sedov = isnothing(sedovfile) ? nothing : read_sedov_profile(sedovfile)
    return NEIData{C,E,F}(linepath, continuum_path, eigenpath, temperatures, lines, continua, eigen_hdus,
        slices, balances, resonance_lines, sedov, ReentrantLock())
end

function read_sedov_profile(path::AbstractString)
    hdu = read_atomdb_hdus(abspath(path))["SEDOV"]
    data = hdu.data
    ismissing(data) && throw(ArgumentError("Empty Sedov profile in $path"))
    em, zeta, density, pressure, age = map(("EM", "ZETA", "RHO", "P", "G")) do name
        Float64.(atomdb_column(data, hdu.cards, name))
    end
    columns = (em, zeta, density, pressure, age)
    if length(em) < 2 || !all(column -> length(column) == length(em) && all(isfinite, column), columns)
        throw(ArgumentError("Invalid Sedov profile columns in $path"))
    end
    if !all(column -> all(>=(0), column), (density, pressure, zeta))
        throw(ArgumentError("Negative Sedov density, pressure, or zeta in $path"))
    end
    # The zero-density origin of the similarity solution has no finite P/RHO.
    valid = findall(i -> density[i] > 0 && pressure[i] > 0 && zeta[i] > 0, eachindex(em))
    if length(valid) < 2 || last(valid) - first(valid) + 1 != length(valid)
        throw(ArgumentError("Sedov profile needs a continuous interval of positive density, pressure, and zeta"))
    end
    rows = first(valid):last(valid)
    em, zeta, density, pressure, age = map(column -> column[rows], columns)
    for grid in (em, density, age)
        if first(grid) == last(grid) || !(issorted(grid) || issorted(grid; rev = true))
            throw(ArgumentError("Sedov emission measure, density, and ionization grids must be monotonic in $path"))
        end
    end
    return SedovProfile(em, zeta, density, pressure ./ density, age)
end

# AtomDB numbers charge stages from neutral (1) through fully stripped (Z+1).
ion_position(z, stage) = div((z - 1) * (z + 2), 2) + stage

function read_nei_lines(hdu::HDU{Bintable}, path, index, ::Type{NEILines{E,F}},
        constants) where {E,F}
    data = hdu.data
    ismissing(data) && return (NEILines{E,F}(E[], F[], UInt8[], Int[]), Int[])
    cards = hdu.cards
    wavelength = atomdb_column(data, cards, "Lambda")
    emissivity = atomdb_column(data, cards, "Epsilon")
    elements = atomdb_column(data, cards, "Element")
    driver_name = any(name -> uppercase(String(name)) == "ELEMENT_DRV", keys(data)) ?
        "Element_drv" : "Elem_drv"
    driver_elements = atomdb_column(data, cards, driver_name)
    driver_ions = atomdb_column(data, cards, "Ion_drv")
    if !all(x -> isfinite(x) && x > 0, wavelength) ||
            !all(x -> isfinite(x) && x >= 0, emissivity) ||
            !all(z -> 1 <= z <= length(ELEMENT_NAMES), elements) ||
            !all(valid_driver, zip(driver_elements, driver_ions))
        throw(ArgumentError("Invalid NEI line record at temperature index $index in $path"))
    end
    energies, order = ordered_line_energies(wavelength, constants)
    drivers = map(ion_position, Int.(driver_elements[order]), Int.(driver_ions[order]))
    lines = NEILines{E,F}(E.(energies[order]), F.(emissivity[order]), UInt8.(elements[order]), drivers)
    return lines, Int.(unique(driver_elements))
end

valid_driver((z, stage)) =
    isinteger(z) && 1 <= z <= length(ELEMENT_NAMES) && isinteger(stage) && 1 <= stage <= z + 1

function read_nei_continua(hdu::HDU{Bintable}, path, index, ::Type{T}) where {T}
    continua = Tuple{Int,Continuum{T}}[]
    data = hdu.data
    ismissing(data) && return (continua, Int[])
    elements = atomdb_column(data, hdu.cards, "Z")
    stages = atomdb_column(data, hdu.cards, "rmJ")
    if !all(valid_driver, zip(elements, stages))
        throw(ArgumentError("Invalid NEI continuum driver at temperature index $index in $path"))
    end
    drivers = map(ion_position, Int.(elements), Int.(stages))
    read_continuum_rows!(continua, hdu.cards, data, elements, drivers, path, index)
    return continua, Int.(unique(elements))
end

function nei_slice(db::NEIData{C,E,F}, index, constants) where {C,E,F}
    return lock(db.cache_lock) do
        slice = db.slices[index]
        if isnothing(slice)
            lines, line_elements = read_nei_lines(db.line_hdus[index], db.linefile, index,
                NEILines{E,F}, constants)
            continua, continuum_elements = read_nei_continua(db.continuum_hdus[index],
                db.continuumfile, index, C)
            slice = NEITemperatureSlice(continua, lines, union(line_elements, continuum_elements))
            db.slices[index] = slice
        end
        return slice::NEITemperatureSlice{C,E,F}
    end
end

function read_eigen_index(path)
    eigen = Dict{Int,HDU{Bintable}}()
    for hdu in read_atomdb_hdus(path)
        hdu isa HDU{Bintable} || continue
        cards = hdu.cards
        fields = 1:get(cards, "TFIELDS", 0)
        field = findfirst(i -> uppercase(strip(get(cards, "TTYPE$i", ""))) == "FEQB", fields)
        isnothing(field) && continue

        # The fixed-width FEQB column contains one fraction for each charge stage.
        format = uppercase(strip(get(cards, "TFORM$field", "")))
        number = match(r"^(\d+)[ED]$", format)
        isnothing(number) && throw(ArgumentError("Invalid FEQB FITS column format $format in $path"))
        z = parse(Int, only(number.captures)) - 1
        if !(1 <= z <= length(ELEMENT_NAMES)) || haskey(eigen, z)
            throw(ArgumentError("Invalid or repeated eigenvector extension for Z=$z in $path"))
        end
        eigen[z] = hdu
    end
    isempty(eigen) && throw(ArgumentError("AtomDB eigenvector file has no FEQB extensions: $path"))
    return eigen
end

function eigen_temperatures(data, cards, nrows, constants, path)
    if any(key -> uppercase(String(key)) == "KT", keys(data))
        result = Float64.(atomdb_column(data, cards, "kT"))
    elseif nrows == 1251
        # AtomDB's standard eigenvector grid, log10(T/K) = 4.0 through 9.0.
        result = [10.0^(4.0 + 0.004 * i) * constants.kev_per_kelvin for i in 0:(nrows - 1)]
    else
        throw(ArgumentError("Cannot identify the eigenvector temperature grid in $path"))
    end
    if length(result) != nrows || !all(t -> isfinite(t) && t > 0, result) ||
            !all(i -> result[i] > result[i - 1], 2:nrows)
        throw(ArgumentError("Invalid eigenvector temperature grid in $path"))
    end
    return result
end

function eigen_column(data, cards, name, width, nrows, path)
    column = atomdb_column(data, cards, name)
    length(column) == nrows * width && all(isfinite, column) ||
        throw(ArgumentError("Invalid $name eigenvector column in $path"))
    # Store a full row (one temperature) contiguously, preserving FITS vector order.
    return permutedims(reshape(Float64.(column), nrows, width))
end

function read_equilibrium_balance(data, cards, z, constants, path)
    nrows = cards["NAXIS2"]
    temperatures = eigen_temperatures(data, cards, nrows, constants, path)
    equilibrium = eigen_column(data, cards, "FEQB", z + 1, nrows, path)
    all(f -> f >= 0, equilibrium) && all(col -> isapprox(sum(col), 1.0; atol = 1e-6), eachcol(equilibrium)) ||
        throw(ArgumentError("Invalid equilibrium populations for Z=$z in $path"))
    return temperatures, equilibrium
end

function ion_balance_table(db::NEIData, z, constants)
    return lock(db.cache_lock) do
        table = db.balances[z]
        if isnothing(table)
            hdu = get(db.eigen_hdus, z, nothing)
            isnothing(hdu) &&
                throw(ArgumentError("AtomDB eigenvector file is missing Z=$z: $(db.eigenfile)"))
            data, cards = hdu.data, hdu.cards
            ismissing(data) && throw(ArgumentError("Empty eigenvector extension for Z=$z in $(db.eigenfile)"))
            nrows = cards["NAXIS2"]
            temperatures, equilibrium = read_equilibrium_balance(data, cards, z, constants, db.eigenfile)
            rates = eigen_column(data, cards, "EIG", z, nrows, db.eigenfile)
            left = eigen_column(data, cards, "VL", z * z, nrows, db.eigenfile)
            right = eigen_column(data, cards, "VR", z * z, nrows, db.eigenfile)
            all(<=(0), rates) || throw(ArgumentError("Positive ion-balance eigenvalue for Z=$z in $(db.eigenfile)"))
            table = IonBalanceTable(temperatures, equilibrium, rates, left, right)
            db.balances[z] = table
        end
        return table::IonBalanceTable
    end
end
