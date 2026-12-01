using FITSIO: FITS

function write_test_apec(prefix; temperatures = Float32[1, 3], continuum_temperatures = temperatures,
        variable_continuum = false, wavelengths = Float32[4, 2, 1],
        extension_order = eachindex(temperatures))
    FITS(prefix * "_line.fits", "w") do fits
        write(fits, ["kT", "Nline"], Any[temperatures, fill(Int32(3), length(temperatures))]; name = "PARAMETERS")
        for index in extension_order
            scale = temperatures[index]
            write(fits, ["Lambda", "Epsilon", "Element", "Ion", "UpperLev", "LowerLev"],
                Any[wavelengths, scale .* Float32[2, 3, 5], Int32[1, 26, 11],
                    Int32[1, 17, 11], Int32[2, 5, 3], Int32[1, 1, 1]];
                name = "EMISSIVITY", ver = index)
        end
    end
    FITS(prefix * "_coco.fits", "w") do fits
        write(fits, ["kT", "NCont"], Any[continuum_temperatures, fill(Int32(3), length(continuum_temperatures))];
            name = "PARAMETERS")
        for index in extension_order
            scale = temperatures[index]
            # The CIE rows are H, Fe, and Na.
            if variable_continuum
                continuum_energy = [Float32[1, 14], Float32[1, 7, 14], Float32[]]
                continuum = [fill(2 * scale, 2), fill(scale, 3), Float32[]]
                pseudo_energy = [Float32[], Float32[1, 14], Float32[1, 4, 9, 14]]
                pseudo = [Float32[], zeros(Float32, 2), fill(scale, 4)]
                continuum_counts = Int32.(length.(continuum_energy))
                pseudo_counts = Int32.(length.(pseudo_energy))
                varcols = ["E_Cont", "Continuum", "E_Pseudo", "Pseudo"]
            else
                # The third entry of each FITS row is padding.
                continuum_energy = pseudo_energy = repeat(Float32[1, 14, 0], 1, 3)
                continuum_counts = pseudo_counts = Int32[2, 2, 2]
                continuum = scale .* Float32[2 1 0; 2 1 0; -1 -1 -1]
                pseudo = scale .* Float32[0 0 1; 0 0 1; -1 -1 -1]
                varcols = nothing
            end
            write(fits, ["Z", "rmJ", "N_Cont", "E_Cont", "Continuum", "N_Pseudo", "E_Pseudo", "Pseudo"],
                Any[Int32[1, 26, 11], zeros(Int32, 3), continuum_counts, continuum_energy, continuum,
                    pseudo_counts, pseudo_energy, pseudo]; name = "EMISSIVITY", ver = index, varcols)
        end
    end
    return prefix
end

function write_test_nei(prefix; variable_continuum = false)
    temperatures = Float32[1, 3]
    FITS(prefix * "_nei_line.fits", "w") do fits
        write(fits, ["kT", "Nline"], Any[temperatures, Int32[3, 3]]; name = "PARAMETERS")
        for (index, kT) in enumerate(temperatures)
            # Two rows have the same emitting ion but different driving ions.
            write(fits, ["Lambda", "Epsilon", "Element", "Ion", "Elem_drv", "Ion_drv"],
                Any[Float32[4, 4, 2], kT .* Float32[2, 6, 3], Int32[6, 6, 6],
                    Int32[2, 2, 3], Int32[6, 6, 6], Int32[1, 2, 3]];
                name = "EMISSIVITY", ver = index)
        end
    end
    FITS(prefix * "_nei_comp.fits", "w") do fits
        write(fits, ["kT", "NCont"], Any[temperatures, Int32[2, 2]]; name = "PARAMETERS")
        for (index, kT) in enumerate(temperatures)
            energies = repeat(Float32[1, 14], 1, 4)
            continuum = kT .* Float32[0 1 3 2; 0 1 3 2]
            pseudo = kT .* Float32[0.5 0 0 0; 0.5 0 0 0]
            varcols = nothing
            if variable_continuum
                energies = collect.(eachcol(energies))
                continuum = collect.(eachcol(continuum))
                pseudo = collect.(eachcol(pseudo))
                varcols = ["E_Cont", "Continuum", "E_Pseudo", "Pseudo"]
            end
            fields = ["Z", "rmJ", "N_Cont", "E_Cont", "Continuum", "N_Pseudo", "E_Pseudo", "Pseudo"]
            write(fits, fields, Any[Int32[6, 6, 6, 1], Int32[1, 2, 3, 2], fill(Int32(2), 4),
                energies, continuum, fill(Int32(2), 4), energies, pseudo];
                name = "EMISSIVITY", ver = index, varcols)
        end
    end
    eigenfile = prefix * "_eigen.fits"
    FITS(eigenfile, "w") do fits
        names = ["kT", "FEQB", "EIG", "VL", "VR"]
        # The carbon basis mixes the first two modes and is intentionally asymmetric.
        # FITS file vectors are serialized by rows as in AtomDB's eigen tables.
        left = zeros(36)
        left[1:7:36] .= 1.0
        left[2] = 0.5
        right = copy(left)
        right[2] = 0.0
        right[7] = -0.5
        equilibrium = Float64[0.25 0.125; 0.25 0.25; 0.5 0.625; 0 0; 0 0; 0 0; 0 0]
        write(fits, names, Any[temperatures, equilibrium, repeat(-1e-11 .* (1:6), 1, 2),
            repeat(left, 1, 2), repeat(right, 1, 2)]; name = "c")
        write(fits, names, Any[temperatures, Float64[0 0; 1 1], fill(-1e-11, 2),
            ones(2), ones(2)]; name = "h")
    end
    return eigenfile
end
