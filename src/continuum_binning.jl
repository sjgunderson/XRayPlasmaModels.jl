function cie_binning_edges(edges, constants, binning)
    binning === :wavelength || return edges
    return map(reverse(eachindex(edges))) do index
        energy = edges[index]
        iszero(dem_primal(energy)) ? oftype(energy, Inf) : constants.kev_angstrom / energy
    end
end

function add_cie_continuum!(output, edges, centers, widths, continuum, weight, constants, binning)
    if binning === :midpoint
        return add_continuum!(output, centers, widths, continuum, weight)
    elseif binning === :integrated
        return add_integrated_continuum!(output, edges, continuum.energies, continuum.density, weight)
    end
    # ISIS interpolates the transformed photon density in wavelength.
    order = reverse(eachindex(continuum.energies))
    hc = constants.kev_angstrom
    wavelengths = map(i -> hc / Float64(continuum.energies[i]), order)
    density = map(i -> Float64(continuum.density[i]) * Float64(continuum.energies[i])^2 / hc, order)
    return add_integrated_continuum!(view(output, reverse(eachindex(output))), edges,
        wavelengths, density, weight; full_bins = true)
end

function add_integrated_continuum!(output, edges, grid, density, weight; full_bins = false)
    length(grid) < 2 && return nothing
    first_bin = max(1, searchsortedlast(edges, first(grid); by = dem_primal))
    last_bin = min(length(output), searchsortedfirst(edges, last(grid); by = dem_primal) - 1)
    j = 1
    for i in first_bin:last_bin
        lo, hi = edges[i], edges[i + 1]
        if full_bins && !(first(grid) <= dem_primal(lo) && dem_primal(hi) < last(grid))
            # Match the APED wavelength integrator's domain for a complete bin.
            continue
        end
        left = dem_primal(lo) < first(grid) ? first(grid) : lo
        right = dem_primal(hi) > last(grid) ? last(grid) : hi
        while j < length(grid) - 1 && grid[j + 1] <= dem_primal(left)
            j += 1
        end
        while dem_primal(left) < dem_primal(right)
            x0, x1 = Float64(grid[j]), Float64(grid[j + 1])
            stop = dem_primal(right) <= x1 ? right : x1
            midpoint = left + (stop - left) / 2
            fraction = (midpoint - x0) / (x1 - x0)
            y0, y1 = Float64(density[j]), Float64(density[j + 1])
            value = y0 + fraction * (y1 - y0)
            output[i] += weight * (stop - left) * value
            left = stop
            dem_primal(right) <= x1 && break
            j += 1
        end
    end
    return nothing
end
