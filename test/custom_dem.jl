import ForwardDiff

@testset "Custom CIE DEM" begin
    mktempdir() do dir
        prefix = write_test_apec(joinpath(dir, "custom_dem"); temperatures = Float32[1, 2, 3])
        db = AtomDB(prefix)
        edges = [1.0, 4.0, 8.0, 13.0]
        reference = apec(edges, db; kT = 1.0)
        powerlaw(kT, p) = kT^p.alpha

        # The synthetic CIE emissivities are proportional to kT.
        @test cie_dem(edges, db, powerlaw; parameters = (alpha = 1.0,)) ≈ (13 / 6) .* reference
        @test cie_dem(edges, db, powerlaw; parameters = (alpha = -1.0,)) ≈ (2 / log(3)) .* reference
        exponential(kT, p) = exp(-kT / p.scale)
        exponential_mean = (2 - 4 / exp(2)) / (1 - 1 / exp(2))
        @test cie_dem(edges, db, exponential; parameters = (scale = 1.0,)) ≈ exponential_mean .* reference

        output = similar(reference)
        bins = DEMBins([1.0, 1.5, 3.0], [3.0, 1.0])
        @test cie_dem!(output, edges, db, bins; norm = 2.0) === output
        @test output ≈ 3 .* reference

        # This discontinuous density tests the moving boundary term right at
        # an AtomDB node, where the two integrals use different node pairs.
        step_dem(kT, p) = kT < p.Tbreak ? 1.0 : 3.0
        breakpoints(p) = (p.Tbreak,)
        stepped(tb) = cie_dem(edges, db, step_dem; breakpoints, parameters = (Tbreak = tb,))
        @test stepped(2.0) ≈ 2.25 .* reference
        @test ForwardDiff.derivative(tb -> sum(stepped(tb)), 2.0) ≈ 0.125 * sum(reference)
        lower_limit(t) = sum(cie_dem(edges, db, powerlaw; Tmin = t, parameters = (alpha = 0.0,)))
        @test ForwardDiff.derivative(lower_limit, 2.0) ≈ 0.5 * sum(reference)

        calls = Ref(0)
        prepare(p) = (calls[] += 1; p.alpha)
        @test cie_dem(edges, db, (t, exponent) -> t^exponent;
            prepare, parameters = (alpha = 1.0,)) ≈ (13 / 6) .* reference
        @test calls[] == 1

        @test_throws ArgumentError cie_dem(edges, db, powerlaw; Tmin = 0.9, parameters = (alpha = 1.0,))
        @test_throws ArgumentError cie_dem(edges, db, powerlaw; breakpoints = [2.2, 2.1])
        @test_throws DomainError cie_dem(edges, db, (_, _) -> -1.0)
        @test_throws DomainError cie_dem(edges, db, (_, _) -> 0.0)
        @test_throws ArgumentError DEMBins([1.0, 2.0, 3.0], [0.0, 0.0])
    end
end

@testset "Custom DEM synthesis methods" begin
    pl = XRayPlasmaModels
    grid = [1.0, 2.0, 3.0]
    density = [0.0, 1.0, 0.0]
    coarse = zeros(1)
    fine = zeros(4)
    pl.add_integrated_continuum!(coarse, [0.5, 3.5], grid, density, 1.0)
    pl.add_integrated_continuum!(fine, [0.5, 1.5, 2.0, 2.5, 3.5], grid, density, 1.0)
    @test only(coarse) ≈ 1.0
    @test sum(fine) ≈ only(coarse)

    mktempdir() do dir
        db = AtomDB(write_test_apec(joinpath(dir, "component_dem")))
        hc = db.constants.kev_angstrom
        wavelength_flux = zeros(2)
        continuum = pl.Continuum([1.0, 2.0], [2.0, 3.0])
        pl.add_cie_continuum!(wavelength_flux, hc .* [0.5, 0.75, 1.1], (), (),
            continuum, 1.0, db.constants, :wavelength)
        @test wavelength_flux ≈ [0.0, 19 / 8]
        components = DEMComponents([2.0], [9.0])
        edges = [1.25, 4.0, 10.0, 13.0]
        @test cie_dem(edges, db, components) ≈ apec(edges, db; kT = 2.0)
        @test cie_dem(edges, db, DEMComponents([3.0, 1.0], [3.0, 1.0])) ≈ apec(edges, db; kT = 2.5)
        @test_throws ArgumentError cie_dem(edges, db, components; method = :unsupported)
        @test_throws ArgumentError cie_dem(edges, db, components; method = :component_temperature,
            continuum = :midpoint)
        @test_throws ArgumentError cie_dem(edges, db, DEMComponents([0.5], [1.0]))

        output = zeros(3)
        @test cie_dem!(output, edges, db, components; continuum = :integrated) === output
        @test output ≈ cie_dem(edges, db, components; continuum = :integrated)

        method = :component_temperature
        flux = cie_dem(edges, db, components; method)
        z = 0.1
        @test cie_dem(edges ./ (1 + z), db, components; method, redshift = z) ≈
            flux .* (2 * (1 + z) / (1 + (1 + z)^2))

        # In this narrow interval the fixture contains just the 4 Å H line.
        halfwidth = 0.002
        line_edges = hc ./ [4.0 + halfwidth, 4.0 - halfwidth]
        thermal_flux(t, method) = only(cie_dem(line_edges, db, DEMComponents([t], [1.0]);
            method, thermal_broadening = true))
        line_delta(t, method) = thermal_flux(t, method) -
            only(cie_dem(line_edges, db, DEMComponents([t], [1.0]); method))
        sigma = 4.0 * sqrt(2.0 / (db.constants.kev_per_atomic_mass * pl.ATOMIC_MASSES[1]))
        @test line_delta(2.0, method) ≈ 4e14 * (pl.erf(halfwidth / (sqrt(2) * sigma)) - 1)
        @test !isapprox(line_delta(2.0, method), line_delta(2.0, :table); rtol = 1e-3)
        step = 1e-5
        fd = (thermal_flux(2.0 + step, method) - thermal_flux(2.0 - step, method)) / (2 * step)
        @test ForwardDiff.derivative(t -> thermal_flux(t, method), 2.0) ≈ fd rtol = 1e-6
        zero_edge_gradient = ForwardDiff.derivative(2.0) do t
            only(cie_dem([0.0, 3.5], db, DEMComponents([t], [1.0]); method, thermal_broadening = true))
        end
        @test isfinite(zero_edge_gradient)

        constant_dem(_, _) = 1.0
        @test cie_dem(edges, db, constant_dem; method) ≈ flux
        @test cie_dem(edges, db, DEMBins([1.0, 3.0], [1.0]); method) ≈ flux
    end
end
