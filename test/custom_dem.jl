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
