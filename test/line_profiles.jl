import ForwardDiff

square_profile_cdf(x, _, p) = clamp(x / p.width + 0.5, 0, 1)
square_profile_support(p) = (-p.width / 2, p.width / 2)
const TEST_SQUARE_PROFILE = LineProfile(square_profile_cdf; support = square_profile_support)

@testset "Line profiles with unbounded support" begin
    pl = XRayPlasmaModels
    center = 4.0
    edges = [0.0, center / 2, center, 2 * center]
    lines = pl.Lines([center], [2.0], UInt8[1])
    coefficients = ntuple(_ -> 1.0, 30)
    density = LineProfileDensity((x, _, _) -> exp(-x); support = (0.0, Inf))
    cdf = (x, _, _) -> x <= 0 ? 0.0 : -expm1(-x)
    for profile in (density, LineProfile(cdf))
        result = zeros(3)
        pl.add_profiled_lines!(result, edges, lines, coefficients, nothing, 2.0, pl.CODATA2022_CONSTANTS,
            pl.prepare_line_profile(profile, (;)), Val(:energy))
        @test result ≈ 2 .* [exp(-1), -expm1(-1), 0.0]
        @test sum(result) ≈ 2.0
    end
end

@testset "Custom line profiles in CIE and NEI" begin
    mktempdir() do dir
        cie_db = AtomDB(write_test_apec(joinpath(dir, "cie_profile")))
        nei_prefix = joinpath(dir, "nei_profile")
        nei_db = XRayPlasmaModels.load(; nei = nei_prefix, eigenfile = write_test_nei(nei_prefix))
        dem = DEMComponents([2.0], [1.0])
        carbon = (0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        zone = NEIZone(2.0; ions = (C = carbon,), other_ions = :cie)

        # Only the 4 Å line overlaps. The high-energy edge clips its blue wing.
        center = cie_db.constants.kev_angstrom / 4
        edges = center ./ [1.025, 1.005, 0.995, 0.985]
        square = (line_profile = TEST_SQUARE_PROFILE, profile_parameters = (width = 0.04,))
        delta = [0.0, 1.0, 0.0]
        fractions = [0.375, 0.25, 0.25]
        output = zeros(3)
        z = 0.1
        for method in (:table, :component_temperature)
            base = cie_dem(edges, cie_db, dem; method)
            @test cie_dem!(output, edges, cie_db, dem; method, square...) === output
            @test (output - base) / 4e14 ≈ fractions - delta
            shifted = edges ./ (1 + z)
            shifted_base = cie_dem(shifted, cie_db, dem; method, redshift = z)
            shifted_profile = cie_dem(shifted, cie_db, dem; method, redshift = z, square...)
            scale = method === :table ? inv(1 + z) : 2 * (1 + z) / (1 + (1 + z)^2)
            @test (shifted_profile - shifted_base) / 4e14 ≈ scale .* (fractions - delta)
        end

        base = custom_nei(edges, nei_db, zone)
        @test custom_nei!(output, edges, nei_db, zone; square...) === output
        @test (output - base) / 12e14 ≈ fractions - delta

        wing_edges = center ./ [1.022, 1.008]
        @test (cie_dem(wing_edges, cie_db, dem; square...) -
            cie_dem(wing_edges, cie_db, dem)) / 4e14 ≈ [0.3]
        method = :component_temperature
        @test cie_dem(wing_edges, cie_db, dem; method, square...) ==
            cie_dem(wing_edges, cie_db, dem; method)
        @test (custom_nei(wing_edges, nei_db, zone; square...) -
            custom_nei(wing_edges, nei_db, zone)) / 12e14 ≈ [0.3]

        calls = Ref(0)
        temperatures = Set{Float64}()
        function track_context(x, line, p)
            @test line.atomic_number == 1
            @test line.atomic_mass ≈ 1.00794
            @test line.energy ≈ center
            @test line.wavelength ≈ 4.0
            push!(temperatures, line.kT)
            return square_profile_cdf(x, line, p)
        end
        tracking = LineProfile(track_context;
            support = square_profile_support, prepare = p -> (calls[] += 1; p))
        for (method, expected) in ((:table, Set((1.0, 3.0))), (:component_temperature, Set((2.0,))))
            empty!(temperatures)
            cie_dem(edges, cie_db, dem; method, line_profile = tracking, profile_parameters = square.profile_parameters)
            @test temperatures == expected
        end
        @test calls[] == 2

        asymmetric_density(x, _, p) = x < p.jump ? 1.0 : 3.0
        asymmetric = LineProfileDensity(asymmetric_density;
            support = (-0.02, 0.02), breakpoints = (_, p) -> (p.jump,))
        function skewed(jump)
            return cie_dem(edges, cie_db, dem; line_profile = asymmetric,
                profile_parameters = (; jump))
        end
        base = cie_dem(edges, cie_db, dem)
        @test (skewed(0.0) - base) / 4e14 ≈ [0.5625, 0.25, 0.125] - delta
        @test ForwardDiff.derivative(jump -> first(skewed(jump)) / 4e14, 0.0) ≈ 14.0625

        @test_throws ArgumentError cie_dem(edges, cie_db, dem; square..., thermal_broadening = true)
        @test_throws ArgumentError custom_nei(edges, nei_db, zone; square..., velocity = 100.0)
        @test_throws ArgumentError cie_dem(edges, cie_db, dem; profile_parameters = (width = 0.04,))
        @test_throws DomainError cie_dem(edges, cie_db, dem;
            line_profile = LineProfileDensity((_, _, _) -> 0.0; support = (-0.02, 0.02)))
        @test_throws DomainError cie_dem(edges, cie_db, dem;
            line_profile = LineProfile((x, _, _) -> 0.5 - x; support = (-0.02, 0.02)))
    end
end
