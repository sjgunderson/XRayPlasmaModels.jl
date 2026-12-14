using ForwardDiff: derivative

@testset "Neutral Compton reflection" begin
    edges = [0.08, 0.09, 0.14, 0.32, 0.6, 1, 2, 4, 6.9, 7.05, 7.20, 8, 10, 11, 12,
        15, 20, 30, 45, 70, 110, 180, 300, 500, 800, 1200, 1600]
    widths = diff(edges)
    mids = edges[1:end-1] .+ widths ./ 2
    incident = mids .^ (-1.8) .* exp.(-mids ./ 200) .* widths
    precision = 2e-5

    # Reference bins from the XSPEC MZCompRefl kernels with Verner opacities.
    # Sample the low energy cutoff, Fe edge, transition, Compton hump and tail.
    bins = [1, 3, 9, 10, 13, 14, 17, 21, 24, 26]
    reference = [0.0, 8.19047316814e-4, 5.31510234703e-4, 2.76297615164e-4,
        2.07255086986e-3, 2.17678719530e-3, 1.60428971836e-2, 1.15181737338e-3,
        2.43111560479e-6, 0.0]
    shifted_reference = [0.0, 1.62318512269e-3, 3.47144046022e-4, 3.51020364847e-4,
        2.74505067365e-3, 2.88506855377e-3, 2.36865939969e-2, 1.06090182844e-3,
        6.34928643235e-11, 0.0]
    reflected = reflect(edges, incident; rel_refl = -1.0, precision)
    @test all(isapprox.(reflected[bins], reference; rtol = 1e-3, atol = 1e-13))
    shifted = reflect(edges, incident; rel_refl = -1.0, cos_incl = 0.83, redshift = 0.12,
        abundance = 0.6, iron_abundance = 1.7, precision)
    @test all(isapprox.(shifted[bins], shifted_reference; rtol = 1e-3, atol = 1e-13))
    @test all(>=(0), reflected)
    @test reflect(edges, incident) == incident
    @test reflect(edges, incident; rel_refl = 2.0, precision) ≈ incident .+ 2 .* reflected
    @test reflect(edges ./ 1.12, incident; rel_refl = -1.0, redshift = 0.12, precision) ≈ reflected

    output = copy(incident)
    @test reflect!(output, edges; rel_refl = -1.0, precision) === output
    @test output == reflected
    @test all(isfinite, reflect(edges, incident; rel_refl = -1.0, abundance = 0.0, iron_abundance = 0.0))
    limited = reflect(edges, incident; rel_refl = 1.0, max_energy = 20.0, precision)
    @test limited[mids .> 20] == incident[mids .> 20]
    @test limited[mids .<= 20] ≈ (incident .+ reflected)[mids .<= 20]

    band = [10.0, 12.0, 15.0, 20.0, 40.0, 79.9998, 79.9999, 80.0, 80.0001, 80.0002, 160.0]
    hard_photons = zeros(length(band) - 1)
    hard_photons[7] = 1.0
    downscattered = reflect(band, hard_photons; rel_refl = -1.0)
    @test downscattered[3] > 0.0
    @test downscattered[end] == 0.0
    shape = downscattered[3]
    combined(scale) = reflect(band, hard_photons; rel_refl = scale)[3]
    @test derivative(combined, 0.0) ≈ shape
    @test derivative(combined, 1.0) ≈ shape

    @test_throws DomainError reflect(edges, incident; cos_incl = 1.1)
    @test_throws DomainError reflect(edges, incident; redshift = -1.0)
    @test_throws DomainError reflect(edges, incident; iron_abundance = -1.0)
    @test_throws DimensionMismatch reflect(edges, incident[2:end])
end

if !isnothing(Base.find_package("SpectralFitting"))
    import SpectralFitting

    @testset "SpectralFitting Reflect convolution" begin
        edges = exp.(range(log(0.5), log(600.0); length = 51))
        continuum = SpectralFitting.PowerLaw()
        kernel = Reflect(; rel_refl = 0.8, cos_incl = 0.6, iron_abundance = 1.2)
        @test Tuple(SpectralFitting.parameter_names(kernel)) ==
            (:rel_refl, :redshift, :abundance, :iron_abundance, :cos_incl)
        incident = SpectralFitting.invokemodel(edges, continuum)
        actual = SpectralFitting.invokemodel(edges, kernel(continuum))
        @test actual ≈ reflect(edges, incident; rel_refl = 0.8, cos_incl = 0.6, iron_abundance = 1.2)
    end
end
