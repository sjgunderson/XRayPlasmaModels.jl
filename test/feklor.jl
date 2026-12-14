using ForwardDiff: derivative

@testset "Neutral Fe Kα fluorescence" begin
    edges = [6.380, 6.3896, 6.3916, 6.396, 6.400, 6.403, 6.404, 6.4055, 6.411, 6.440]
    # Integrals of the published components evaluated independently with scipy.special.voigt_profile.
    # Multiple resolved bins are needed to catch an error in the component ratios.
    lorentzians = [0.105796040171120, 0.117307793759494, 0.101561621154030,
        0.0680689782772851, 0.180341358335937, 0.139521462576603,
        0.152282461376500, 0.0718834608398544, 0.0278337855581364]
    voigts = [0.135378682195959, 0.0587223455590634, 0.127595326258253,
        0.141961039923781, 0.152295900477072, 0.0543695068664171,
        0.0768946043200834, 0.164033031893440, 0.0492253671290244]
    velocity = 180.0
    @test feklor(edges) ≈ lorentzians
    @test isapprox(bfeklor(edges; velocity), voigts; rtol = 1e-8)
    @test bfeklor(edges; velocity = 0.0) == feklor(edges)
    @test zfeklor(edges; redshift = 0.0) == feklor(edges)
    @test sum(feklor(edges)) < 1.0
    @test only(feklor([0.0, 1e6])) ≈ 1.0
    @test only(bfeklor([0.0, 1e6]; velocity)) ≈ 1.0

    for redshift in (-0.02, 0.13)
        shift = 1 + redshift
        observed = edges ./ shift
        @test zfeklor(observed; redshift) ≈ lorentzians ./ shift
        @test zbfeklor(observed; redshift, velocity) ≈ voigts ./ shift
    end

    for (model!, model, options) in (
            (feklor!, feklor, (;)), (zfeklor!, zfeklor, (; redshift = 0.01)),
            (bfeklor!, bfeklor, (; velocity)), (zbfeklor!, zbfeklor, (; redshift = 0.01, velocity)))
        output = fill(NaN, length(edges) - 1)
        @test model!(output, edges; norm = 2.3, options...) === output
        @test output ≈ 2.3 .* model(edges; options...)
    end

    flux(v) = bfeklor(edges; velocity = v)[1]
    centered_difference = (flux(velocity + 0.01) - flux(velocity - 0.01)) / 0.02
    @test isapprox(derivative(flux, velocity), centered_difference; rtol = 1e-6)
    @test_throws DomainError zfeklor(edges; redshift = -1.0)
    @test_throws DomainError bfeklor(edges; velocity = -1.0)
    @test_throws ArgumentError feklor(reverse(edges))
    @test_throws DimensionMismatch feklor!(zeros(1), edges)
end

if !isnothing(Base.find_package("SpectralFitting"))
    import SpectralFitting

    @testset "Fit-ready Fe Kα models" begin
        edges = [6.380, 6.390, 6.397, 6.402, 6.404, 6.407, 6.420]
        K, redshift = 2.3, 0.001
        velocity = SpectralFitting.FitParam(180.0; lower_limit = 1.0, upper_limit = 900.0)
        for (model, names, expected) in (
                (Feklor(; K), (:K,), feklor(edges; norm = K)),
                (Zfeklor(; K, redshift), (:K, :redshift), zfeklor(edges; norm = K, redshift)),
                (Bfeklor(; K, velocity), (:K, :velocity), bfeklor(edges; norm = K, velocity = 180.0)),
                (Zbfeklor(; K, velocity, redshift), (:K, :velocity, :redshift),
                    zbfeklor(edges; norm = K, velocity = 180.0, redshift)))
            @test Tuple(SpectralFitting.parameter_names(model)) == names
            @test SpectralFitting.invokemodel(edges, model) ≈ expected
        end
        @test SpectralFitting.invokemodel(edges, Feklor(; K) + Bfeklor(; K, velocity)) ≈
            feklor(edges; norm = K) + bfeklor(edges; norm = K, velocity = 180.0)
    end
end
