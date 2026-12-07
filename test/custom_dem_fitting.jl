import SpectralFitting as SF

@testset "Fit-ready custom CIE DEM" begin
    mktempdir() do dir
        db = AtomDB(write_test_apec(joinpath(dir, "custom_dem")))
        edges = [1.0, 4.0, 8.0, 13.0]
        powerlaw(kT, p) = kT^p.alpha
        parameters = (alpha = SF.FitParam(1.0; lower_limit = -4.0, upper_limit = 4.0),)
        abundances = (Fe = SF.FitParam(0.6),)
        model = CIEDEM(db, powerlaw; parameters, abundances, K = 0.002)
        direct = CIEDEM(db, powerlaw; parameters, abundances, K = 0.002, cache_spectra = false)
        @test SF.parameter_names(model) == (:K, :Tmin, :Tmax, :alpha, :Fe, :redshift)
        @test model.alpha === SF.parameter_vector(model)[4]
        copied = copy(model)
        copied.alpha = -1.0
        @test copied.alpha.value == -1.0
        @test model.alpha.value == 1.0
        @test !hasproperty(model, :velocity)
        expected = cie_dem(edges, db, powerlaw; parameters = (alpha = 1.0,), abundances = (Fe = 0.6,),
            norm = 0.002)
        @test SF.invokemodel(edges, model) ≈ expected
        @test SF.invokemodel(edges, model + direct) ≈ 2 .* expected

        parameters0 = SF.get_value.(SF.parameter_vector(model))
        free = [1, 4, 5] # K, alpha, Fe. Keep the cache geometry constant.
        function fit_flux(component, trial)
            output = zeros(eltype(trial), length(edges) - 1, 1)
            full = parameters0 .+ zero(first(trial))
            full[free] = trial
            SF.invokemodel!(output, edges, component, full)
            return sum(output) / sum(expected)
        end
        starting = parameters0[free]
        gradient = ForwardDiff.gradient(p -> fit_flux(model, p), starting)
        @test gradient ≈ ForwardDiff.gradient(p -> fit_flux(direct, p), starting)
        @test abs(gradient[2]) > 0
        @test abs(gradient[3]) > 0
        @test gradient[1] ≈ inv(model.K.value)
        for i in (2, 3)
            delta = zeros(length(starting))
            delta[i] = 1e-5
            finite_difference = (fit_flux(model, starting + delta) - fit_flux(model, starting - delta)) / 2e-5
            @test gradient[i] ≈ finite_difference rtol = 1e-6
        end
        bins = DEMBins([1.0, 3.0], [1.0])
        @test SF.invokemodel(edges, CIEDEM(db, bins; K = 0.002)) ≈
            cie_dem(edges, db, bins; norm = 0.002)
        @test !isempty(find_lines(model, 3.9, 4.1))

        components = DEMComponents([1.8, 2.7], [1.0, 2.0])
        for options in ((method = :component_temperature,), (continuum = :integrated,))
            fit_model = CIEDEM(db, components; K = 0.002, options..., thermal_broadening = true)
            standalone = cie_dem(edges, db, components; norm = 0.002, options..., thermal_broadening = true)
            @test SF.invokemodel(edges, fit_model) ≈ standalone
            @test SF.invokemodel(edges, fit_model) ≈ standalone
            @test !isempty(find_lines(fit_model, 3.9, 4.1))
        end

        line_edges = (db.constants.kev_angstrom / 4) ./ [1.03, 1.003, 0.99, 0.98]
        profile = (line_profile = TEST_SQUARE_PROFILE,)
        for method in (:table, :component_temperature)
            profile_parameters = (width = SF.FitParam(0.02; lower_limit = 0.001, upper_limit = 0.1),)
            fitted = CIEDEM(db, components; method, profile..., profile_parameters, K = 0.002)
            @test last(SF.parameter_names(fitted)) === :width
            initial = SF.invokemodel(line_edges, fitted)
            fitted.width = 0.04
            updated = SF.invokemodel(line_edges, fitted)
            @test updated ≈ cie_dem(line_edges, db, components; method, profile...,
                profile_parameters = (width = 0.04,), norm = 0.002)
            @test !isapprox(initial, updated)
        end
        @test_throws ArgumentError CIEDEM(db, powerlaw; parameters, profile...,
            profile_parameters = (alpha = 0.01,))
    end
end
