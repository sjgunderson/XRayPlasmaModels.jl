import SpectralFitting as SF

@testset "Experimental custom NEI fitting" begin
    mktempdir() do dir
        prefix = joinpath(dir, "custom_nei_fit")
        db = XRayPlasmaModels.load(; nei = prefix, eigenfile = write_test_nei(prefix))
        edges = [1.0, 4.0, 8.0, 13.0]
        function carbon_model(p)
            fractions = (1 - p.ionized, p.ionized, 0.0, 0.0, 0.0, 0.0, 0.0)
            return NEIZone(2.0; ions = (C = fractions,), other_ions = :cie)
        end
        parameters = (ionized = SF.FitParam(0.4; upper_limit = 1.0),)
        model = CustomNEI(db, carbon_model; parameters, K = 2e-3)
        @test SF.parameter_names(model) == (:K, :ionized, :abundance, :redshift)
        @test !hasproperty(model, :velocity)
        copied = copy(model)
        copied.ionized = 0.6
        @test model.ionized.value == 0.4
        expected = custom_nei(edges, db, carbon_model; parameters = (ionized = 0.4,), norm = 2e-3)
        @test SF.invokemodel(edges, model) ≈ expected
        @test SF.invokemodel(edges, model + model) ≈ 2 .* expected

        history_model(p) = NEIZone(NEIHistory(_ -> 2.0, p.age; initial = CIEInitial(3.0), steps = 4))
        fitted_history = CustomNEI(db, history_model; parameters = (age = SF.FitParam(3e11),), K = 2e-3)
        @test SF.invokemodel(edges, fitted_history) ≈
            rnei(edges, db; kT = 2.0, kT_init = 3.0, tau = 3e11, norm = 2e-3)

        line_edges = (db.constants.kev_angstrom / 4) ./ [1.03, 1.003, 0.99, 0.98]
        profiled = CustomNEI(db, carbon_model; parameters, K = 2e-3, line_profile = TEST_SQUARE_PROFILE,
            profile_parameters = (width = SF.FitParam(0.04; lower_limit = 0.001),))
        @test SF.parameter_names(profiled) == (:K, :ionized, :abundance, :redshift, :width)
        @test SF.invokemodel(line_edges, profiled) ≈ custom_nei(line_edges, db, carbon_model;
            parameters = (ionized = 0.4,), norm = 2e-3, line_profile = TEST_SQUARE_PROFILE,
            profile_parameters = (width = 0.04,))
    end
end
