import ForwardDiff

@testset "Experimental custom NEI zones" begin
    mktempdir() do dir
        pl = XRayPlasmaModels
        prefix = joinpath(dir, "custom_nei")
        db = pl.load(; nei = prefix, eigenfile = write_test_nei(prefix))
        edges = [1.0, 4.0, 8.0, 13.0]

        # The first spectral line has emitter C II, but the second row of
        # that same line is driven by C II instead of C I.
        carbon = (0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        zone = NEIZone(2.0; ions = (C = carbon,), other_ions = :cie)
        expected = 2e14 .* (diff(edges) .+ [6, 0, 0])
        @test custom_nei(edges, db, zone; abundances = (H = 0.0,)) ≈ expected
        out = similar(expected)
        @test custom_nei!(out, edges, db, _ -> (zone,); abundances = (H = 0.0,)) === out
        @test out ≈ expected

        equilibrium = NEIZone(2.0; ions = (;), other_ions = :cie)
        @test custom_nei(edges, db, equilibrium) ≈ equil(edges, db; kT = 2.0)
        @test_throws ArgumentError custom_nei(edges, db, NEIZone(2.0; ions = (C = carbon,)))
        @test_throws ArgumentError NEIZone(2.0; ions = (C = (0.1, 0.9),))
        @test_throws ArgumentError NEIZone(2.0; ions = (C = (1.0, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0),))
        @test_throws DomainError custom_nei(edges, db, NEIZone(0.5; ions = (C = carbon,), other_ions = :cie))
        @test_throws ArgumentError custom_nei(edges, db, ())
        @test_throws ArgumentError custom_nei(edges, db, _ -> 1)
    end
end

@testset "Experimental custom NEI histories" begin
    mktempdir() do dir
        pl = XRayPlasmaModels
        prefix = joinpath(dir, "custom_history")
        db = pl.load(; nei = prefix, eigenfile = write_test_nei(prefix))
        edges = [1.0, 4.0, 8.0, 13.0]
        tau_end = 3e11

        neutral_history = NEIHistory(_ -> 2.0, tau_end; steps = 5)
        @test custom_nei(edges, db, NEIZone(neutral_history)) ≈ nei(edges, db; kT = 2.0, tau = tau_end)
        @test custom_nei(edges, db, NEIZone(neutral_history; at_tau = 0.0)) ≈ nei(edges, db; kT = 2.0, tau = 0.0)
        @test_throws DomainError NEIZone(neutral_history; at_tau = 2 * tau_end)

        hot_history = NEIHistory(_ -> 2.0, tau_end; initial = CIEInitial(3.0), steps = 6)
        zones = (NEIZone(hot_history; weight = 3.0), NEIZone(hot_history; at_tau = 8e10, weight = 1.0))
        early = rnei(edges, db; kT = 2.0, kT_init = 3.0, tau = 8e10)
        late = rnei(edges, db; kT = 2.0, kT_init = 3.0, tau = tau_end)
        @test custom_nei(edges, db, zones) ≈ (early .+ 3 .* late) ./ 4
        equilibrium = NEIZone(1.5; ions = (;), other_ions = :cie, weight = 1.0)
        @test custom_nei(edges, db, (first(zones), equilibrium)) ≈
            (3 .* late .+ equil(edges, db; kT = 1.5)) ./ 4

        ages = pl.pshock_ages(0.0, tau_end)
        shock_zones = map((age, weight) -> NEIZone(neutral_history; at_tau = age, weight),
            ages.ages, ages.weights)
        @test custom_nei(edges, db, shock_zones) ≈ pshock(edges, db; kT = 2.0, tau_high = tau_end)

        # Two rate-table nodes with different equilibria. The late state
        # depends on the early step and emits at the endpoint temperature.
        jump_age = tau_end / 2
        history = NEIHistory(tau -> tau < jump_age ? 1.0 : 3.0, tau_end; steps = 2)
        table = pl.ion_balance_table(db.nei, 6, db.constants)
        fractions = [1.0, zeros(6)...]
        work, modes = zeros(6), zeros(6)
        pl.advance_ions!(fractions, table, 1.0, jump_age, work, modes)
        pl.advance_ions!(fractions, table, 3.0, jump_age, work, modes)
        expected = NEIZone(3.0; ions = (C = fractions,), other_ions = :cie)
        @test custom_nei(edges, db, NEIZone(history)) ≈ custom_nei(edges, db, expected)

        custom_age(age) = sum(custom_nei(edges, db, NEIZone(neutral_history; at_tau = age))) * 1e-14
        builtin_age(age) = sum(nei(edges, db; kT = 2.0, tau = age)) * 1e-14
        @test ForwardDiff.derivative(custom_age, 8.1e10) ≈ ForwardDiff.derivative(builtin_age, 8.1e10)
    end
end
