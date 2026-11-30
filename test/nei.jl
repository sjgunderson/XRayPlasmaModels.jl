@testset "Ion-resolved AtomDB spectra and shared loader" begin
    mktempdir() do dir
        prefix = write_test_apec(joinpath(dir, "apec"))
        edges = [1.0, 4.0, 8.0, 13.0]
        cie = AtomDB(prefix)
        expected_cie = apec(edges, cie; kT = 2.0)
        widths = diff(edges)
        hydrogen = 2 .* widths
        neutral = widths ./ 2 .+ [2.0, 0.0, 0.0]
        singly_ionized = widths .+ [6.0, 0.0, 0.0]
        doubly_ionized = 3 .* widths .+ [0.0, 3.0, 0.0]
        high_equilibrium = 0.125 .* neutral .+ 0.25 .* singly_ionized .+ 0.625 .* doubly_ionized
        low_equilibrium = 0.25 .* neutral .+ 0.25 .* singly_ionized .+ 0.5 .* doubly_ionized

        for variable_continuum in (false, true)
            neiprefix = variable_continuum ? joinpath(dir, "variable") : prefix
            eigenfile = write_test_nei(neiprefix; variable_continuum)
            db = if variable_continuum
                XRayPlasmaModels.load(AtomDB, cie.linefile, cie.cocofile;
                    nei = (neiprefix * "_nei_line.fits", neiprefix * "_nei_comp.fits"), eigenfile)
            else
                XRayPlasmaModels.load(AtomDB, prefix; eigenfile)
            end
            neionly = XRayPlasmaModels.load(AtomDB; nei = neiprefix, eigenfile)
            @test apec(edges, db; kT = 2.0) == expected_cie
            @test apec(edges, db; kT = 2.0, thermal_broadening = true) ==
                apec(edges, cie; kT = 2.0, thermal_broadening = true)
            @test all(isnothing, db.nei.slices)
            @test all(isnothing, db.nei.balances)
            @test_throws ArgumentError nei(edges, cie)
            @test_throws ArgumentError apec(edges, neionly)
            @test_throws ArgumentError XRayPlasmaModels.load(AtomDB; nei = neiprefix)

            initial = 1e14 .* (hydrogen .+ neutral)
            @test nei(edges, db; tau = 0.0) ≈ initial
            @test nei(edges, neionly; tau = 0.0) ≈ initial
            @test !isnothing(db.nei.slices[1]) && isnothing(db.nei.slices[2])
            @test nei(edges, db; tau = 0, kT = 2) ≈ 2 .* initial
            @test nei(edges ./ 2, db; tau = 0, redshift = 1, norm = 4) ≈ 2 .* initial
            @test nei(edges, db; tau = 0, abundance = 0) ≈ 1e14 .* hydrogen
            @test equil(edges, db) ≈ 1e14 .* (hydrogen .+ low_equilibrium)
            @test rnei(edges, db; kT_init = 3.0, tau = 0.0) ≈ 1e14 .* (hydrogen .+ high_equilibrium)
            @test rnei(edges, db; kT_init = 1.0, tau = 1e12) ≈ equil(edges, db)
            @test nei(edges, db; tau = 1e16) ≈ equil(edges, db)

            # With the asymmetric basis, the second ionic stage gets a contribution
            # from both modes. The neutral population is the remainder.
            f3 = 0.5 * (1 - exp(-2))
            f2 = 0.25 - 0.5 * exp(-1) + 0.25 * exp(-2)
            expected = 1e14 .* (hydrogen .+ (1 - f2 - f3) .* neutral .+
                f2 .* singly_ionized .+ f3 .* doubly_ionized)
            out = similar(expected)
            @test nei!(out, edges, db; tau = 1e11) === out
            @test out ≈ expected
            @test bnei(edges, db; tau = 1e11, velocity = 150) ≈ expected
            @test_throws ArgumentError nei(edges, db; velocity = 150)
            @test_throws DomainError nei(edges, db; tau = -1.0)
            @test_throws DomainError rnei(edges, db; kT_init = 0.0)
        end
    end
end
