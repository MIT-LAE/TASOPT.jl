@testset "Materials" verbose=true begin
    database = TASOPT.materials.MaterialProperties
    @testset "Structural Alloys" begin
        Al7075 = StructuralAlloy("Al-7075")
        @test Al7075.ρ == database["Al-7075"]["density"]
        @test Al7075.E == database["Al-7075"]["youngs_modulus"]
        #Check that safety_factors are being applied
        @test Al7075.σmax == database["Al-7075"]["YTS"]/1.1/1.5 
        Al = StructuralAlloy("Al-7075"; max_avg_stress = 1.0, safety_factor = 2.0)
        @test Al.σmax == database["Al-7075"]["YTS"]/1.0/2.0
        @test Al.τmax == database["Al-7075"]["shear_strength"]/1.0/2.0
        @test Al.YTS == database["Al-7075"]["YTS"]
        @test Al.UTS == database["Al-7075"]["UTS"]
        @test Al.USS == database["Al-7075"]["shear_strength"]
    end

    @testset "Composite laminates" begin
        CL = TASOPT.materials.CompositeLaminate

        #Classical lamination theory for a balanced, symmetric laminate of 0/90 and +/-45 fabric plies
        #Ply inputs: E1, E2 from the HexPly 8552 data sheet (SPG 196-P); ν12, G12 from a T700SC plain-weave ply
        E1, E2, ν12, G12 = 85e9, 80e9, 0.0538, 4.2e9
        d = 1 - ν12^2 * E2 / E1
        Q11, Q22, Q12 = E1 / d, E2 / d, ν12 * E2 / d
        Q11_45 = (Q11 + Q22 + 2Q12 + 4G12) / 4
        Q12_45 = (Q11 + Q22 + 2Q12 - 4G12) / 4

        for (name, f45, nplies) in [("CFRP-IM7-8552-PW-0090", 1/5, 5), ("CFRP-IM7-8552-PW-QI", 1/2, 4)]
            lam = CL(name)
            A11 = (1 - f45) * Q11 + f45 * Q11_45
            A22 = (1 - f45) * Q22 + f45 * Q11_45
            A12 = (1 - f45) * Q12 + f45 * Q12_45
            @test lam.E1 ≈ A11 - A12^2 / A22 rtol = 2e-3
            @test lam.E2 ≈ A22 - A12^2 / A11 rtol = 2e-3
            @test lam.ν_eq ≈ A12 / sqrt(A11 * A22) rtol = 5e-3
            @test lam.E_eq ≈ sqrt(lam.E1 * lam.E2) rtol = 1e-3
            #Rule of mixtures with the data sheet fibre and resin densities
            @test lam.ρ ≈ lam.Vf * 1770 + (1 - lam.Vf) * 1301 rtol = 5e-3
            @test lam.plies_per_stack == nplies
        end

        @test_throws ErrorException CL("Al-2219-T87")
        @test_throws ErrorException CL("unobtanium")
    end

    @testset "Conductors" begin
        Cu = Conductor("Cu")
        @test Cu.ρ == database["Cu"]["density"] 
        @test TASOPT.materials.resxden(Cu) == 0.000150528
        @test TASOPT.materials.resistivity(Cu) == database["Cu"]["resistivity"]
        @test TASOPT.materials.resistivity(Cu, 300.0) ≈ 1.7264923200000005e-8
    end

    @testset "Insulators" begin
        PTFE = Insulator("PTFE")
        @test PTFE.ρ == database["PTFE"]["density"]
    end

    @testset "Thermal Insulators" begin
        poly = ThermalInsulator("polyurethane32")
        @test poly.ρ == database["polyurethane32"]["density"]
    end
    
    # Test that unreasonable requests throw errors
    ## Try making something structural with silver, a conductor using
    ## insulator properties or an insulator using conductor properties.
    @testset "Material errors" begin
        @test_throws ErrorException StructuralAlloy("unobtanium")
        @test_throws ErrorException Conductor("unobtanium")
        @test_throws ErrorException Insulator("unobtanium")
        @test_throws ErrorException ThermalInsulator("unobtanium")

        @test_throws ErrorException StructuralAlloy("Ag")
        @test_throws ErrorException Conductor("PTFE")
        @test_throws ErrorException Insulator("Cu")
    end
end
