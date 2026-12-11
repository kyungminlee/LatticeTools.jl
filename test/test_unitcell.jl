using Test
using LatticeTools


@testset "UnitCell" begin
    latticevectors = [0.5 0.0; 0.0 1.0]

    @testset "Constructors" begin
        uc = makeunitcell(latticevectors)
        @test isapprox(uc.latticevectors, latticevectors)
        @test isapprox(uc.reducedreciprocallatticevectors, [2.0 0.0; 0.0 1.0])
        @test isapprox(uc.reciprocallatticevectors, [4*pi 0.0; 0.0 2*pi])

        uc2 = makeunitcell([[0.5,0.0], [0.0,1.0]])

        @test_throws ArgumentError makeunitcell(latticevectors; SiteType=Int)
        @test_throws ArgumentError makeunitcell([1.0 0.0;]; SiteType=String)
        @test_throws ArgumentError makeunitcell([1.0 0.0; 1.0 0.0]; SiteType=String)
        @test_throws ArgumentError makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String, tol=-1E-8)

        uc1d = makeunitcell(2.0)
        uc1d.latticevectors == 2.0 * ones(Float64, 1, 1)
    end

    @testset "Equality" begin
        uc1 = makeunitcell([2.0 0.0; 1.0 2.0]; SiteType=String)
        uc2 = makeunitcell([2.0 0.0; 1.0 2.0]; SiteType=String)
        uc3 = makeunitcell([2.0 0.0; 1.0 2.0]; SiteType=Tuple{String, Int})
        uc4 = makeunitcell([2.0 0.0; 0.0 2.0]; SiteType=String)
        @test uc1 == uc2
        @test uc1 != uc3
        @test uc1 != uc4

        # orbitals take part in the comparison
        uc5 = makeunitcell([2.0 0.0; 1.0 2.0]; SiteType=String)
        uc6 = makeunitcell([2.0 0.0; 1.0 2.0]; SiteType=String)
        addsite!(uc5, "A", FractCoord([0, 0], [0.0, 0.0]))
        addsite!(uc6, "A", FractCoord([0, 0], [0.0, 0.0]))
        @test uc5 == uc6
        addorbital!(uc5, "s", "A")
        @test uc5 != uc6
        addorbital!(uc6, "s", "A")
        @test uc5 == uc6
    end

    @testset "AngledLatticeVectors" begin
        uc1 = makeunitcell([2.0 0.0; 1.0 2.0])
        uc2 = makeunitcell([[2.0, 1.0], [0.0, 2.0]])
        @test uc1 == uc2
        @test isapprox(uc1.reciprocallatticevectors / π, [1.0 -0.5; 0.0 1.0])
        @test isapprox(uc2.reciprocallatticevectors / π, [1.0 -0.5; 0.0 1.0])
    end

    @testset "Methods" begin
        uc = makeunitcell(latticevectors)
        fc1 = FractCoord([0, 0], [0.5, 0.0])
        fc2 = FractCoord([0, 0], [0.0, 0.5])
        index1 = addsite!(uc, "Ox", fc1)
        index2 = addsite!(uc, "Oy", fc2)
        @test index1 == 1
        @test index2 == 2

        @test dimension(uc) == 2
        @test numsites(uc) == 2
        @test hassite(uc, "Ox")
        @test hassite(uc, "Oy")
        @test !hassite(uc, "Oz")
        @test getsiteindex(uc, "Ox") == 1
        @test getsiteindex(uc, "Oy") == 2
        @test getsite(uc, "Ox") == ("Ox", fc1)
        @test getsite(uc, "Oy") == ("Oy", fc2)
        @test getsitecoord(uc, "Ox") == fc1
        @test getsitecoord(uc, "Oy") == fc2
        @test getsiteindexcoord(uc, "Ox") == (1, fc1)
        @test getsiteindexcoord(uc, "Oy") == (2, fc2)

        @test getsite(uc, 1) == ("Ox", fc1)
        @test getsite(uc, 2) == ("Oy", fc2)
        @test getsitename(uc, 1) == "Ox"
        @test getsitename(uc, 2) == "Oy"
        @test getsitecoord(uc, 1) == fc1
        @test getsitecoord(uc, 2) == fc2

        # orbitals
        @test numorbitals(uc) == 0

        addorbital!(uc, "px1", 1)
        addorbital!(uc, "py1", "Ox")
        addorbital!(uc, "px2", 2)
        addorbital!(uc, "py2", "Oy")

        @test numorbitals(uc) == 4

        @test hasorbital(uc, "px1")
        @test hasorbital(uc, "py1")
        @test !hasorbital(uc, "pz1")
        @test getorbitalindex(uc, "px1") == 1
        @test getorbitalindex(uc, "py1") == 2
        @test getorbital(uc, 2) == ("py1", 1)
        @test getorbital(uc, "px2") == ("px2", 2)
        @test getorbitalname(uc, 1) == "px1"
        @test getorbitalname(uc, 2) == "py1"
        @test getorbitalsiteindex(uc, 1) == 1
        @test getorbitalsiteindex(uc, 2) == 1
        @test getorbitalsiteindex(uc, 3) == 2
        @test getorbitalsiteindex(uc, 4) == 2
        @test getorbitalcoord(uc, 3) == getsitecoord(uc, 2)
    end

    @testset "orbital at a coordinate" begin
        uc = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String, OrbitalType=String)
        fc1 = FractCoord([0, 0], [0.5, 0.0])
        fc2 = FractCoord([0, 0], [0.0, 0.5])
        @test addorbital!(uc, "Ox", fc1) == 1
        @test addorbital!(uc, "Oy", fc2) == 2
        @test numsites(uc) == 2
        @test getsitename(uc, 1) == "Ox" && getsitecoord(uc, 1) == fc1
        # a second orbital at an existing site
        @test addorbital!(uc, "Ox2", fc1) == 3
        @test numsites(uc) == 2
        @test getorbitalsiteindex(uc, 3) == 1
        # a new site with a name of its own
        @test addorbital!(uc, "d", FractCoord([0, 0], [0.5, 0.5]); sitename="Cu") == 4
        @test getsitename(uc, 3) == "Cu"
        @test getorbitalcoord(uc, "d") == FractCoord([0, 0], [0.5, 0.5])
        @test getorbitalcoord(uc, "Ox2") == fc1
        @test getorbitalindexcoord(uc, "Oy") == (2, fc2)
        @test_throws KeyError getorbitalcoord(uc, "nope")
        @test_throws ArgumentError addorbital!(uc, "Ox", fc1)  # duplicate orbital
        @test_throws ArgumentError addorbital!(uc, "z", FractCoord([0], [0.5]))
        @test_throws ArgumentError addorbital!(uc, "z", FractCoord([1, 0], [0.5, 0.0]))
        @test_throws ArgumentError addorbital!(uc, "z", FractCoord([0, 0], [0.25, 0.0]); sitename="Cu")
        @test numorbitals(uc) == 4 && numsites(uc) == 3

        # the name of the orbital is not a valid name of a site
        uc2 = makeunitcell(1.0; SiteType=String, OrbitalType=Symbol)
        @test_throws ArgumentError addorbital!(uc2, :s, FractCoord([0], [0.0]))
        @test numsites(uc2) == 0 && numorbitals(uc2) == 0
        @test addorbital!(uc2, :s, FractCoord([0], [0.0]); sitename="A") == 1

        # untyped names, and rational coordinates
        uc3 = makeunitcell(1.0)
        @test addorbital!(uc3, :up, FractCoord([0], [1//2])) == 1
        @test addorbital!(uc3, :dn, FractCoord([0], [0.5])) == 2
        @test numsites(uc3) == 1
        @test isexact(getorbitalcoord(uc3, :dn))
    end

    @testset "Methods Exceptions" begin
        uc = makeunitcell(latticevectors; SiteType=String)
        addsite!(uc, "Ox", FractCoord([0, 0], [0.0, 0.0]))
        @test_throws ArgumentError addsite!(uc, "Oy", FractCoord([0], [0.5]))
        @test_throws ArgumentError addsite!(uc, "Ox", FractCoord([0, 0], [0.0, 0.5]))
        @test_throws ArgumentError addsite!(uc, "Ox2", FractCoord([0, 0], [0.0, 0.0]))
        @test_throws ArgumentError addsite!(uc, "Ox2", FractCoord([1, 0], [0.0, 0.0]))
    end

    @testset "Type" begin
        uc = makeunitcell(latticevectors; SiteType=String)
        fc = Dict("Ox" => FractCoord([0, 0], [0.5, 0.0]),
                  "Oy" => FractCoord([0, 0], [0.0, 0.5]))
        for site in ["Ox", "Oy"]
            addsite!(uc, site, fc[site])
        end
        @test getsitename(uc, 1) == "Ox"
        @test getsitename(uc, 2) == "Oy"
    end

    @testset "fract2carte/carte2fract" begin
        latticevectors = [0.5 0.0; 0.0 1.0]
        uc = makeunitcell(latticevectors)

        rawfractcoord = [-1.2, 1.5]

        correctfractcoord = FractCoord([-2, 1], [0.8, 0.5])
        correctcartecoord = [-0.6, 1.5]

        fractcoord = FractCoord(rawfractcoord)
        cartecoord = fract2carte(uc, fractcoord)
        newfractcoord = carte2fract(uc, cartecoord)
        @test isapprox(fractcoord, correctfractcoord)
        @test isapprox(cartecoord, correctcartecoord)
        @test isapprox(newfractcoord, correctfractcoord)

        @testset "tolerance" begin
            latticevectors = [1.0 0.0; 0.0 1.0]
            uc = makeunitcell(latticevectors)

            fc1 = carte2fract(uc, [1.0 - 1E-9, 1.0])
            fc2 = carte2fract(uc, [1.0 - 1E-9, 1.0]; tol=0.0)
            @test fc1.whole == [1, 1]
            @test isapprox(fc1.fraction, [0.0, 0.0])
            @test fc2.whole == [0, 1]
            @test isapprox(fc2.fraction, [1.0, 0.0])
        end
    end

    @testset "fract2carte/carte2fract exception" begin
        latticevectors = [0.5 0.0; 0.0 1.0]
        uc1 = makeunitcell(latticevectors)

        carte2fract(uc1, [1.0, 2.0])
        @test_throws ArgumentError carte2fract(uc1, [1.0])
        @test_throws ArgumentError carte2fract(uc1, [1.0, 2.0, 3.0])

        fract2carte(uc1, FractCoord([1,2], [0.1, 0.2]))
        @test_throws ArgumentError fract2carte(uc1, FractCoord([1], [0.1]))
        @test_throws ArgumentError fract2carte(uc1, FractCoord([1,2,3], [0.1, 0.2, 0.3]))
    end

    @testset "momentumgrid" begin
        uc = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)

        @test_throws ArgumentError momentumgrid(uc, [2,])
        @test_throws ArgumentError momentumgrid(uc, [2,3,4])
        @test_throws ArgumentError momentumgrid(uc, [-2,3])

        kg = momentumgrid(uc, [2,3])
        for i in 1:2, j in 1:3
            @test isapprox(kg[i,j], [2π * (i-1) / 2, 2π * (j-1) / 3])
        end
    end

    @testset "whichunitcell" begin
        uc = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(uc, "A", FractCoord([0,0], [0.1, 0.1]))
        addsite!(uc, "B", FractCoord([0,0], [0.2, 0.2]))
        @test whichunitcell(uc, "A", [1.1, 2.1]) == [1, 2]
        @test whichunitcell(uc, "A", FractCoord([1,2], [0.1, 0.1])) == [1, 2]
        @test_throws ArgumentError whichunitcell(uc, "B", [1.1, 2.1])
        @test_throws ArgumentError whichunitcell(uc, "B", FractCoord([1,2], [0.1, 0.1]))
    end

    @testset "findsiteindex" begin
        uc = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(uc, "A", FractCoord([0, 0], [0.0, 0.0]))
        @test findsiteindex(uc, FractCoord([0,0], [0.0, 0.0])) == (1, [0,0])
        @test findsiteindex(uc, FractCoord([1,0], [0.0, 0.0])) == (1, [1,0])

        @test findsiteindex(uc, FractCoord([0,0], [0.2, 0.2])) == (-1, Int[])
    end

    @testset "rational coordinates" begin
        # honeycomb lattice, with the sites at the threefold axes
        uc = makeunitcell([1.0 -0.5; 0.0 sqrt(3)/2]; SiteType=String)
        addsite!(uc, "A", FractCoord([1//3, 2//3]))
        addsite!(uc, "B", [0, 0], [2//3, 1//3])
        @test getsitecoord(uc, "A") isa FractCoord{Rational{Int}}
        @test getsitecoord(uc, "B") isa FractCoord{Rational{Int}}
        @test_throws ArgumentError addsite!(uc, "C", FractCoord([1//3, 2//3]))
        @test_throws ArgumentError addsite!(uc, "C", FractCoord([1/3, 2/3]))
        @test findsiteindex(uc, FractCoord([4//3, -1//3])) == (1, [1, -1])
        @test findsiteindex(uc, FractCoord([4/3, -1/3])) == (1, [1, -1])
        @test findsiteindex(uc, FractCoord([1//2, 1//2])) == (-1, Int[])
        @test whichunitcell(uc, "B", FractCoord([5//3, 7//3])) == [1, 2]
        @test_throws ArgumentError whichunitcell(uc, "B", FractCoord([1//3, 7//3]))
        @test fract2carte(uc, getsitecoord(uc, "A")) ≈ [0.0, 1/sqrt(3)]

        # the threefold and sixfold rotations, and the mirrors
        @test findsitemap(uc, PointOperation([0 -1; 1 -1])) == [(1, [-1, -1]), (2, [-1, 0])]
        @test findsitemap(uc, PointOperation([1 -1; 1 0])) == [(2, [-1, 0]), (1, [0, 0])]
        @test findsitemap(uc, PointOperation([0 1; 1 0])) == [(2, [0, 0]), (1, [0, 0])]

        # a float site can be added to the same unit cell
        addsite!(uc, "C", FractCoord([0.1, 0.2]))
        @test getsitecoord(uc, "C") isa FractCoord{Float64}
        @test getsitecoord(uc, "A") isa FractCoord{Rational{Int}}

        @testset "supercell" begin
            uc = makeunitcell([1.0 -0.5; 0.0 sqrt(3)/2]; SiteType=String)
            addsite!(uc, "A", FractCoord([1//3, 2//3]))
            addsite!(uc, "B", FractCoord([2//3, 1//3]))
            ucf = makeunitcell([1.0 -0.5; 0.0 sqrt(3)/2]; SiteType=String)
            addsite!(ucf, "A", FractCoord([1/3, 2/3]))
            addsite!(ucf, "B", FractCoord([2/3, 1/3]))
            for shape in ([3 0; 0 3], [2 -1; 1 1], [4 -2; 2 2])
                lattice = makelattice(uc, shape)
                latticef = makelattice(ucf, shape)
                n = numsites(lattice.supercell)
                @test n == numsites(latticef.supercell)
                for i in 1:n
                    fc = getsitecoord(lattice.supercell, i)
                    @test fc isa FractCoord{Rational{Int}}
                    @test getsitename(lattice.supercell, i) == getsitename(latticef.supercell, i)
                    @test isapprox(fc, getsitecoord(latticef.supercell, i); atol=1E-8)
                    @test fract2carte(lattice.supercell, fc) ≈ fract2carte(latticef.supercell, getsitecoord(latticef.supercell, i))
                end
                tsym = FiniteTranslationSymmetry(lattice)
                psym = project(PointSymmetryDatabase.find("6mm"), [1 0 0; 0 1 0])
                for sym in (tsym, psym)
                    @test elements(embed(lattice, sym)) == elements(embed(latticef, sym))
                end
            end
        end
    end

end
