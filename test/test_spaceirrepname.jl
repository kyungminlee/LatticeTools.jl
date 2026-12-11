using Test
using LatticeTools
using LinearAlgebra

@testset "space irrep name" begin
    RSO = SpaceOperation{Int, Rational{Int}}

    function make_sites(latticevectors, sites)
        unitcell = make_unitcell(latticevectors; SiteType=String)
        for (i, fc) in enumerate(sites)
            addsite!(unitcell, "S$i", FractCoord(fc))
        end
        return unitcell
    end

    function operation_about(matrix, c)
        c = Rational{Int}.(c)
        return SpaceOperation(Matrix{Int}(matrix), c - matrix * c)
    end

    function names_at(ssym, k)
        ik = findfirst(==(Rational{Int}.(k)), ssym.normal.fractional_momenta)
        return [irrep_name(ssym, irrep) for irrep in little_irreps(ssym, ik; complete=false)]
    end

    # the irrep whose name is that of the trivial irrep of the little co-group is the one in
    # which the point operations about the centre are represented by one.
    function test_trivial(ssym)
        c = symmetry_center(ssym)
        for (ik, k) in enumerate(ssym.normal.fractional_momenta)
            irreps = little_irreps(ssym, ik)
            names = [irrep_name(ssym, irrep) for irrep in irreps]
            @test allunique(names)
            trivial = findall(in(("A", "A₁", "Ag", "A₁g", "A′", "A₁′")), names)
            @test length(trivial) == 1
            irrep = irreps[first(trivial)]
            for (i, x) in zip(irrep.little_cogroup, irrep.characters)
                rep = ssym.representatives[i]
                t = rep.translation - (I - rep.matrix) * c
                @test all(isinteger, t)
                @test isapprox(x, cispi(-2 * Float64(dot(k, t))); atol=1E-8)
            end
        end
    end

    @testset "square" begin
        psym = PointSymmetryDatabase.find2d("4mm")
        for c in ([0, 0], [1//2, 1//2])
            unitcell = make_sites([1.0 0.0; 0.0 1.0], [Float64.(c)])
            lattice = make_lattice(unitcell, [4 0; 0 4])
            tsym = FiniteTranslationSymmetry(lattice)
            ssym = SpaceSymmetry(tsym, RSO[operation_about(x.matrix, c) for x in generator_elements(psym)])
            # two centres: [0, 0] and [1/2, 1/2]
            @test symmetry_center(ssym) == [0, 0]
            @test symmetry_center(embed(lattice, ssym)) == [0, 0]
            @test sort(names_at(ssym, [0, 0])) == ["A₁", "A₂", "B₁", "B₂", "E"]
            @test sort(names_at(ssym, [1//2, 1//2])) == ["A₁", "A₂", "B₁", "B₂", "E"]
            @test sort(names_at(ssym, [1//2, 0])) == ["A₁", "A₂", "B₁", "B₂"]
            @test sort(names_at(ssym, [1//4, 0])) == ["A′", "A″"]
            @test sort(names_at(ssym, [1//4, 1//4])) == ["A′", "A″"]
            @test names_at(ssym, [1//4, 1//2]) == ["A′", "A″"] || names_at(ssym, [1//4, 1//2]) == ["A″", "A′"]
            test_trivial(ssym)

            ssymbed = embed(lattice, ssym)
            for ssic in get_irrep_components(ssymbed)
                @test irrep_name(ssic) == irrep_name(ssym, ssic.irrep)
                @test irrep_name(ssic) == irrep_name(ssymbed, ssic.irrep)
            end
        end

        # same names as those of the symmorphic symmetry, when the centre is the origin
        unitcell = make_sites([1.0 0.0; 0.0 1.0], [[0.0, 0.0]])
        lattice = make_lattice(unitcell, [4 0; 0 4])
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, RSO[operation_about(x.matrix, [0, 0]) for x in generator_elements(psym)])
        symmorphic = tsym ⋊ psym
        for tsic in get_irrep_components(tsym)
            psym_little = little_symmetry(tsic, psym)
            k = tsym.fractional_momenta[tsic.irrep_index]
            names = String[]
            for psic in get_irrep_components(psym_little)
                @test irrep_name(psic) == irrep_name(psym_little, psic.irrep_index)
                @test irrep_name(SymmorphicIrrepComponent(tsic, psic)) == irrep_name(psic)
                push!(names, irrep_name(psic))
            end
            @test sort(unique(names)) == sort(names_at(ssym, k))
        end
    end

    @testset "kagome, origin at a site" begin
        unitcell = make_sites([1 -0.5; 0 0.5*sqrt(3.0)], [[0.0, 0.0], [0.0, 0.5], [0.5, 0.5]])
        psym = PointSymmetryDatabase.find2d("6mm")
        generators = RSO[operation_about(x.matrix, [1//2, 0//1]) for x in generator_elements(psym)]
        for n in (2, 3)
            ssym = SpaceSymmetry(FiniteTranslationSymmetry(make_lattice(unitcell, [n 0; 0 n])), generators)
            @test symmetry_center(ssym) == [1//2, 0]
            @test sort(names_at(ssym, [0, 0])) == ["A₁", "A₂", "B₁", "B₂", "E₁", "E₂"]
            if n == 2
                for k in ([1//2, 0], [0, 1//2], [1//2, 1//2])
                    @test sort(names_at(ssym, k)) == ["A₁", "A₂", "B₁", "B₂"]
                end
            else
                @test sort(names_at(ssym, [1//3, 1//3])) == ["A₁", "A₂", "E"]
                @test sort(names_at(ssym, [2//3, 2//3])) == ["A₁", "A₂", "E"]
                @test sort(names_at(ssym, [1//3, 0])) == ["A′", "A″"]
            end
            test_trivial(ssym)
        end
    end

    @testset "chain, inversion on a bond" begin
        unitcell = make_sites(reshape([1.0], 1, 1), [[0.0], [0.25]])
        lattice = make_lattice(unitcell, reshape([4], 1, 1))
        ssym = SpaceSymmetry(FiniteTranslationSymmetry(lattice), RSO[operation_about(reshape([-1], 1, 1), [1//8])])
        @test symmetry_center(ssym) == [1//8]
        @test sort(names_at(ssym, [0])) == ["Ag", "Au"]
        @test sort(names_at(ssym, [1//2])) == ["Ag", "Au"]
        @test names_at(ssym, [1//4]) == ["A"]
        test_trivial(ssym)
    end

    @testset "cubic" begin
        unitcell = make_sites([1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], [[0.0, 0.0, 0.0]])
        psym = PointSymmetryDatabase.find3d("m-3m")
        lattice = make_lattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
        ssym = SpaceSymmetry(
            FiniteTranslationSymmetry(lattice),
            RSO[operation_about(x.matrix, [0, 0, 0]) for x in generator_elements(psym)],
        )
        Oh = ["A₁g", "A₁u", "A₂g", "A₂u", "Eg", "Eu", "T₁g", "T₁u", "T₂g", "T₂u"]
        D4h = ["A₁g", "A₁u", "A₂g", "A₂u", "B₁g", "B₁u", "B₂g", "B₂u", "Eg", "Eu"]
        @test sort(names_at(ssym, [0, 0, 0])) == Oh
        @test sort(names_at(ssym, [1//2, 1//2, 1//2])) == Oh
        @test sort(names_at(ssym, [1//2, 0, 0])) == D4h
        @test sort(names_at(ssym, [1//2, 1//2, 0])) == D4h
        test_trivial(ssym)
    end

    @testset "nonsymmorphic" begin
        # Shastry-Sutherland lattice, p4gm
        x = 0.2
        unitcell = make_sites([1.0 0.0; 0.0 1.0], [[x, x + 0.5], [1 - x, 0.5 - x], [0.5 - x, x], [x + 0.5, 1 - x]])
        generators = RSO[SpaceOperation([0 -1; 1 0], [0//1, 0//1]), SpaceOperation([-1 0; 0 1], [1//2, 1//2])]
        ssym = SpaceSymmetry(FiniteTranslationSymmetry(make_lattice(unitcell, [2 0; 0 2])), generators)
        @test isnothing(symmetry_center(ssym))
        @test sort(names_at(ssym, [0, 0])) == ["A₁", "A₂", "B₁", "B₂", "E"]
        @test names_at(ssym, [1//2, 0]) == ["#1"]
        @test names_at(ssym, [1//2, 1//2]) == ["#1", "#2", "#3", "#4", "#5"]

        # p2mg
        unitcell = make_sites([1.0 0.0; 0.0 1.3], [[0.1, 0.2], [0.9, 0.8], [0.4, 0.2], [0.6, 0.8]])
        generators = RSO[SpaceOperation([1 0; 0 -1], [1//2, 0//1]), SpaceOperation([-1 0; 0 -1], [0//1, 0//1])]
        ssym = SpaceSymmetry(FiniteTranslationSymmetry(make_lattice(unitcell, [2 0; 0 2])), generators)
        @test isnothing(symmetry_center(ssym))
        @test sort(names_at(ssym, [0, 0])) == ["A₁", "A₂", "B₁", "B₂"]
        @test sort(names_at(ssym, [0, 1//2])) == ["A₁", "A₂", "B₁", "B₂"]
        @test names_at(ssym, [1//2, 0]) == ["#1"]
    end

    @testset "symmetry centers" begin
        centers = LatticeTools._symmetry_centers
        @test centers([[-1 0; 0 -1]], [[0//1, 0//1]]) == [[0, 0], [0, 1//2], [1//2, 0], [1//2, 1//2]]
        @test centers([[0 -1; 1 0]], [[0//1, 0//1]]) == [[0, 0], [1//2, 1//2]]
        @test centers([[0 -1; 1 0]], [[1//1, 0//1]]) == [[0, 0], [1//2, 1//2]]
        @test centers([[0 -1; 1 0]], [[1//2, 0//1]]) == [[1//4, 1//4], [3//4, 3//4]]
        @test centers([[0 -1; 1 -1]], [[0//1, 0//1]]) == [[0, 0], [1//3, 2//3], [2//3, 1//3]]
        @test centers([[1 0; 0 -1]], [[0//1, 1//2]]) == [[0, 1//4], [0, 3//4]]
        @test centers([[1 0; 0 -1]], [[1//2, 0//1]]) == []
        @test centers([[-1 0; 0 -1], [1 0; 0 -1]], [[0//1, 0//1], [1//2, 0//1]]) == []
        @test centers([hcat(-1)], [[1//4]]) == [[1//8], [5//8]]
    end
end
