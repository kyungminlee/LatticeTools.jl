using Test
using LatticeTools


@testset "symmorphic" begin
    tsym = FiniteTranslationSymmetry([4 0; 0 4])
    psym = project(PointSymmetryDatabase.find("4mm"), [1 0 0; 0 1 0])
    @test_throws ArgumentError SymmorphicSymmetry(FiniteTranslationSymmetry([4 0; 0 3]), psym)
    @test_throws ArgumentError SymmorphicSymmetry(psym, tsym)
    ssym = SymmorphicSymmetry(tsym, psym)

    @test eltype(ssym) == SpaceOperation{Int, Int}
    @test valtype(ssym) == SpaceOperation{Int, Int}
    @test element(ssym, 2) == TranslationOperation([1, 0])  # equality between different types
    let els = elements(ssym)
        @test length(els) == 4 * 4 * group_order(psym)
        @test typeof(first(els)) == SpaceOperation{Int, Int}
    end

    @test element_name(ssym, 2) == "{ 1 | [1, 0] }"
    let els = element_names(ssym)
        @test length(els) == 4 * 4 * group_order(psym)
        @test typeof(first(els)) <: AbstractString
    end

    # Elements are x*y (x: point, y: translation), stored in the Seitz form {M|t}
    # with t wrapped into the supercell, and named "{ point | translation }".
    let product = symmetry_product(ssym)
        @test size(elements(ssym)) == (group_order(tsym), group_order(psym))
        @test all(
            let z = element(ssym, i, j)
                (
                    z.matrix == x.matrix
                    && z.translation == tsym.hypercube.wrap(x.matrix * y.displacement)[2]
                    && z.translation == tsym.hypercube.wrap(z.translation)[2]
                    && product(SpaceOperation(x), SpaceOperation(y)) == z
                    && product(z, element(ssym, 1)) == z
                    && hash(product(SpaceOperation(x), SpaceOperation(y))) == hash(z)
                    && product(SpaceOperation(x), SpaceOperation(y)).translation == z.translation
                )
            end
            for (i, y) in enumerate(elements(tsym)), (j, x) in enumerate(elements(psym))
        )
        @test all(
            let z = element(ssym, i, j)
                k = findfirst(isequal(TranslationOperation(z.translation)), elements(tsym))
                element_name(ssym, i, j) == "{ $(element_name(psym, j)) | $(element_name(tsym, k)) }"
            end
            for i in 1:group_order(tsym), j in 1:group_order(psym)
        )
        @test allunique(element_names(ssym))
        # a point operation that moves the translation [1, 0]
        let j = findfirst(x -> x.matrix == [0 -1; 1 0], elements(psym))
            @test element(ssym, 2, j) == SpaceOperation([0 -1; 1 0], [0, 1])
            @test element(ssym, 2, j)([1, 2]) == [-2, 1] + [0, 1]
            @test element_name(ssym, 2, j) == "{ $(element_name(psym, j)) | [0, 1] }"
        end
    end

    els = elements(ssym)
    let product = symmetry_product(ssym)
        @test all(
            let
                z1 = product(x, y)
                z2 = x * y
                z3 = SpaceOperation(z2.matrix, tsym.hypercube.wrap(z2.translation)[2])
                z1 == z3
            end for x in els, y in els
        )
    end
    element_lookup = Dict(x => i for (i, x) in enumerate(elements(ssym)))

    @test group_order(ssym) == group_order(psym) * group_order(tsym)

    let
        mtab = zeros(Int, group_order(ssym), group_order(ssym))
        let product = symmetry_product(ssym)
            for (i, xi) in enumerate(els), (j, xj) in enumerate(els)
                xk = product(xi, xj)
                k = element_lookup[xk]
                mtab[i, j] = k
            end
        end
        G = group(ssym)
        @test G.multiplication_table == mtab
        @test group_multiplication_table(ssym) == mtab
    end

    gen_inds = generator_indices(ssym)
    gen_els = generator_elements(ssym)
    @test length(gen_inds) == length(generator_indices(tsym)) + length(generator_indices(psym))
    @test length(gen_els) == length(generator_indices(tsym)) + length(generator_indices(psym))

    # get_irrep_components(ssym)

    @testset "embedding" begin
        unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(unitcell, "A", FractCoord([0, 0], [0.5, 0.0]))
        addsite!(unitcell, "B", FractCoord([0, 0], [0.0, 0.5]))
        lattice = make_lattice(unitcell, [4 0; 0 4])
        tsymbed = embed(lattice, tsym)
        psymbed = embed(lattice, psym)

        ssym = SymmorphicSymmetry(tsym, psym)

        ssymbed1 = embed(lattice, ssym)
        ssymbed2 = SymmorphicSymmetryEmbedding(tsymbed, psymbed)
        ssymbed4 = SymmorphicSymmetryEmbedding(tsymbed, psymbed)
        @test_throws ArgumentError SymmorphicSymmetryEmbedding(psymbed, tsymbed)
        @test_throws ArgumentError SymmorphicSymmetryEmbedding(make_lattice(unitcell, [4 0; 0 3]), ssym)

        let lattice2 = make_lattice(unitcell, [4 0; 0 3])
            tsymbed2 = translation_symmetry_embedding(lattice2)
            @test_throws ArgumentError SymmorphicSymmetryEmbedding(tsymbed2, psymbed)
        end

        @test typeof(ssymbed1) == typeof(ssymbed2)
        @test eltype(ssymbed1) == SitePermutation
        @test eltype(ssymbed2) == SitePermutation
        @test valtype(ssymbed1) == SitePermutation
        @test valtype(ssymbed2) == SitePermutation

        @test ssymbed1 == ssymbed2 == ssymbed4

        @test ssymbed1.lattice == lattice
        @test ssymbed1.normal.symmetry == tsymbed.symmetry
        @test ssymbed1.rest.symmetry == psymbed.symmetry

        @test ssymbed2.lattice == lattice
        @test ssymbed2.normal.symmetry == tsymbed.symmetry
        @test ssymbed2.rest.symmetry == psymbed.symmetry

        tsic1 = first(get_irrep_components(tsymbed))
        psic1 = first(get_irrep_components(psymbed))
        SymmorphicIrrepComponent(tsic1, psic1)

        let lattice2 = make_lattice(unitcell, [4 0; 0 3])
            tsymbed2 = translation_symmetry_embedding(lattice2)
            tsic2 = first(get_irrep_components(tsymbed2))
            @test_throws ArgumentError SymmorphicIrrepComponent(tsic2, psic1)
        end

        count = 0
        for tsic in get_irrep_components(tsymbed)
            psymbed_little = little_symmetry(tsic, psymbed)
            for psic in get_irrep_components(psymbed_little)
                count += 1
            end
        end
        @test count == length(collect(get_irrep_components(ssymbed1)))
        @test all(isa(ssic.normal, IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}})
                      for ssic in get_irrep_components(ssymbed1))
    end
    @testset "fractional_momentum" begin
        unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(unitcell, "A", FractCoord([0, 0], [0.5, 0.0]))
        addsite!(unitcell, "B", FractCoord([0, 0], [0.0, 0.5]))
        lattice = make_lattice(unitcell, [4 0; 0 4])
        tsymbed = embed(lattice, tsym)
        psymbed = embed(lattice, psym)
        ssymbed = SymmorphicSymmetryEmbedding(tsymbed, psymbed)

        tsym = symmetry(tsymbed)
        psym = symmetry(psymbed)
        ssym = SymmorphicSymmetry(tsym, psym)

        kf = tsym.fractional_momenta
        @test all(
            let tidx = tsic.irrep_index
                kf[tidx] ==
                fractional_momentum(tsym, tidx) ==
                fractional_momentum(ssym, tidx) ==
                fractional_momentum(tsymbed, tidx) ==
                fractional_momentum(ssymbed, tidx)
            end
            for tsic in get_irrep_components(tsymbed)
        )
    end
end


@testset "show" begin
    unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
    addsite!(unitcell, "A", FractCoord([0, 0], [0.0, 0.0]))
    lattice = makelattice(unitcell, [3 0; 0 3])
    tsym = FiniteTranslationSymmetry(lattice)
    psym = project(PointSymmetryDatabase.find("4mm"), [1 0 0; 0 1 0])
    ssym = SymmorphicSymmetry(tsym, psym)
    tsymbed = embed(lattice, tsym)
    psymbed = embed(lattice, psym)
    ssymbed = embed(lattice, ssym)

    @test repr(unitcell) == "UnitCell(2D, 1 sites, 0 orbitals)"
    @test repr(lattice) == "Lattice(1 sites/cell, shape [3 0; 0 3], 9 sites)"
    @test repr(lattice.hypercube) == "Hypercube(shape [3 0; 0 3])"
    @test repr(tsym) == "FiniteTranslationSymmetry(shape [3 0; 0 3], order 9)"
    @test repr(psym) == "PointSymmetry(4mm, order 8)"
    @test startswith(repr(ssym), "SymmorphicSymmetry(order 72: ")

    objects = Any[
        unitcell, lattice, lattice.hypercube, tsym, psym, ssym, tsymbed, psymbed, ssymbed,
        first(get_irrep_components(tsym)), first(get_irrep_components(psym)),
        first(get_irrep_components(ssym)),
        first(get_irrep_components(tsymbed)), first(get_irrep_components(psymbed)),
        first(get_irrep_components(ssymbed)),
        # larger objects must not print their contents
        FiniteTranslationSymmetry([12 0; 0 12]),
        makelattice(unitcell, [12 0; 0 12]),
        first(get_irrep_components(SymmorphicSymmetry(FiniteTranslationSymmetry([12 0; 0 12]), psym))),
    ]
    for object in objects
        for text in [repr(object), sprint(show, MIME("text/plain"), object)]
            @test length(text) < 200
            @test startswith(text, string(nameof(typeof(object))) * "(")
            @test endswith(text, ")")
            @test !occursin('\n', text)
        end
    end
end
