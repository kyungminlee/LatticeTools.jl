using Test
using LatticeTools
using LinearAlgebra

@testset "space group setting" begin
    candidates2 = LatticeTools._unimodular_candidates(2, 1)
    @test first(candidates2)[1] == [1 0; 0 1]
    @test all(abs(round(Int, det(p))) == 1 && p * q == [1 0; 0 1] for (p, q) in candidates2)
    @test allunique(first.(candidates2))
    # determinant +1 first
    dets = [round(Int, det(p)) for (p, _) in candidates2]
    @test issorted(dets; rev=true)
    @test Set(dets) == Set([1, -1])
    candidates3 = LatticeTools._unimodular_candidates(3, 1; proper=true)
    @test first(candidates3)[1] == Matrix{Int}(I, 3, 3)
    @test all(round(Int, det(p)) == 1 for (p, _) in candidates3)

    # p2mg in its standard setting
    standard_matrices = [[1 0; 0 1], [-1 0; 0 -1], [-1 0; 0 1], [1 0; 0 -1]]
    standard_translations = [[0//1, 0//1], [0//1, 0//1], [1//2, 0//1], [1//2, 0//1]]
    @testset "transformation $p, $c" for (p, c) in [
        ([1 0; 0 1], [0//1, 0//1]),
        ([0 1; 1 0], [0//1, 0//1]),
        ([1 0; 0 1], [1//4, 1//3]),
        ([0 -1; 1 0], [1//4, 1//8]),
    ]
        pinv = Matrix{Int}(inv(Rational{Int}.(p)))
        matrices = [p * m * pinv for m in standard_matrices]
        translations = [
            mod.(p * t + (I - p * m * pinv) * c, 1)
            for (m, t) in zip(standard_matrices, standard_translations)
        ]
        conjugators = LatticeTools._point_group_conjugators(matrices, standard_matrices, candidates2)
        @test !isempty(conjugators)
        found = LatticeTools._find_space_group_setting(
            matrices, translations, standard_matrices, standard_translations, conjugators,
        )
        @test !isnothing(found)
        (p2, c2) = found
        p2inv = Matrix{Int}(inv(Rational{Int}.(p2)))
        @test all(0 .<= c2 .< 1)
        # the transformation found reproduces the group
        for (m, t) in zip(standard_matrices, standard_translations)
            m2 = p2 * m * p2inv
            i = findfirst(==(m2), matrices)
            @test !isnothing(i)
            @test all(isinteger, p2 * t + (I - m2) * c2 - translations[i])
        end
    end

    # p2mm and p2gg have the same point group, and are not p2mg
    for other in (
        [[0//1, 0//1], [0//1, 0//1], [0//1, 0//1], [0//1, 0//1]],
        [[0//1, 0//1], [0//1, 0//1], [1//2, 1//2], [1//2, 1//2]],
    )
        conjugators = LatticeTools._point_group_conjugators(standard_matrices, standard_matrices, candidates2)
        @test isnothing(LatticeTools._find_space_group_setting(
            standard_matrices, other, standard_matrices, standard_translations, conjugators,
        ))
    end
    # different point groups
    @test isempty(LatticeTools._point_group_conjugators(
        [[1 0; 0 1], [0 -1; 1 0], [-1 0; 0 -1], [0 1; -1 0]], standard_matrices, candidates2,
    ))
end


@testset "space group database (Crystalline)" begin
    crystalline_loaded = try
        @eval import Crystalline
        true
    catch
        false
    end

    function make_symmetry(latticevectors, shape, generators)
        d = size(latticevectors, 1)
        unitcell = makeunitcell(latticevectors; SiteType=String)
        addsite!(unitcell, "A", FractCoord(zeros(Int, d), zeros(d)))
        lattice = makelattice(unitcell, shape)
        return SpaceSymmetry(FiniteTranslationSymmetry(lattice), generators)
    end

    cdml_names_at(ssym, k) = [
        irrep_name(ssym, irrep; notation=:cdml)
        for irrep in little_irreps(ssym, findfirst(==(Rational{Int}.(k)), ssym.normal.fractional_momenta))
    ]

    # every irrep gets a label of the tables, different irreps different labels,
    # and the letters of the labels are the same within a momentum
    function test_labels(ssym)
        for ik in eachindex(ssym.normal.fractional_momenta)
            irreps = little_irreps(ssym, ik)
            names = [irrep_name(ssym, irrep; notation=:cdml) for irrep in irreps]
            @test allunique(names)
            @test all(name -> isletter(first(name)) && isuppercase(first(name)), names)
            @test !any(startswith("#"), names)
            @test length(unique(filter(isletter, name) for name in names)) == 1
        end
        @test star_consistent(ssym)
    end

    # the irrep at the momentum g k, conjugate by g to an irrep at k, has the same label
    function star_consistent(ssym)
        momenta = ssym.normal.fractional_momenta
        reps = ssym.representatives
        for (ik, k) in enumerate(momenta), x in little_irreps(ssym, ik)
            name = irrep_name(ssym, x; notation=:cdml)
            for g in reps
                m = Rational{Int}.(g.matrix)
                k2 = mod.(transpose(inv(m)) * k, 1)
                ys = little_irreps(ssym, findfirst(==(k2), momenta))
                cogroup = first(ys).little_cogroup
                characters = zeros(ComplexF64, length(cogroup))
                for (j, i) in enumerate(x.little_cogroup)
                    # g r g⁻¹ = {E|R} r′
                    w = m * reps[i].matrix * inv(m)
                    t = m * reps[i].translation + g.translation - w * g.translation
                    l = findfirst(i2 -> reps[i2].matrix == w, cogroup)
                    R = t - reps[cogroup[l]].translation
                    characters[l] = x.characters[j] / cis(-2π * dot(k2, R))
                end
                y = only(y for y in ys if isapprox(y.characters, characters; atol=1e-8))
                irrep_name(ssym, y; notation=:cdml) == name || return false
            end
        end
        return true
    end

    square = [1.0 0.0; 0.0 1.0]
    hexagonal = [1.0 -0.5; 0.0 sqrt(3)/2]
    cubic = Matrix{Float64}(I, 3, 3)

    if !crystalline_loaded
        @info "Crystalline.jl is not available. Skipping the tests of the space group database"
    else
        @testset "errors" begin
            ssym = make_symmetry(square, [2 0; 0 2], [PointOperation([0 -1; 1 0])])
            irrep = first(little_irreps(ssym, 1))
            @test_throws ArgumentError irrep_name(ssym, irrep; notation=:unknown)
            @test irrep_name(ssym, irrep; notation=:mulliken) == irrep_name(ssym, irrep)
        end

        @testset "chain" begin
            ssym = make_symmetry(fill(1.0, 1, 1), fill(4, 1, 1), [PointOperation(hcat([-1]))])
            id = identify_space_group(ssym)
            @test id.number == 2
            @test id.symbol == "p1m"
            # the labels of the line groups depend on the version of Crystalline
            @test cdml_names_at(ssym, [0]) in (["Γ₁⁺", "Γ₁⁻"], ["Γ₁", "Γ₂"])
            @test cdml_names_at(ssym, [1//2]) in (["X₁⁺", "X₁⁻"], ["X₁", "X₂"])
            @test cdml_names_at(ssym, [1//4]) == ["Ω₁"]
            test_labels(ssym)
            ssym = make_symmetry(fill(1.0, 1, 1), fill(4, 1, 1), SpaceOperation{Int, Rational{Int}}[])
            @test identify_space_group(ssym).number == 1
        end

        @testset "p4mm" begin
            ssym = make_symmetry(square, [4 0; 0 4], [PointOperation([0 -1; 1 0]), PointOperation([1 0; 0 -1])])
            id = identify_space_group(ssym)
            @test (id.number, id.symbol) == (11, "p4mm")
            @test id.transformation == [1 0; 0 1]
            @test id.origin == [0, 0]
            unitcell = makeunitcell(square; SiteType=String)
            addsite!(unitcell, "A", FractCoord([0, 0], [0.1, 0.2]))
            addsite!(unitcell, "B", FractCoord([0, 0], [0.9, 0.8]))
            addsite!(unitcell, "C", FractCoord([0, 0], [0.8, 0.1]))
            addsite!(unitcell, "D", FractCoord([0, 0], [0.2, 0.9]))
            addsite!(unitcell, "E", FractCoord([0, 0], [0.9, 0.2]))
            addsite!(unitcell, "F", FractCoord([0, 0], [0.1, 0.8]))
            addsite!(unitcell, "G", FractCoord([0, 0], [0.2, 0.1]))
            addsite!(unitcell, "H", FractCoord([0, 0], [0.8, 0.9]))
            ssymbed = embed(makelattice(unitcell, [4 0; 0 4]), ssym)
            @test identify_space_group(ssymbed) == id
            component = first(get_irrep_components(ssymbed))
            @test irrep_name(component; notation=:cdml) == "Γ₁"
            # Γ₁, Γ₂, Γ₃, Γ₄, Γ₅ of the tables are A₁, B₁, B₂, A₂, E
            for k in ([0, 0], [1//2, 1//2])
                irreps = little_irreps(ssym, findfirst(==(Rational{Int}.(k)), ssym.normal.fractional_momenta))
                letter = k == [0, 0] ? "Γ" : "M"
                expected = Dict("A₁" => "₁", "B₁" => "₂", "B₂" => "₃", "A₂" => "₄", "E" => "₅")
                for irrep in irreps
                    @test irrep_name(ssym, irrep; notation=:cdml) == letter * expected[irrep_name(ssym, irrep)]
                end
            end
            @test sort(cdml_names_at(ssym, [1//2, 0])) == ["X₁", "X₂", "X₃", "X₄"]
            @test sort(cdml_names_at(ssym, [1//4, 0])) == ["Δ₁", "Δ₂"]
            @test sort(cdml_names_at(ssym, [1//4, 1//4])) == ["Σ₁", "Σ₂"]
            @test sort(cdml_names_at(ssym, [1//2, 1//4])) == ["Y₁", "Y₂"]
            test_labels(ssym)
        end

        @testset "p4gm" begin
            # Shastry-Sutherland lattice
            ssym = make_symmetry(
                square, [4 0; 0 4],
                [PointOperation([0 -1; 1 0]), SpaceOperation([-1 0; 0 1], [1//2, 1//2])],
            )
            id = identify_space_group(ssym)
            @test (id.number, id.symbol) == (12, "p4gm")
            @test !issymmorphic(ssym)
            @test cdml_names_at(ssym, [1//2, 0]) == ["X₁"]
            @test sort(cdml_names_at(ssym, [1//2, 1//2])) == ["M₁", "M₂", "M₃", "M₄", "M₅"]
            @test sort(cdml_names_at(ssym, [1//2, 1//4])) == ["Y₁", "Y₂"]
            test_labels(ssym)
            # dimensions of the irreps at M: four of dimension one, one of dimension two
            irreps = little_irreps(ssym, findfirst(==([1//2, 1//2]), ssym.normal.fractional_momenta))
            dims = Dict(irrep_name(ssym, x; notation=:cdml) => irrep_dimension(x) for x in irreps)
            @test dims["M₅"] == 2
            @test all(dims[n] == 1 for n in ("M₁", "M₂", "M₃", "M₄"))
        end

        @testset "plane groups, other settings" begin
            # p2mg with the glide along the second axis, and a shifted origin
            ssym = make_symmetry(
                square, [4 0; 0 4],
                [SpaceOperation([-1 0; 0 -1], [1//2, 0//1]), SpaceOperation([1 0; 0 -1], [0//1, 1//2])],
            )
            id = identify_space_group(ssym)
            @test (id.number, id.symbol) == (7, "p2mg")
            @test abs(det(id.transformation)) == 1
            test_labels(ssym)
            # the transformation maps the operations of the tables to ours
            q = id.transformation
            for op in Crystalline.spacegroup(7, Val(2))
                w = Rational{Int}.(round.(Int, Crystalline.rotation(op)))
                t = rationalize.(Int, Crystalline.translation(op); tol=1E-8)
                m = q * w * inv(q)
                i = findfirst(rep -> rep.matrix == m, ssym.representatives)
                @test !isnothing(i)
                @test all(isinteger, q * t + (I - m) * id.origin - ssym.representatives[i].translation)
            end

            # c2mm: primitive rhombic cell
            ssym = make_symmetry(
                [1.0 1.0; 0.6 -0.6], [4 0; 0 4],
                [PointOperation([0 1; 1 0]), PointOperation([-1 0; 0 -1])],
            )
            id = identify_space_group(ssym)
            @test (id.number, id.symbol) == (9, "c2mm")
            @test abs(det(id.transformation)) == 2       # from the centred cell to the primitive one
            test_labels(ssym)
        end

        @testset "hexagonal" begin
            # kagome and honeycomb lattices: p6mm, 120° basis
            c6 = PointOperation([1 -1; 1 0])
            mirror = PointOperation([0 1; 1 0])
            for shape in ([3 0; 0 3], [2 0; 0 2], [6 0; 0 6])
                ssym = make_symmetry(hexagonal, shape, [c6, mirror])
                id = identify_space_group(ssym)
                @test (id.number, id.symbol) == (17, "p6mm")
                @test sort(cdml_names_at(ssym, [0, 0])) == ["Γ₁", "Γ₂", "Γ₃", "Γ₄", "Γ₅", "Γ₆"]
                test_labels(ssym)
            end
            ssym = make_symmetry(hexagonal, [6 0; 0 6], [c6, mirror])
            @test sort(cdml_names_at(ssym, [1//3, 1//3])) == ["K₁", "K₂", "K₃"]
            @test sort(cdml_names_at(ssym, [2//3, 2//3])) == ["K₁", "K₂", "K₃"]
            @test sort(cdml_names_at(ssym, [1//2, 0])) == ["M₁", "M₂", "M₃", "M₄"]
            # two-dimensional irreps
            irreps = little_irreps(ssym, findfirst(==([1//3, 1//3]), ssym.normal.fractional_momenta))
            @test only(irrep_dimension(x) for x in irreps if irrep_name(ssym, x; notation=:cdml) == "K₃") == 2

            # p3: K and KA are different momenta
            ssym = make_symmetry(hexagonal, [3 0; 0 3], [PointOperation([0 -1; 1 -1])])
            @test identify_space_group(ssym).number == 13
            a = Set(filter(isletter, n) for n in cdml_names_at(ssym, [1//3, 1//3]))
            b = Set(filter(isletter, n) for n in cdml_names_at(ssym, [2//3, 2//3]))
            @test union(a, b) == Set(["K", "KA"])
            test_labels(ssym)

            # p3m1 and p31m
            ssym = make_symmetry(hexagonal, [3 0; 0 3], [PointOperation([0 -1; 1 -1]), PointOperation([0 -1; -1 0])])
            @test identify_space_group(ssym).symbol == "p3m1"
            test_labels(ssym)
            ssym = make_symmetry(hexagonal, [3 0; 0 3], [PointOperation([0 -1; 1 -1]), PointOperation([0 1; 1 0])])
            @test identify_space_group(ssym).symbol == "p31m"
            test_labels(ssym)
        end

        @testset "three dimensions" begin
            shape = [2 0 0; 0 2 0; 0 0 2]
            c4 = [0 -1 0; 1 0 0; 0 0 1]
            # simple cubic, Pm-3m
            ssym = make_symmetry(cubic, shape, [
                PointOperation(c4), PointOperation([0 0 1; 1 0 0; 0 1 0]), PointOperation([-1 0 0; 0 -1 0; 0 0 -1]),
            ])
            id = identify_space_group(ssym)
            @test (id.number, id.symbol) == (221, "Pm-3m")
            @test group_order(ssym) == 48 * 8
            @test sort(cdml_names_at(ssym, [0, 0, 0])) == sort([
                "Γ₁⁺", "Γ₂⁺", "Γ₃⁺", "Γ₄⁺", "Γ₅⁺", "Γ₁⁻", "Γ₂⁻", "Γ₃⁻", "Γ₄⁻", "Γ₅⁻",
            ])
            @test Set(filter(isletter, n) for n in cdml_names_at(ssym, [1//2, 1//2, 1//2])) == Set(["R"])
            @test Set(filter(isletter, n) for n in cdml_names_at(ssym, [1//2, 1//2, 0])) == Set(["M"])
            @test Set(filter(isletter, n) for n in cdml_names_at(ssym, [0, 0, 1//2])) == Set(["X"])
            test_labels(ssym)

            # the screw axes 4₁ and 4₃ are distinguished (right-handed basis)
            for (shift, number, symbol) in ((1//4, 76, "P4₁"), (3//4, 78, "P4₃"), (1//2, 77, "P4₂"))
                ssym = make_symmetry(cubic, [2 0 0; 0 2 0; 0 0 4], [SpaceOperation(c4, [0, 0, shift])])
                id = identify_space_group(ssym)
                @test (id.number, id.symbol) == (number, symbol)
                test_labels(ssym)
            end

            # the parameter of a line is in (-1/2, 1/2]: the labels on the screw axis of P4₁ are
            # continuous through Γ, and are permuted across the zone boundary
            ssym = make_symmetry(cubic, [1 0 0; 0 1 0; 0 0 8], [SpaceOperation(c4, [0, 0, 1//4])])
            function screw_labels(k)
                irreps = little_irreps(ssym, findfirst(==(k), ssym.normal.fractional_momenta))
                # the representative is {4|0,0,1/4}
                j = findfirst(i -> ssym.representatives[i].matrix == c4, first(irreps).little_cogroup)
                return Dict(
                    round(Int, angle(x.characters[j] / cis(-2π * k[3] / 4)) / (π / 2)) => irrep_name(ssym, x; notation=:cdml)
                    for x in irreps
                )
            end
            inside = screw_labels([0, 0, 1//8])
            @test Set(values(inside)) == Set(["Λ₁", "Λ₂", "Λ₃", "Λ₄"])
            @test screw_labels([0, 0, 1//4]) == inside
            @test screw_labels([0, 0, 3//8]) == inside
            for k in ([0, 0, 5//8], [0, 0, 3//4], [0, 0, 7//8])
                outside = screw_labels(k)
                @test all(outside[mod(n + 1, -1:2)] == inside[n] for n in -1:2)
            end
            test_labels(ssym)

            # diamond, Fd-3m, with the primitive lattice vectors of the fcc lattice.
            fcc = [0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0]
            inverse = inv(Rational{Int}.([0 1 1; 1 0 1; 1 1 0] .// 2))
            primitive(w, t) = SpaceOperation(
                Matrix{Int}(inverse * w * [0 1 1; 1 0 1; 1 1 0] .// 2), inverse * Rational{Int}.(t),
            )
            ssym = make_symmetry(fcc, shape, [
                primitive([0 -1 0; 1 0 0; 0 0 1], [1//4, 1//4, 1//4]),      # fourfold screw
                primitive([0 0 1; 1 0 0; 0 1 0], [0, 0, 0]),
                primitive([-1 0 0; 0 -1 0; 0 0 -1], [1//4, 1//4, 1//4]),    # inversion about the bond centre
            ])
            @test !issymmorphic(ssym)
            id = identify_space_group(ssym)
            @test (id.number, id.symbol) == (227, "Fd-3m")
            @test abs(det(id.transformation)) == 4
            test_labels(ssym)
            @test Set(filter(isletter, n) for n in cdml_names_at(ssym, [1//2, 1//2, 0])) == Set(["X"])
            @test Set(filter(isletter, n) for n in cdml_names_at(ssym, [1//2, 0, 0])) == Set(["L"])
        end

        @testset "from number or symbol" begin
            # every space group is identified as itself
            @testset "dimension $d" for (d, count) in [(1, 2), (2, 17), (3, 230)]
                tsym = FiniteTranslationSymmetry(Matrix{Int}(2I, d, d))
                for number in 1:count
                    ops = space_group_operations(number, d)
                    @test ops isa Vector{SpaceOperation{Int, Rational{Int}}}
                    ssym = SpaceSymmetry(tsym, number)
                    @test length(representatives(ssym)) == length(ops)
                    @test Set(representatives(ssym)) == Set(ops)
                    id = identify_space_group(ssym)
                    @test id.number == number
                    @test space_group_number(id.symbol, d) == number
                    @test SpaceSymmetry(tsym, id.symbol) == ssym
                    basis = space_group_primitive_basis(number, d)
                    @test (basis == I) == (lowercase(first(id.symbol)) == 'p')
                end
            end

            @test space_group_number("P2₁3", 3) == 198
            @test space_group_number("P 2_1 3", 3) == 198
            @test space_group_number("p213", 3) == 198
            @test space_group_number("P23", 3) == 195
            @test space_group_number("p4gm", 2) == 12
            @test space_group_number("Fd-3m", 3) == 227
            @test space_group_operations("p4gm", 2) == space_group_operations(12, 2)
            @test space_group_primitive_basis("Fd-3m", 3) == [0 1 1; 1 0 1; 1 1 0] .// 2
            @test space_group_primitive_basis("c2mm", 2) == space_group_primitive_basis(9, 2)
            @test abs(det(space_group_primitive_basis(9, 2))) == 1 // 2

            # nonsymmorphic groups keep their fractional translations
            tsym = FiniteTranslationSymmetry([2 0; 0 2])
            @test issymmorphic(SpaceSymmetry(tsym, "p4mm"))
            @test !issymmorphic(SpaceSymmetry(tsym, "p4gm"))
            @test isnothing(symmetry_center(SpaceSymmetry(tsym, "p4gm")))

            @test_throws ArgumentError space_group_operations(0, 3)
            @test_throws ArgumentError space_group_operations(231, 3)
            @test_throws ArgumentError space_group_operations(18, 2)
            @test_throws ArgumentError space_group_operations(1, 4)
            @test_throws ArgumentError space_group_primitive_basis(3, 1)
            @test_throws ArgumentError space_group_number("P4gm", 3)
            @test_throws ArgumentError space_group_number("P1", 4)
            # the supercell should be compatible with the point operations
            @test_throws ArgumentError SpaceSymmetry(FiniteTranslationSymmetry([2 0; 0 3]), "p4mm")
        end

        @testset "irreps which are not monomial" begin
            # the irreps at R which are not induced from a subgroup get their labels as well
            tsym = FiniteTranslationSymmetry([2 0 0; 0 2 0; 0 0 2])
            ik = findfirst(==([1//2, 1//2, 1//2]), tsym.fractional_momenta)
            for (number, labels) in [
                (198, ["R₁", "R₂", "R₃"]),
                (205, ["R₁⁺", "R₁⁻", "R₂⁺", "R₂⁻", "R₃⁺", "R₃⁻"]),
                (212, ["R₁", "R₂", "R₃"]),
                (213, ["R₁", "R₂", "R₃"]),
            ]
                ssym = SpaceSymmetry(tsym, number)
                irreps = little_irreps(ssym, ik)
                names = [irrep_name(ssym, irrep; notation=:cdml) for irrep in irreps]
                @test sort(names) == labels
                @test count(!ismonomial, irreps) == (number == 205 ? 6 : number == 198 ? 3 : 2)
                @test sum(abs2, irrep_dimension.(irreps)) == length(irreps[1].little_cogroup)
                @test all(ismonomial(irrep) for jk in eachindex(tsym.fractional_momenta) if jk != ik for irrep in little_irreps(ssym, jk))
            end
        end
    end
end
