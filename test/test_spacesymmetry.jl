using Test
using LatticeTools
using LinearAlgebra

# ---------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------

# point operation `matrix` about the centre `c`, followed by `t`
function operation_about(matrix::AbstractMatrix{<:Integer}, c::AbstractVector, t::AbstractVector=zeros(Int, length(c)))
    c = Rational{Int}.(c)
    return SpaceOperation(Matrix{Int}(matrix), c - matrix * c + Rational{Int}.(t))
end

# for each matrix, the first translation among the candidates which maps the unit cell
# onto itself
function find_space_operations(unitcell, matrices, translations)
    out = SpaceOperation{Int, Rational{Int}}[]
    for m in matrices
        for t in translations
            op = SpaceOperation(Matrix{Int}(m), Rational{Int}.(t))
            if !isnothing(findsitemap(unitcell, op))
                push!(out, op)
                break
            end
        end
    end
    return out
end

function make_sites(latticevectors, sites)
    unitcell = makeunitcell(latticevectors; SiteType=String)
    for (i, fc) in enumerate(sites)
        addsite!(unitcell, "S$i", FractCoord(fc))
    end
    return unitcell
end

function site_projector(sic, n::Integer)
    iterator = collect(get_irrep_iterator(sic))
    P = zeros(ComplexF64, n, n)
    for (op, amplitude) in iterator, i in 1:n
        P[op(i), i] += conj(amplitude)
    end
    return P ./ sum(abs2(amplitude) for (_, amplitude) in iterator)
end

# deterministic sample of pairs of indices
function sample_pairs(n::Integer, maxcount::Integer=3000)
    n^2 <= maxcount && return [(a, b) for a in 1:n for b in 1:n]
    return [(mod1(7 * i + 1, n), mod1(13 * i * i + 5 * i + 3, n)) for i in 1:maxcount]
end

"""
Check group structure, embedding, and little group irreps of `ssym` on `lattice`.
Return the dimensions of the irreps for each momentum.
"""
function check_space_symmetry(lattice, ssym::SpaceSymmetry)
    tsym = ssym.normal
    n = numsites(lattice.supercell)
    nrep = length(representatives(ssym))
    product = symmetry_product(ssym)
    elems = elements(ssym)

    @test size(elems) == (group_order(tsym), nrep)
    @test group_order(ssym) == group_order(tsym) * nrep
    @test size(element_names(ssym)) == size(elems)
    @test allunique(element_names(ssym))
    @test isidentity(representatives(ssym)[1])
    @test all(all(x -> 0 <= x < 1, r.translation) for r in representatives(ssym))
    @test all(x in ssym for x in elems)
    @test all(elems[i, j] == product(TranslationOperation(R), representatives(ssym)[j])
              for (i, R) in enumerate(tsym.coordinates), j in 1:nrep)
    @test iscompatible(lattice, ssym)

    # closed under multiplication
    index = Dict(x => i for (i, x) in enumerate(elems))
    pairs = sample_pairs(length(elems))
    @test all(haskey(index, product(elems[a], elems[b])) for (a, b) in pairs)
    if length(elems) <= 200
        g = group(ssym)
        @test group_order(g) == length(elems)
    end

    # embedding is a homomorphism
    symbed = embed(lattice, ssym)
    @test symbed isa SpaceSymmetryEmbedding
    @test symmetry(symbed) == ssym
    @test group_order(symbed) == group_order(ssym)
    @test size(elements(symbed)) == size(elems)
    @test element(symbed, 1, 1) == SitePermutation(1:n)
    perms = elements(symbed)
    @test all(perms[a] * perms[b] == perms[index[product(elems[a], elems[b])]] for (a, b) in pairs)
    @test generator_elements(symbed) == [perms[index[x]] for x in generator_elements(ssym)]
    let generated = Set(generator_elements(ssym)), queue = collect(generator_elements(ssym))
        while !isempty(queue)
            x = pop!(queue)
            for g in generator_elements(ssym)
                y = product(g, x)
                y in generated || (push!(generated, y); push!(queue, y))
            end
        end
        @test generated == Set(elems)
    end
    # and maps coordinates correctly
    let op = elems[end], perm = perms[end]
        ok = true
        for i in 1:n
            ri = fract2carte(lattice.supercell, getsitecoord(lattice.supercell, i))
            fi = lattice.unitcell.latticevectors \ ri
            fj = op.matrix * fi + op.translation
            rj = fract2carte(lattice.supercell, getsitecoord(lattice.supercell, perm(i)))
            d = lattice.hypercube.inverse_shape_matrix * (fj - lattice.unitcell.latticevectors \ rj)
            ok = ok && isapprox(d, round.(d); atol=1E-8)
        end
        @test ok
    end

    # little group irreps
    dims = Vector{Int}[]
    for ik in 1:group_order(tsym)
        k = tsym.fractional_momenta[ik]
        P = little_cogroup_elements(ssym, ik)
        @test P[1] == 1
        @test P == little_cogroup_elements(symbed, ik)
        irreps = little_irreps(ssym, ik)
        @test sum(abs2, irrep_dimension.(irreps)) == length(P)
        @test length(little_irreps(symbed, ik)) == length(irreps)
        @test issorted(irrep_dimension.(irreps))
        push!(dims, irrep_dimension.(irreps))
        for (a, x) in enumerate(irreps), (b, y) in enumerate(irreps)
            @test isapprox(dot(x.characters, y.characters), a == b ? length(P) : 0; atol=1E-8)
        end
        for x in irreps
            @test x.momentum_index == ik
            @test x.little_cogroup == P
            @test x.characters[1] ≈ irrep_dimension(x)
            if ismonomial(x)
                @test length(x.subgroup) * irrep_dimension(x) == length(P)
                @test length(x.cosets) == irrep_dimension(x)
                @test all(count(!iszero, m) == irrep_dimension(x) for m in x.matrices)
            else
                @test isempty(x.subgroup) && isempty(x.phases) && isempty(x.cosets)
            end
            # the matrices are a unitary representation of the little group
            @test length(x.matrices) == length(P)
            @test x.matrices[1] ≈ I
            @test all(isapprox(m' * m, I; atol=1E-8) for m in x.matrices)
            @test isapprox([tr(m) for m in x.matrices], x.characters; atol=1E-8)
            position = Dict(g => i for (i, g) in enumerate(P))
            @test all(
                isapprox(
                    x.matrices[ia] * x.matrices[ib],
                    cispi(-2 * Float64(dot(k, ssym.cogroup_shift[a, b]))) * x.matrices[position[ssym.cogroup_table[a, b]]];
                    atol=1E-8,
                )
                for (ia, a) in enumerate(P), (ib, b) in enumerate(P)
            )
        end
    end

    components = get_irrep_components(ssym)
    components_embed = get_irrep_components(symbed)
    @test length(components) == length(components_embed) == sum(sum, dims)

    for sic in components[unique([1, (length(components) + 1) ÷ 2, length(components)])]
        iterator = collect(get_irrep_iterator(sic))
        @test group_order(sic) == group_order(ssym)
        @test fractional_momentum(sic) == tsym.fractional_momenta[sic.irrep.momentum_index]
        @test isidentity(iterator[1][1]) && isone(iterator[1][2])
        @test all(x in ssym for (x, _) in iterator)
        amplitude = Dict(iterator)
        @test length(amplitude) == length(iterator)
        if !ismonomial(sic.irrep)
            # all the operations of the little group
            @test length(iterator) == length(sic.irrep.little_cogroup) * group_order(tsym)
            @test sum(abs2(a) for (_, a) in iterator) ≈ length(iterator) / irrep_dimension(sic.irrep)
            continue
        end
        # the amplitudes are a one-dimensional representation of a subgroup
        @test all(
            isapprox(amplitude[product(iterator[a][1], iterator[b][1])], iterator[a][2] * iterator[b][2]; atol=1E-8)
            for (a, b) in sample_pairs(length(iterator), 1000)
        )
    end

    # projectors on the permutation representation of the sites
    projectors = [site_projector(sic, n) for sic in components_embed]
    for (sic, sic2) in zip(components, components_embed)
        @test sic.irrep.characters == sic2.irrep.characters
        @test sic.irrep_component == sic2.irrep_component
    end
    @test all(isapprox(P * P, P; atol=1E-8) for P in projectors)
    @test all(isapprox(P, P'; atol=1E-8) for P in projectors)
    @test all(
        isapprox(norm(projectors[a] * projectors[b]), 0; atol=1E-8)
        for a in eachindex(projectors) for b in 1:(a-1)
    )
    traces = [real(tr(P)) for P in projectors]
    @test sum(traces) ≈ n
    # components of the same irrep have the same multiplicity
    for (a, x) in enumerate(components), (b, y) in enumerate(components)
        if x.irrep === y.irrep
            @test isapprox(traces[a], traces[b]; atol=1E-8)
        end
    end
    return dims
end


# ---------------------------------------------------------------------------------------
# lattices
# ---------------------------------------------------------------------------------------

const KAGOME_VECTORS = [1 -0.5; 0 0.5*sqrt(3.0)]

@testset "spacesymmetry" begin
    @testset "construction" begin
        tsym = FiniteTranslationSymmetry([4 0; 0 2])
        glide = SpaceOperation([1 0; 0 -1], [1//2, 0//1])
        c2 = PointOperation([-1 0; 0 -1])
        ssym = SpaceSymmetry(tsym, [glide, c2])
        @test eltype(ssym) == SpaceOperation{Int, Rational{Int}}
        @test valtype(ssym) == SpaceOperation{Int, Rational{Int}}
        @test eltype(SpaceSymmetry) == valtype(SpaceSymmetry) == SpaceOperation{Int, Rational{Int}}
        @test dimension(ssym) == 2
        @test !issymmorphic(ssym)
        @test length(representatives(ssym)) == 4
        @test group_order(ssym) == 32
        @test element(ssym, 1, 1) == SpaceOperation([1 0; 0 1], [0//1, 0//1])
        @test element_name(ssym, 1, 1) == "x,y"
        @test "x+1/2,-y" in element_names(ssym)
        @test "-x+1/2,y" in element_names(ssym)
        @test occursin("SpaceSymmetry", symmetry_name(ssym))
        @test fractional_momentum(ssym, 2) == tsym.fractional_momenta[2]
        # the order of the representatives follows the generators
        let other = SpaceSymmetry(tsym, [c2, glide])
            @test Set(representatives(other)) == Set(representatives(ssym))
            @test Set(elements(other)) == Set(elements(ssym))
        end
        @test ssym == SpaceSymmetry(tsym, [glide, c2])
        @test ssym != SpaceSymmetry(tsym, [c2])
        @test glide in ssym
        @test SpaceOperation([1 0; 0 -1], [9//2, 6//1]) in ssym
        @test !(SpaceOperation([1 0; 0 -1], [0//1, 0//1]) in ssym)
        @test !(PointOperation([0 -1; 1 0]) in ssym)
        @test symmetry_product(ssym)(glide, glide) == SpaceOperation([1 0; 0 1], [1//1, 0//1])
        @test symmetry_product(ssym)(TranslationOperation([3, 1]), c2) == SpaceOperation([-1 0; 0 -1], [3//1, 1//1])
        @test symmetry_product(ssym)(c2, TranslationOperation([3, 1])) == SpaceOperation([-1 0; 0 -1], [1//1, 1//1])
        @test group_order(group(ssym)) == 32

        # generators given with redundant lattice translations
        @test SpaceSymmetry(tsym, [SpaceOperation([1 0; 0 -1], [5//2, -3//1]), c2]) == ssym
        # no generator
        let s = SpaceSymmetry(tsym, SpaceOperation{Int, Rational{Int}}[])
            @test length(representatives(s)) == 1
            @test issymmorphic(s)
            @test group_order(s) == 8
        end

        # operation not compatible with the supercell
        @test_throws ArgumentError SpaceSymmetry(tsym, [PointOperation([0 -1; 1 0])])
        # dimension mismatch
        @test_throws DimensionMismatch SpaceSymmetry(tsym, [PointOperation([1 0 0; 0 1 0; 0 0 -1])])
        # fractional pure translation: unit cell not primitive
        @test_throws ArgumentError SpaceSymmetry(tsym, [SpaceOperation([1 0; 0 1], [1//2, 0//1])])
        @test_throws ArgumentError SpaceSymmetry(tsym, [SpaceOperation([1 0; 0 -1], [1//4, 0//1])])
        @test_throws ArgumentError SpaceSymmetry(tsym, [glide, SpaceOperation([1 0; 0 -1], [0//1, 0//1])])

        # lattice which does not have the symmetry
        unitcell = make_sites([1.0 0.0; 0.0 1.0], [[0.1, 0.2], [0.6, 0.8]])
        @test !iscompatible(makelattice(unitcell, [4 0; 0 2]), ssym)  # no twofold rotation
        @test !iscompatible(makelattice(unitcell, [2 0; 0 2]), ssym)  # different supercell
        @test_throws ArgumentError embed(makelattice(unitcell, [4 0; 0 2]), ssym)
        @test_throws ArgumentError embed(makelattice(unitcell, [4 0; 0 2]), c2 * convert(SpaceOperation{Int, Rational{Int}}, glide))
        @test isnothing(findsitemap(unitcell, c2 * convert(SpaceOperation{Int, Rational{Int}}, glide)))
        @test findsitemap(unitcell, glide) == [(2, [0, -1]), (1, [1, -1])]
    end

    @testset "1D chain, inversion about a bond" begin
        # sites at 0 and 1/4; inversion centre at 1/8
        unitcell = make_sites(reshape([1.0], 1, 1), [[0.0], [0.25]])
        lattice = makelattice(unitcell, reshape([6], 1, 1))
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, [operation_about(reshape([-1], 1, 1), [1//8])])
        @test !issymmorphic(ssym)
        @test group_order(ssym) == 12
        dims = check_space_symmetry(lattice, ssym)
        @test dims == [[1, 1], [1], [1], [1, 1], [1], [1]]
        @test irreducible_momenta(ssym).weights == [1, 2, 2, 1]
    end

    @testset "2D p2mg" begin
        # general position of p2mg: (x,y), (-x,-y), (-x+1/2,y), (x+1/2,-y)
        unitcell = make_sites([1.0 0.0; 0.0 1.3], [[0.1, 0.2], [0.9, 0.8], [0.4, 0.2], [0.6, 0.8]])
        lattice = makelattice(unitcell, [4 0; 0 2])
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, [SpaceOperation([1 0; 0 -1], [1//2, 0//1]), PointOperation([-1 0; 0 -1])])
        dims = check_space_symmetry(lattice, ssym)
        for (k, d) in zip(tsym.fractional_momenta, dims)
            if k[1] == 1//2       # zone boundary perpendicular to the glide: all two-dimensional
                @test d == [2]
            elseif k[1] == 0
                @test d == [1, 1, 1, 1]
            else
                @test d == [1, 1]
            end
        end
    end

    @testset "2D p2gg" begin
        # general position of p2gg: (x,y), (-x,-y), (-x+1/2,y+1/2), (x+1/2,-y+1/2)
        unitcell = make_sites([1.0 0.0; 0.0 1.3], [[0.1, 0.2], [0.9, 0.8], [0.4, 0.7], [0.6, 0.3]])
        lattice = makelattice(unitcell, [2 0; 0 4])
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, [SpaceOperation([-1 0; 0 1], [1//2, 1//2]), PointOperation([-1 0; 0 -1])])
        dims = check_space_symmetry(lattice, ssym)
        for (k, d) in zip(tsym.fractional_momenta, dims)
            if k in ([1//2, 0//1], [0//1, 1//2])   # X and Y: two-dimensional
                @test d == [2]
            elseif k == [1//2, 1//2] || iszero(k)
                @test d == [1, 1, 1, 1]
            else
                @test all(==(1), d)
            end
        end
    end

    @testset "2D p4gm Shastry-Sutherland" begin
        # Wyckoff position 4c of p4gm: (x,x+1/2), (-x,-x+1/2), (-x+1/2,x), (x+1/2,-x)
        x = 0.2
        unitcell = make_sites([1.0 0.0; 0.0 1.0], [[x, x + 0.5], [1 - x, 0.5 - x], [0.5 - x, x], [x + 0.5, 1 - x]])
        for shape in ([2 0; 0 2], [2 -2; 2 2], [4 0; 0 4])
            lattice = makelattice(unitcell, shape)
            tsym = FiniteTranslationSymmetry(lattice)
            ssym = SpaceSymmetry(tsym, [PointOperation([0 -1; 1 0]), SpaceOperation([-1 0; 0 1], [1//2, 1//2])])
            @test length(representatives(ssym)) == 8
            dims = check_space_symmetry(lattice, ssym)
            for (k, d) in zip(tsym.fractional_momenta, dims)
                if iszero(k)
                    @test d == [1, 1, 1, 1, 2]
                elseif k == [1//2, 1//2]   # M
                    @test d == [1, 1, 1, 1, 2]
                elseif k in ([1//2, 0//1], [0//1, 1//2])  # X
                    @test d == [2]
                end
            end
        end
    end

    @testset "2D kagome" begin
        psym = project(PointSymmetryDatabase.find("6mm"), [1 0 0; 0 1 0])
        # sixfold axis at the origin
        unitcell = make_sites(KAGOME_VECTORS, [[0.5, 0.0], [0.5, 0.5], [0.0, 0.5]])
        # origin at a site; sixfold axis at [1/2, 0]
        unitcell_shifted = make_sites(KAGOME_VECTORS, [[0.0, 0.0], [0.0, 0.5], [0.5, 0.5]])
        for shape in ([2 0; 0 2], [3 0; 0 3], [4 -2; 2 2], [4 0; 0 4])
            lattice = makelattice(unitcell, shape)
            tsym = FiniteTranslationSymmetry(lattice)
            ssym = SpaceSymmetry(tsym, psym)
            @test issymmorphic(ssym)
            @test group_order(ssym) == 12 * group_order(tsym)
            dims = check_space_symmetry(lattice, ssym)

            # compare with the symmorphic symmetry
            symmorphic = SymmorphicSymmetry(tsym, psym)
            @test SpaceSymmetry(symmorphic) == ssym
            @test Set(elements(ssym)) == Set(convert.(SpaceOperation{Int, Rational{Int}}, elements(symmorphic)))
            reference = [Int[] for _ in 1:group_order(tsym)]
            for sic in get_irrep_components(symmorphic)
                sic.rest.irrep_component == 1 || continue
                push!(reference[sic.normal.irrep_index], size(first(irrep(sic.rest.symmetry, sic.rest.irrep_index)), 1))
            end
            @test sort.(reference) == dims
            let n = numsites(lattice.supercell)
                # multiplicities
                t1 = sort([
                    round(real(tr(site_projector(sic, n))); digits=8)
                    for sic in get_irrep_components(embed(lattice, symmorphic))
                ])
                t2 = sort([round(real(tr(site_projector(sic, n))); digits=8) for sic in get_irrep_components(embed(lattice, ssym))])
                @test t1 == t2
            end

            # the same lattice with another origin: representatives have fractional translations
            lattice_shifted = makelattice(unitcell_shifted, shape)
            ssym_shifted = SpaceSymmetry(tsym, [operation_about(x.matrix, [1//2, 0//1]) for x in generator_elements(psym)])
            @test !issymmorphic(ssym_shifted)
            @test !iscompatible(lattice_shifted, ssym)
            @test !iscompatible(lattice, ssym_shifted)
            @test check_space_symmetry(lattice_shifted, ssym_shifted) == dims

            let r = irreducible_momenta(ssym)
                @test sum(r.weights) == group_order(tsym)
                @test r.momenta[1] == [0, 0] && r.weights[1] == 1
                @test irreducible_momenta(symmorphic, tsym.fractional_momenta) == r
            end
        end
    end

    @testset "2D honeycomb, origin at a site" begin
        psym = project(PointSymmetryDatabase.find("6mm"), [1 0 0; 0 1 0])
        # sixfold axis at [1/3, 2/3]; sites at [0, 0] and [2/3, 1/3]
        unitcell = make_sites(KAGOME_VECTORS, [[0.0, 0.0], [2/3, 1/3]])
        for shape in ([3 0; 0 3], [2 -1; 1 1])
            lattice = makelattice(unitcell, shape)
            tsym = FiniteTranslationSymmetry(lattice)
            ssym = SpaceSymmetry(tsym, [operation_about(x.matrix, [1//3, 2//3]) for x in generator_elements(psym)])
            @test length(representatives(ssym)) == 12
            dims = check_space_symmetry(lattice, ssym)
            for (k, d) in zip(tsym.fractional_momenta, dims)
                if iszero(k)
                    @test d == [1, 1, 1, 1, 2, 2]
                elseif k in ([1//3, 1//3], [2//3, 2//3])  # K: 3m
                    @test d == [1, 1, 2]
                end
            end
        end
    end

    @testset "3D P4_1 screw axis" begin
        # general position of P4_1: (x,y,z), (-y,x,z+1/4), (-x,-y,z+1/2), (y,-x,z+3/4)
        unitcell = make_sites(
            [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.7],
            [[0.1, 0.2, 0.05], [0.8, 0.1, 0.3], [0.9, 0.8, 0.55], [0.2, 0.9, 0.8]],
        )
        for shape in ([2 0 0; 0 2 0; 0 0 2], [1 0 0; 0 1 0; 0 0 4])
            lattice = makelattice(unitcell, shape)
            tsym = FiniteTranslationSymmetry(lattice)
            screw = SpaceOperation([0 -1 0; 1 0 0; 0 0 1], [0//1, 0//1, 1//4])
            ssym = SpaceSymmetry(tsym, [screw])
            @test length(representatives(ssym)) == 4
            @test !issymmorphic(ssym)
            dims = check_space_symmetry(lattice, ssym)
            @test all(all(==(1), d) for d in dims)
            # at kz = 1/2, screw^4 = {E|001} is -1: the characters of the screw are odd
            # multiples of the eighth root of unity
            for ik in 1:group_order(tsym)
                k = tsym.fractional_momenta[ik]
                length(little_cogroup_elements(ssym, ik)) == 4 || continue
                for x in little_irreps(ssym, ik)
                    j = findfirst(==(screw), representatives(ssym)[x.subgroup])
                    @test isapprox(cispi(2 * x.phases[j])^4, cispi(-2 * k[3]); atol=1E-10)
                end
            end
        end
    end

    @testset "3D hcp P6_3/mmc" begin
        psym = PointSymmetryDatabase.find3d("6/mmm")
        unitcell = make_sites(
            [1.0 -0.5 0.0; 0.0 0.5*sqrt(3.0) 0.0; 0.0 0.0 1.633],
            [[1/3, 2/3, 1/4], [2/3, 1/3, 3/4]],
        )
        ops = find_space_operations(unitcell, [x.matrix for x in elements(psym)], ([0, 0, 0], [0, 0, 1//2]))
        @test length(ops) == 24
        @test count(x -> !iszero(x.translation), ops) == 12
        lattice = makelattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, ops)
        @test length(representatives(ssym)) == 24
        dims = check_space_symmetry(lattice, ssym)
        for (k, d) in zip(tsym.fractional_momenta, dims)
            if iszero(k)
                @test d == [1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2]
            elseif k == [0, 0, 1//2]  # A
                @test d == [2, 2, 4]
            end
        end
        # same group from a few generators
        @test Set(elements(SpaceSymmetry(tsym, ops[psym.generators]))) == Set(elements(ssym))
    end

    @testset "3D diamond Fd-3m" begin
        # primitive cell of the face-centred cubic lattice
        A = [0 1 1; 1 0 1; 1 1 0] .// 2
        psym = PointSymmetryDatabase.find3d("m-3m")
        matrices = [Matrix{Int}(inv(A) * x.matrix * A) for x in elements(psym)]
        unitcell = make_sites(Float64.(A), [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]])
        ops = find_space_operations(unitcell, matrices, ([0, 0, 0], [1//4, 1//4, 1//4]))
        @test length(ops) == 48
        @test count(x -> iszero(x.translation), ops) == 24  # T_d
        lattice = makelattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, ops)
        @test group_order(ssym) == 8 * 48
        dims = check_space_symmetry(lattice, ssym)
        for (k, d) in zip(tsym.fractional_momenta, dims)
            if iszero(k)
                @test d == [1, 1, 1, 1, 2, 2, 3, 3, 3, 3]
            elseif count(==(1//2), k) == 2   # X: four two-dimensional irreps
                @test d == [2, 2, 2, 2]
            else  # L: -3m
                @test d == [1, 1, 1, 1, 2, 2]
            end
        end
        let r = irreducible_momenta(ssym)
            @test r.weights == [1, 4, 3]
        end
    end

    @testset "3D P2_13: irreps which are not monomial" begin
        # Wyckoff position 4a: (x,x,x), (-x+1/2,-x,x+1/2), (-x,x+1/2,-x+1/2), (x+1/2,-x+1/2,-x)
        x = 0.1
        unitcell = make_sites(
            [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0],
            [[x, x, x], [0.5 - x, 1 - x, x + 0.5], [1 - x, x + 0.5, 0.5 - x], [x + 0.5, 0.5 - x, 1 - x]],
        )
        lattice = makelattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, [
            PointOperation([0 0 1; 1 0 0; 0 1 0]),
            SpaceOperation([-1 0 0; 0 -1 0; 0 0 1], [1//2, 0//1, 1//2]),
        ])
        @test length(representatives(ssym)) == 12
        # at R, the three irreps are two-dimensional and none of them is induced from a subgroup
        dims = check_space_symmetry(lattice, ssym)
        let irreps = little_irreps(ssym, findfirst(==([1//2, 1//2, 1//2]), tsym.fractional_momenta))
            @test !any(ismonomial, irreps)
            @test [irrep_name(ssym, irrep) for irrep in irreps] == ["#1", "#2", "#3"]
            # the same irreps in the same order, whichever way they are found
            @test [x.characters for x in irreps] ≈ [x.characters for x in little_irreps(embed(lattice, ssym), irreps[1].momentum_index)]
        end
        @test all(ismonomial(sic.irrep) == (fractional_momentum(sic) != [1//2, 1//2, 1//2]) for sic in get_irrep_components(ssym))
        @test (@test_deprecated little_irreps(ssym, 1; complete=false)) isa Vector{SpaceIrrep}
        @test (@test_deprecated get_irrep_components(ssym; complete=true)) isa Vector
        for (k, d) in zip(tsym.fractional_momenta, dims)
            if iszero(k)
                @test d == [1, 1, 1, 3]
            elseif k == [1//2, 1//2, 1//2]
                @test d == [2, 2, 2]
            elseif count(==(1//2), k) == 1  # X: the two screw axes anticommute
                @test d == [2]
            else  # M
                @test d == [1, 1, 1, 1]
            end
        end
    end
end


@testset "twisted boundary condition" begin
    @test twist_momentum([4 0; 0 4], [1//2, 0]) == [1//8, 0]
    @test twist_momentum([4 0; 0 4], [1//2, 0]) isa Vector{Rational{Int}}
    @test twist_momentum([4 0; 0 4], [1, 0]) == [1//4, 0]
    @test twist_momentum([2 0; 0 4], [0.5, 0.25]) ≈ [0.25, 0.0625]
    @test_throws DimensionMismatch twist_momentum([4 0; 0 4], [1//2])
    for shape in ([4 0; 0 3], [3 1; -1 3], [2 0 0; 0 3 0; 1 0 2]), twist in ([1//2, 1//3, 1//5], [0.3, 0.1, 0.7])
        d = size(shape, 1)
        kappa = twist_momentum(shape, twist[1:d])
        @test transpose(shape) * kappa ≈ twist[1:d]
        hypercube = Hypercube(shape)
        tsym = FiniteTranslationSymmetry(hypercube)
        @test twist_momentum(hypercube, twist[1:d]) == kappa
        @test twist_momentum(tsym, twist[1:d]) == kappa
        @test twisted_momenta(tsym, twist[1:d]) == [k + kappa for k in tsym.fractional_momenta]
    end
    let unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(unitcell, "A", FractCoord([0, 0], [0.0, 0.0]))
        lattice = makelattice(unitcell, [4 0; 0 4])
        tsym = FiniteTranslationSymmetry(lattice)
        ssym = SpaceSymmetry(tsym, [PointOperation([0 -1; 1 0])])
        @test twist_momentum(lattice, [1//2, 0]) == [1//8, 0]
        @test twist_momentum(ssym, [1//2, 0]) == [1//8, 0]
        @test twisted_momenta(ssym, [1//2, 0]) == twisted_momenta(tsym, [1//2, 0])
    end

    # Monkhorst-Pack grids
    same(a, b) = Set(mod.(k, 1) for k in a) == Set(mod.(k, 1) for k in b)
    for sizes in ([4, 3], [2, 5, 4]), shift in ([0, 0, 0], [1//2, 1//2, 1//2], [1//3, 0, 1//4])
        d = length(sizes)
        s = shift[1:d]
        tsym = FiniteTranslationSymmetry(Matrix(Diagonal(sizes)))
        @test same(twisted_momenta(tsym, s), monkhorst_pack(sizes; shift=s, gamma_centered=true))
        @test same(twisted_momenta(tsym, s .- (sizes .- 1) .// 2), monkhorst_pack(sizes; shift=s))
    end

    # tight-binding model on a tilted cluster: the spectrum with the twist at the boundary
    # is that of the momenta `twisted_momenta`, and that of the periodic cluster with the
    # amplitudes multiplied by cis(-2π κ⋅d)
    shape = [3 1; -1 3]
    twist = [0.3, 0.7]
    hoppings = [([1, 0], 1.0 + 0.2im), ([0, 1], 0.7), ([1, 1], 0.3 - 0.1im), ([2, -1], 0.2im)]
    dispersion(k) = sum(2 * real(t * cis(-2π * dot(k, d))) for (d, t) in hoppings)
    hypercube = Hypercube(shape)
    tsym = FiniteTranslationSymmetry(hypercube)
    kappa = twist_momentum(tsym, twist)
    coordinates = [t.displacement for t in elements(tsym)]
    index = Dict(r => i for (i, r) in enumerate(coordinates))
    n = length(coordinates)
    boundary = zeros(ComplexF64, n, n)
    uniform = zeros(ComplexF64, n, n)
    for (i, r) in enumerate(coordinates), (d, t) in hoppings
        # |r + A_i> = cis(-2π twist[i]) |r>
        (R, r2) = hypercube.wrap(r + d)
        j = index[r2]
        boundary[j, i] += t * cis(-2π * dot(twist, R))
        boundary[i, j] += conj(t * cis(-2π * dot(twist, R)))
        uniform[j, i] += t * cis(-2π * dot(kappa, d))
        uniform[i, j] += conj(t * cis(-2π * dot(kappa, d)))
    end
    expected = sort([dispersion(k) for k in twisted_momenta(tsym, twist)])
    @test eigvals(Hermitian(boundary)) ≈ expected
    @test eigvals(Hermitian(uniform)) ≈ expected
    # the sector of the momentum k of the uniform gauge has the energy of k + κ
    for (ik, k) in enumerate(tsym.fractional_momenta)
        v = [cis(2π * dot(k, r)) for r in coordinates] / sqrt(n)
        @test uniform * v ≈ dispersion(k + kappa) * v
        # character of the translation by R is cis(-2π k⋅R)
        for (it, R) in enumerate(coordinates)
            w = zeros(ComplexF64, n)
            for (i, r) in enumerate(coordinates)
                w[index[hypercube.wrap(r + R)[2]]] = v[i]
            end
            @test w ≈ cis(-2π * dot(k, R)) * v
        end
    end
end

@testset "momentum grid" begin
    @test monkhorst_pack(1) == [[0//1]]
    @test monkhorst_pack(2) == [[-1//4], [1//4]]
    @test monkhorst_pack(3) == [[-1//3], [0//1], [1//3]]
    @test monkhorst_pack(2, 2) == monkhorst_pack([2, 2]) == [[-1//4, -1//4], [1//4, -1//4], [-1//4, 1//4], [1//4, 1//4]]
    @test monkhorst_pack(2, 3; gamma_centered=true) == [[0, 0], [1//2, 0], [0, 1//3], [1//2, 1//3], [0, 2//3], [1//2, 2//3]]
    @test monkhorst_pack(2, 2; shift=[1//2, 1//2]) == monkhorst_pack(2, 2; gamma_centered=true)
    @test monkhorst_pack(4; shift=[1]) == [[-1//8], [1//8], [3//8], [5//8]]
    @test monkhorst_pack(2; shift=[0.5]) ≈ [[0.0], [0.5]]
    @test eltype(monkhorst_pack(2; shift=[0.5])) == Vector{Float64}
    @test length(monkhorst_pack(2, 3, 4)) == 24
    @test_throws ArgumentError monkhorst_pack(2, 0)
    @test_throws DimensionMismatch monkhorst_pack(2, 2; shift=[0])
    # the gamma-centred grid is the set of momenta of the finite lattice
    let tsym = FiniteTranslationSymmetry([4 0; 0 3])
        @test Set(monkhorst_pack(4, 3; gamma_centered=true)) == Set(tsym.fractional_momenta)
    end

    psym = project(PointSymmetryDatabase.find("4mm"), [1 0 0; 0 1 0])
    let r = irreducible_momenta(psym, monkhorst_pack(4, 4))
        @test r.momenta == [[-3//8, -3//8], [-1//8, -3//8], [-1//8, -1//8]]
        @test r.indices == [1, 2, 6]
        @test r.weights == [4, 8, 4]
        @test r.mapping == [1, 2, 2, 1, 2, 3, 3, 2, 2, 3, 3, 2, 1, 2, 2, 1]
    end
    let r = irreducible_momenta(psym, monkhorst_pack(4, 4; gamma_centered=true))
        @test r.momenta == [[0, 0], [1//4, 0], [1//2, 0], [1//4, 1//4], [1//2, 1//4], [1//2, 1//2]]
        @test r.weights == [1, 4, 2, 4, 4, 1]
    end
    # floating point momenta
    let ks = [Float64.(k) for k in monkhorst_pack(4, 4)]
        r = irreducible_momenta(psym, ks)
        @test r.weights == [4, 8, 4]
        r2 = irreducible_momenta(elements(psym), [k .+ [1.0, -2.0] for k in ks])  # modulo reciprocal lattice vectors
        @test r2.weights == [4, 8, 4]
    end
    # matrices, operations, time reversal
    let ks = monkhorst_pack(3, 3)
        @test irreducible_momenta([[1 0; 0 1]], ks).weights == ones(Int, 9)
        @test irreducible_momenta(Matrix{Int}[], ks).weights == ones(Int, 9)
        @test irreducible_momenta([[1 0; 0 1]], ks; time_reversal=true).weights == [2, 2, 2, 2, 1]
        @test irreducible_momenta([PointOperation([-1 0; 0 -1])], ks).weights == [2, 2, 2, 2, 1]
        @test irreducible_momenta([SpaceOperation([1 0; 0 -1], [1//2, 0//1]), TranslationOperation([1, 0])], ks).weights == [2, 2, 2, 1, 1, 1]
    end
    # low-symmetry direction: threefold rotation in the hexagonal basis acts with the inverse transpose
    let c3 = PointOperation([0 -1; 1 -1]), ks = monkhorst_pack(3, 3; gamma_centered=true)
        r = irreducible_momenta([c3, c3 * c3, c3 * c3 * c3], ks)
        @test sum(r.weights) == 9
        @test r.weights[1] == 1
        @test ks[findfirst(==([1//3, 1//3]), ks)] in r.momenta  # K is invariant
        @test count(==(1), r.weights) == 3  # Γ, K, K'
    end
end


@testset "space symmetry with rational coordinates" begin
    # Shastry-Sutherland lattice (p4gm), with exact and with floating point coordinates
    function make(x)
        h = one(x) / 2
        unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
        addsite!(unitcell, "A", FractCoord([x, x + h]))
        addsite!(unitcell, "B", FractCoord([1 - x, h - x]))
        addsite!(unitcell, "C", FractCoord([h - x, x]))
        addsite!(unitcell, "D", FractCoord([x + h, 1 - x]))
        return makelattice(unitcell, [2 0; 0 2])
    end
    lattice = make(1//5)
    latticef = make(0.2)
    @test all(getsitecoord(lattice.supercell, i) isa FractCoord{Rational{Int}} for i in 1:numsites(lattice.supercell))
    tsym = FiniteTranslationSymmetry(lattice)
    ssym = SpaceSymmetry(tsym, [PointOperation([0 -1; 1 0]), SpaceOperation([-1 0; 0 1], [1//2, 1//2])])
    @test group_order(ssym) == 32
    @test !issymmorphic(ssym)
    @test elements(embed(lattice, ssym)) == elements(embed(latticef, ssym))
    # exact: a tolerance of zero is enough
    for sop in ssym.representatives
        @test findsitemap(lattice.unitcell, sop; tol=0.0) == findsitemap(latticef.unitcell, sop)
    end
    # mirror without the glide is not a symmetry
    @test isnothing(findsitemap(lattice.unitcell, SpaceOperation([-1 0; 0 1], [0//1, 0//1])))
end


@testset "SpaceSymmetry show" begin
    # p4mm (symmorphic) and p2mg (nonsymmorphic)
    unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
    addsite!(unitcell, "A", FractCoord([0, 0], [0.0, 0.0]))
    lattice = makelattice(unitcell, [3 0; 0 3])
    tsym = FiniteTranslationSymmetry(lattice)
    psym = project(PointSymmetryDatabase.find("4mm"), [1 0 0; 0 1 0])
    symmorphic = SpaceSymmetry(tsym, psym)
    @test repr(symmorphic) == "SpaceSymmetry(order 72: 9 translations × 8 point operations, symmorphic)"

    glide = SpaceOperation([1 0; 0 -1], [1//2, 0//1])
    rotation = SpaceOperation([-1 0; 0 -1], [0//1, 0//1])
    tsym2 = FiniteTranslationSymmetry([4 0; 0 4])
    nonsymmorphic = SpaceSymmetry(tsym2, [glide, rotation])
    @test repr(nonsymmorphic) == "SpaceSymmetry(order 64: 16 translations × 4 point operations, nonsymmorphic)"

    symbed = embed(lattice, symmorphic)
    objects = Any[
        symmorphic, nonsymmorphic, symbed,
        first(get_irrep_components(symmorphic)), first(get_irrep_components(symmorphic)).irrep,
        last(collect(get_irrep_components(nonsymmorphic))),
        first(get_irrep_components(symbed)),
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
