using Test
using LatticeTools

@testset "mulliken" begin
    strip_tags(s) = replace(s, r"<[^>]*>" => "")
    w = cis(2π / 3)

    function character(psym::PointSymmetry, irrep_name::AbstractString, element_name::AbstractString)
        i = findfirst(==(irrep_name), irrep_names(psym))
        j = findfirst(==(element_name), strip_tags.(psym.element_names))
        @assert !isnothing(i) "irrep $irrep_name not in $(psym.hermann_mauguin)"
        @assert !isnothing(j) "element $element_name not in $(psym.hermann_mauguin)"
        icls = findfirst(cls -> j in cls, psym.conjugacy_classes)
        return psym.character_table[i, icls]
    end

    @testset "names 3D" begin
        # names of the irreps of the 32 crystallographic point groups (Bilbao Crystallographic Server)
        expected = [
            ("1", "A"),
            ("-1", "Ag Au"),
            ("2", "A B"),
            ("m", "A′ A″"),
            ("2/m", "Ag Bg Au Bu"),
            ("222", "A B₁ B₂ B₃"),
            ("mm2", "A₁ A₂ B₁ B₂"),
            ("mmm", "Ag B₁g B₂g B₃g Au B₁u B₂u B₃u"),
            ("4", "A B ¹E ²E"),
            ("-4", "A B ¹E ²E"),
            ("4/m", "Ag Bg ¹Eg ²Eg Au Bu ¹Eu ²Eu"),
            ("422", "A₁ A₂ B₁ B₂ E"),
            ("4mm", "A₁ A₂ B₁ B₂ E"),
            ("-42m", "A₁ A₂ B₁ B₂ E"),
            ("4/mmm", "A₁g A₂g B₁g B₂g Eg A₁u A₂u B₁u B₂u Eu"),
            ("3", "A ¹E ²E"),
            ("-3", "Ag ¹Eg ²Eg Au ¹Eu ²Eu"),
            ("32", "A₁ A₂ E"),
            ("3m", "A₁ A₂ E"),
            ("-3m", "A₁g A₂g Eg A₁u A₂u Eu"),
            ("6", "A B ¹E₁ ²E₁ ¹E₂ ²E₂"),
            ("-6", "A′ A″ ¹E′ ²E′ ¹E″ ²E″"),
            ("6/m", "Ag Bg ¹E₁g ²E₁g ¹E₂g ²E₂g Au Bu ¹E₁u ²E₁u ¹E₂u ²E₂u"),
            ("622", "A₁ A₂ B₁ B₂ E₁ E₂"),
            ("6mm", "A₁ A₂ B₁ B₂ E₁ E₂"),
            ("-62m", "A₁′ A₂′ A₁″ A₂″ E′ E″"),
            ("6/mmm", "A₁g A₂g B₁g B₂g E₁g E₂g A₁u A₂u B₁u B₂u E₁u E₂u"),
            ("23", "A ¹E ²E T"),
            ("m-3", "Ag ¹Eg ²Eg Tg Au ¹Eu ²Eu Tu"),
            ("432", "A₁ A₂ E T₁ T₂"),
            ("-43m", "A₁ A₂ E T₁ T₂"),
            ("m-3m", "A₁g A₂g Eg T₁g T₂g A₁u A₂u Eu T₁u T₂u"),
        ]
        @test length(expected) == 32
        for (hm, names) in expected
            psym = PointSymmetryDatabase.find3d(hm)
            @test sort(irrep_names(psym)) == sort(String.(split(names)))
            @test irrep_names(psym) == [irrep_name(psym, i) for i in 1:num_irreps(psym)]
            for (i, name) in enumerate(irrep_names(psym))
                d = irrep_dimension(psym, i)
                letter = filter(c -> c in "ABET", name)
                @test letter == (d == 3 ? "T" : d == 2 ? "E" : startswith(name, r"[¹²]") ? "E" : letter)
                @test (d == 1) == (letter in ("A", "B") || startswith(name, r"[¹²]"))
            end
            # the trivial irrep
            trivial = findfirst(i -> all(isapprox(1), psym.character_table[i, :]), 1:num_irreps(psym))
            @test irrep_name(psym, trivial) in ("A", "A₁", "Ag", "A₁g", "A′", "A₁′")
        end
    end

    @testset "names 2D" begin
        expected = [
            ("1", "A"), ("2", "A B"), ("m", "A′ A″"), ("2mm", "A₁ A₂ B₁ B₂"),
            ("4", "A B ¹E ²E"), ("4mm", "A₁ A₂ B₁ B₂ E"),
            ("3", "A ¹E ²E"), ("3m1", "A₁ A₂ E"), ("31m", "A₁ A₂ E"),
            ("6", "A B ¹E₁ ²E₁ ¹E₂ ²E₂"), ("6mm", "A₁ A₂ B₁ B₂ E₁ E₂"),
        ]
        for (hm, names) in expected
            psym = PointSymmetryDatabase.find2d(hm)
            @test sort(irrep_names(psym)) == sort(String.(split(names)))
        end
    end

    @testset "characters 3D" begin
        # (Hermann-Mauguin symbol, irrep, operation, character), from the Bilbao Crystallographic Server
        expected = [
            ("-1", "Au", "-1", -1),
            ("2", "B", "2010", -1),
            ("m", "A″", "m010", -1),
            ("2/m", "Bg", "2010", -1), ("2/m", "Bg", "-1", 1), ("2/m", "Bu", "m010", 1),
            ("222", "B₁", "2001", 1), ("222", "B₂", "2010", 1), ("222", "B₃", "2100", 1),
            ("mm2", "A₂", "m010", -1), ("mm2", "B₁", "m010", 1), ("mm2", "B₁", "m100", -1), ("mm2", "B₂", "m100", 1),
            ("mmm", "B₁g", "2001", 1), ("mmm", "B₂g", "2010", 1), ("mmm", "B₃g", "2100", 1),
            ("mmm", "B₁u", "2001", 1), ("mmm", "B₁u", "m001", -1), ("mmm", "B₃u", "m100", -1),
            ("4", "B", "4+001", -1), ("4", "¹E", "4+001", -im), ("4", "²E", "4+001", im), ("4", "¹E", "2001", -1),
            ("-4", "B", "-4+001", -1), ("-4", "¹E", "-4+001", -im), ("-4", "²E", "-4+001", im),
            ("4/m", "¹Eg", "4+001", -im), ("4/m", "¹Eg", "-4+001", -im),
            ("4/m", "¹Eu", "4+001", -im), ("4/m", "¹Eu", "-4+001", im), ("4/m", "²Eu", "4+001", im),
            ("422", "A₂", "2100", -1), ("422", "B₁", "2100", 1), ("422", "B₁", "21-10", -1), ("422", "B₂", "21-10", 1),
            ("4mm", "A₂", "m100", -1), ("4mm", "B₁", "m100", 1), ("4mm", "B₁", "m1-10", -1), ("4mm", "B₂", "m1-10", 1),
            ("-42m", "B₁", "-4+001", -1), ("-42m", "B₁", "2100", 1), ("-42m", "B₂", "m1-10", 1), ("-42m", "A₂", "2100", -1),
            ("4/mmm", "B₁g", "2100", 1), ("4/mmm", "B₁u", "2100", 1), ("4/mmm", "B₁u", "m100", -1),
            ("4/mmm", "B₂g", "21-10", 1), ("4/mmm", "A₂u", "2100", -1), ("4/mmm", "A₂u", "m100", 1),
            ("3", "¹E", "3+001", w^2), ("3", "²E", "3+001", w),
            ("-3", "¹Eg", "3+001", w^2), ("-3", "¹Eu", "3+001", w^2), ("-3", "¹Eu", "-3+001", -w^2),
            ("32", "A₂", "2120", -1), ("3m", "A₂", "m120", -1),
            ("-3m", "A₂g", "2120", -1), ("-3m", "A₁u", "2120", 1), ("-3m", "A₁u", "m120", -1),
            ("6", "B", "6+001", -1), ("6", "¹E₁", "3+001", w^2), ("6", "¹E₁", "6+001", -w), ("6", "¹E₁", "2001", -1),
            ("6", "¹E₂", "3+001", w^2), ("6", "¹E₂", "6+001", w), ("6", "²E₂", "6+001", w^2),
            ("-6", "A″", "m001", -1), ("-6", "¹E′", "3+001", w^2), ("-6", "¹E′", "m001", 1),
            ("-6", "¹E″", "3+001", w^2), ("-6", "¹E″", "m001", -1),
            ("6/m", "¹E₁g", "3+001", w^2), ("6/m", "¹E₁g", "2001", -1), ("6/m", "¹E₂u", "3+001", w^2),
            ("6/m", "¹E₂u", "6+001", w), ("6/m", "¹E₂u", "-1", -1), ("6/m", "Bg", "6+001", -1),
            ("622", "B₁", "2120", 1), ("622", "B₁", "2100", -1), ("622", "B₂", "2100", 1),
            ("622", "E₁", "2001", -2), ("622", "E₂", "2001", 2), ("622", "A₂", "2100", -1),
            ("6mm", "B₁", "m100", 1), ("6mm", "B₁", "m120", -1), ("6mm", "B₂", "m120", 1),
            ("6mm", "E₁", "2001", -2), ("6mm", "A₂", "m100", -1),
            ("-62m", "A₁″", "m001", -1), ("-62m", "A₁″", "2100", 1), ("-62m", "A₂′", "2100", -1),
            ("-62m", "A₂″", "m120", 1), ("-62m", "E′", "m001", 2), ("-62m", "E″", "m001", -2),
            ("6/mmm", "B₁g", "2120", 1), ("6/mmm", "B₁g", "2100", -1), ("6/mmm", "B₁u", "2120", 1),
            ("6/mmm", "B₁u", "m120", -1), ("6/mmm", "B₂u", "m120", 1), ("6/mmm", "E₁g", "2001", -2),
            ("6/mmm", "E₂u", "2001", 2), ("6/mmm", "E₂u", "-1", -2),
            ("23", "¹E", "3+111", w), ("23", "²E", "3+111", w^2), ("23", "T", "2001", -1),
            ("m-3", "¹Eg", "3+111", w), ("m-3", "¹Eu", "3+111", w), ("m-3", "¹Eu", "-3+111", -w), ("m-3", "Tu", "m001", 1),
            ("432", "A₂", "4+001", -1), ("432", "T₁", "4+001", 1), ("432", "T₂", "4+001", -1), ("432", "E", "4+001", 0),
            ("-43m", "A₂", "-4+001", -1), ("-43m", "T₁", "-4+001", 1), ("-43m", "T₂", "-4+001", -1),
            ("-43m", "T₁", "m110", -1), ("-43m", "T₂", "m110", 1),
            ("m-3m", "A₂g", "4+001", -1), ("m-3m", "T₁u", "4+001", 1), ("m-3m", "T₁u", "-1", -3),
            ("m-3m", "T₂g", "4+001", -1), ("m-3m", "T₂u", "m110", -1), ("m-3m", "T₁u", "m110", 1), ("m-3m", "A₂u", "-4+001", 1),
        ]
        @testset "$hm $name $element" for (hm, name, element, value) in expected
            psym = PointSymmetryDatabase.find3d(hm)
            @test isapprox(character(psym, name, element), value; atol=1E-8)
        end
    end

    @testset "characters 2D" begin
        expected = [
            ("2", "B", "2", -1), ("m", "A″", "m10", -1),
            ("2mm", "B₁", "m01", 1), ("2mm", "B₁", "m10", -1), ("2mm", "A₂", "m10", -1),
            ("4", "¹E", "4+", -im), ("4mm", "B₁", "m10", 1), ("4mm", "B₂", "m1-1", 1),
            ("3", "¹E", "3+", w^2), ("3m1", "A₂", "m10", -1), ("31m", "A₂", "m12", -1),
            ("6", "¹E₁", "3+001", w^2), ("6", "¹E₁", "6+001", -w), ("6", "¹E₂", "6+001", w),
            ("6mm", "B₁", "m10", 1), ("6mm", "B₂", "m12", 1), ("6mm", "E₁", "2", -2), ("6mm", "E₂", "2", 2),
        ]
        @testset "$hm $name $element" for (hm, name, element, value) in expected
            psym = PointSymmetryDatabase.find2d(hm)
            @test isapprox(character(psym, name, element), value; atol=1E-8)
        end
    end

    @testset "mulliken_symbol" begin
        # one dimension
        @test mulliken_symbol([hcat(1)], [1]) == "A"
        @test mulliken_symbol([hcat(1), hcat(-1)], [1, 1]) == "Ag"
        @test mulliken_symbol([hcat(1), hcat(-1)], [1, -1]) == "Au"

        # independent of the order of the operations, and of the choice of the lattice vectors
        psym = PointSymmetryDatabase.find3d("m-3m")
        names = irrep_names(psym)
        A = [0 1 1; 1 0 1; 1 1 0]     # twice the primitive vectors of the face-centred cubic lattice
        perm = reverse(1:group_order(psym))
        for i in 1:num_irreps(psym)
            characters = zeros(ComplexF64, group_order(psym))
            for (icls, cls) in enumerate(psym.conjugacy_classes)
                characters[cls] .= psym.character_table[i, icls]
            end
            matrices = psym.matrix_representations
            @test mulliken_symbol(matrices[perm], characters[perm]) == names[i]
            primitive = [Matrix{Int}(inv(Rational{Int}.(A)) * m * A) for m in matrices]
            @test mulliken_symbol(primitive, characters) == names[i]
        end

        @test_throws ArgumentError mulliken_symbol([[1 0; 0 1]], [1, 1])
        @test_throws ArgumentError mulliken_symbol([[1 1; 0 1]], [1])
        @test_throws ArgumentError mulliken_symbol([zeros(Int, 4, 4)], [1])
    end
end
