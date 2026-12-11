using Test
using LatticeTools


@testset "FractCoord" begin
    @testset "Explicit Construction" begin
        fractcoord = FractCoord([-2, 1], [0.8, 0.5])
        @test fractcoord.whole == [-2, 1]
        @test fractcoord.fraction == [0.8, 0.5]
    end

    @testset "Construction by Raw" begin
        fractcoord = FractCoord([-1.2, 1.5])
        @test fractcoord.whole == [-2, 1]
        @test isapprox(fractcoord.fraction, [0.8, 0.5])
    end

    @testset "Zero Construction" begin
        fractcoord = FractCoord(2)
        @test fractcoord.whole == [0,0]
        @test fractcoord.fraction == [0.0, 0.0]
    end

    @testset "methods" begin
        fractcoord = FractCoord([-2, 1], [0.8, 0.5])
        @test dimension(fractcoord) == 2
    end

    @testset "failures" begin
        @test_throws ArgumentError FractCoord(-1)
        @test_throws ArgumentError FractCoord(0)
        @test_throws ArgumentError FractCoord([-1, 1], [0.0])
        @test_throws ArgumentError FractCoord([-1, 1], [1.0, 2.0])
        @test_throws ArgumentError FractCoord([-1, 1], [0.0, 0.0]; tol=-1)
    end

    @testset "isapprox" begin
        fractcoord1 = FractCoord([-2, 1], [0.8, 0.5])
        fractcoord2 = FractCoord([-2, 1], [0.8, 0.5 + 1E-10])
        fractcoord3 = FractCoord([-1, 1], [0.8, 0.5])
        fractcoord4 = FractCoord([-1, 1], [0.8, 0.5+1E-2])

        @test isapprox(fractcoord1, fractcoord2)
        @test !isapprox(fractcoord1, fractcoord3)
        @test !isapprox(fractcoord1, fractcoord4)
    end

    @testset "round" begin
        fractcoord1 = FractCoord([1, 0], [0.0, 0.0])
        fractcoord2 = FractCoord([0, 0], [1.0-1E-12, 0.0]; tol=1E-6)
        @test isapprox(fractcoord1, fractcoord2)
    end

    @testset "Operators" begin
        lvs = [0.5 0.0; 0.0 1.0]
        fc1 = FractCoord([-2, 1], [0.8, 0.5])
        fc2 = FractCoord([1, 2], [0.1, 0.8])
        w = [3, 1]
        @test (+fc1) == fc1
        @test isapprox(+fc1, fc1)
        @test isapprox(-fc1, FractCoord([1, -2], [ 0.2, 0.5]))
        @test isapprox(fc1 + fc2, FractCoord([-1, 4], [0.9, 0.3]))
        @test isapprox(fc1 - fc2, FractCoord([-3, -2], [0.7, 0.7]))
        @test isapprox(fc1 + w, FractCoord([1, 2], [0.8, 0.5]))
        @test isapprox(fc1 - w, FractCoord([-5, 0], [0.8, 0.5]))
    end

    @testset "show" begin
        fc1 = FractCoord([-2, 1], [0.8, 0.5])
        s = string(fc1)
        @test string(fc1) == "FractCoord([-2, 1] + [0.8, 0.5])"
    end

    @testset "fract2carte exceptions" begin
        fc = FractCoord([-2, 1], [0.8, 0.5])

        @test_throws ArgumentError fract2carte([0.5 0.0;], fc)
        @test_throws ArgumentError fract2carte([0.5 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0], fc)
    end

    @testset "fract2carte/carte2fract" begin
        latticevectors = [0.5 0.0; 0.0 1.0]
        rawfractcoord = [-1.2, 1.5]

        correctfractcoord = FractCoord([-2, 1], [0.8, 0.5])
        correctcartecoord = [-0.6, 1.5]

        fractcoord = FractCoord(rawfractcoord)
        cartecoord = fract2carte(latticevectors, fractcoord)
        newfractcoord = carte2fract(latticevectors, cartecoord)
        @test isapprox(fractcoord, correctfractcoord)
        @test isapprox(cartecoord, correctcartecoord)
        @test isapprox(newfractcoord, correctfractcoord)

        @testset "tolerance" begin
            fc1 = carte2fract(latticevectors, [0.5 - 1E-9, 1.0])
            fc2 = carte2fract(latticevectors, [0.5 - 1E-9, 1.0]; tol=0.0)
            @test fc1.whole == [1, 1]
            @test isapprox(fc1.fraction, [0.0, 0.0])
            @test fc2.whole == [0, 1]
            @test isapprox(fc2.fraction, [1.0, 0.0])
        end
    end

    @testset "multiplication" begin
        fc = FractCoord([-2, 1], [0.8, 0.5])
        @test isapprox(FractCoord([1, -2], [0.5, 0.8]), [0 1; 1 0] * fc)
    end

    @testset "rational" begin
        fc = FractCoord([1//3, 5//3])
        @test fc isa FractCoord{Rational{Int}}
        @test isexact(fc)
        @test !isexact(FractCoord([0.5, 0.5]))
        @test fc.whole == [0, 1]
        @test fc.fraction == [1//3, 2//3]
        @test FractCoord([0, 1], [1//3, 2//3]) == fc
        @test hash(FractCoord([0, 1], [1//3, 2//3])) == hash(fc)
        @test FractCoord([1, 2]) isa FractCoord{Float64}
        @test FractCoord([0.5, 0.25]) isa FractCoord{Float64}
        @test FractCoord(2) isa FractCoord{Float64}
        @test FractCoord{Rational{Int}}(2) == FractCoord([0//1, 0//1])
        @test FractCoord{Rational{Int}}([1, 2]) isa FractCoord{Rational{Int}}
        @test_throws ArgumentError FractCoord([0, 0], [1//1, 0//1])
        @test_throws ArgumentError FractCoord([0, 0], [-1//3, 0//1])
        @test_throws ArgumentError FractCoord{Rational{Int}}([0.5, 0.5])

        @testset "arithmetic" begin
            @test fc + fc == FractCoord([2//3, 10//3])
            @test fc - FractCoord([2//3, 0//1]) == FractCoord([-1//3, 5//3])
            @test -fc == FractCoord([-1//3, -5//3])
            @test fc + [1, -1] == FractCoord([4//3, 2//3])
            @test fc - [1, -1] == FractCoord([-2//3, 8//3])
            @test [0 -1; 1 -1] * fc == FractCoord([-5//3, -4//3])
            @test [1//2 0; 0 1//2] * fc == FractCoord([1//6, 5//6])
            @test (fc + FractCoord([0.5, 0.5])) isa FractCoord{Float64}
            @test ([0.5 0; 0 0.5] * fc) isa FractCoord{Float64}
            # threefold rotation, three times, exactly
            c3 = [0 -1; 1 -1]
            @test c3 * (c3 * (c3 * fc)) == fc
        end

        @testset "comparison" begin
            @test isapprox(fc, FractCoord([1//3, 5//3]))
            # exact between rational coordinates, whatever the tolerance
            @test !isapprox(fc, FractCoord([1//3 + 1//10^12, 5//3]); atol=1E-6)
            # with tolerance if one of them is not
            @test isapprox(fc, FractCoord([1/3, 5/3]))
            @test !isapprox(fc, FractCoord([1/3 + 1E-3, 5/3]))
        end

        @testset "conversion" begin
            @test FractCoord{Float64}(fc) isa FractCoord{Float64}
            @test isapprox(FractCoord{Float64}(fc), fc)
            @test convert(FractCoord{Float64}, fc) isa FractCoord{Float64}
            @test FractCoord{Rational{Int}}(fc) === fc
            @test_throws ArgumentError FractCoord{Rational{Int}}(FractCoord([0.5, 0.5]))
            latticevectors = [1.0 -0.5; 0.0 0.5]
            @test fract2carte(latticevectors, FractCoord([1//2, 3//2])) ≈ [-0.25, 0.75]
        end
    end

end
