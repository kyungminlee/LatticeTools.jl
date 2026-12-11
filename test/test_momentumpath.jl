using Test
using LatticeTools

@testset "linpath" begin
    @test_throws DimensionMismatch linpath([0.0, 1.0], [0.0, 1.0, 2.0])
    @test_throws ArgumentError linpath([0.0, 1.0])

    r = linpath([0.0, 0.0], [1.0, 0.0], [1.0, 1.0])
    @test size(r) == (2, 100*2+1)
    @test r[1,:] ≈ vcat(0:0.01:0.99, [1.0 for i in 1:100], [1.0])
    @test r[2,:] ≈ vcat([0.0 for i in 1:100], 0:0.01:0.99, [1.0])

    r = linpath([0.0, 0.0], [1.0, 0.0], [1.0, 1.0]; nseg=10)
    @test size(r) == (2, 10*2+1)
    @test r[1,:] ≈ vcat(0:0.1:0.9, [1.0 for i in 1:10], [1.0])
    @test r[2,:] ≈ vcat([0.0 for i in 1:10], 0:0.1:0.9, [1.0])
end

@testset "momentumpath" begin
    unitcell = makeunitcell([2.0 0.0; 0.0 1.0]; SiteType=String)
    addsite!(unitcell, "A", FractCoord([0, 0], [0.0, 0.0]))
    anchorpoints = [[0, 0], [1//2, 0], [1//2, 1//2]]

    r = momentumpath(unitcell, anchorpoints)
    @test size(r) == (2, 100*2+1)
    @test r[:, 1] ≈ [0.0, 0.0]
    @test r[:, 101] ≈ [π/2, 0.0]
    @test r[:, end] ≈ [π/2, π]

    r = momentumpath(unitcell, anchorpoints; nseg=10)
    @test size(r) == (2, 10*2+1)
    @test r[1, :] ≈ vcat((0:0.1:0.9) .* (π/2), [π/2 for i in 1:10], [π/2])
    @test r[2, :] ≈ vcat([0.0 for i in 1:10], (0:0.1:0.9) .* π, [π])
    @test r == linpath([0.0, 0.0], [π/2, 0.0], [π/2, π]; nseg=10)

    @test_throws ArgumentError momentumpath(unitcell, [[0, 0]]; nseg=10)
end
