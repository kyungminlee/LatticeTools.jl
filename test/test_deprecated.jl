using Test
using LatticeTools

@testset "deprecated aliases" begin
    uc = @test_deprecated make_unitcell(1.0; SiteType=String)
    addsite!(uc, "A", FractCoord([0], [0.0]))
    @test uc isa UnitCell
    lat = @test_deprecated make_lattice(uc, 4)
    @test numsites(lat.supercell) == 4
    tsym = FiniteTranslationSymmetry(lat)
    @test (@test_deprecated num_irreps(tsym)) == numirreps(tsym) == 4
    @test (@test_deprecated irrepcount(tsym)) == 4
    @test (@test_deprecated numsite(uc)) == 1
    @test (@test_deprecated sitecount(uc)) == 1
    addorbital!(uc, "a1", 1)
    @test (@test_deprecated numorbital(uc)) == 1
    @test (@test_deprecated orbitalcount(uc)) == 1
end
