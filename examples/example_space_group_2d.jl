# # Space Groups in 2D
#
#   1. Shastry-Sutherland lattice, wallpaper group p4gm (nonsymmorphic: glide planes)
#   2. kagome lattice, wallpaper group p6mm, with the sixfold axis at the origin and with
#      the origin moved to a site
#

using LatticeTools

function report(ssym::SpaceSymmetry)
    tsym = ssym.normal
    println("  order of the group: ", group_order(tsym), " translations x ", length(representatives(ssym)), " representatives")
    println("  symmorphic in this setting: ", issymmorphic(ssym))
    println("  representatives: ", join(element_names(ssym)[1, :], "; "))
    println("  momentum       size of the little co-group, irreps")
    irreducible = irreducible_momenta(ssym)
    for (k, ik, weight) in zip(irreducible.momenta, irreducible.indices, irreducible.weights)
        little = little_cogroup_elements(ssym, ik)
        ## Mulliken symbols of the irreps of the little co-group, for the point operations about
        ## the centre of the symmetry. `#n` when there is no such correspondence.
        names = [irrep_name(ssym, irrep) for irrep in little_irreps(ssym, ik)]
        println("  ", rpad(join(string.(k), ", "), 15), rpad(length(little), 4), join(names, " "), "   (", weight, " in the star)")
    end
    println()
end

# ## Shastry-Sutherland lattice: Wyckoff position 4c of p4gm

x = 0.2
unitcell = make_unitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
addsite!(unitcell, "A", FractCoord([x, x + 0.5]))
addsite!(unitcell, "B", FractCoord([1 - x, 0.5 - x]))
addsite!(unitcell, "C", FractCoord([0.5 - x, x]))
addsite!(unitcell, "D", FractCoord([x + 0.5, 1 - x]))
lattice = make_lattice(unitcell, [4 0; 0 4])
tsym = FiniteTranslationSymmetry(lattice)

rotation = PointOperation([0 -1; 1 0])                     # fourfold axis at the origin
glide = SpaceOperation([-1 0; 0 1], [1//2, 1//2])          # (x, y) -> (-x + 1/2, y + 1/2)
p4gm = SpaceSymmetry(tsym, [rotation, glide])

println("Shastry-Sutherland lattice, p4gm, ", numsite(lattice.supercell), " sites")
report(p4gm)
# At X = (1/2, 0) the only irrep is two-dimensional: a degeneracy forced by the glide.

p4gm_embedding = embed(lattice, p4gm)
println("  the glide permutes the sites of the first unit cell as ", element(p4gm_embedding, 1, findfirst(==(glide), representatives(p4gm))).permutation.map[1:4])
println()

# ## Kagome lattice

latticevectors = [1 -0.5; 0 0.5*sqrt(3.0)]
psym = PointSymmetryDatabase.find2d("6mm")

# sixfold axis (centre of a hexagon) at the origin
unitcell = make_unitcell(latticevectors; SiteType=String)
addsite!(unitcell, "A", FractCoord([0.5, 0.0]))
addsite!(unitcell, "B", FractCoord([0.5, 0.5]))
addsite!(unitcell, "C", FractCoord([0.0, 0.5]))
lattice = make_lattice(unitcell, [4 -2; 2 2])              # twelve unit cells
tsym = FiniteTranslationSymmetry(lattice)
p6mm = SpaceSymmetry(tsym, psym)

println("kagome lattice, p6mm, sixfold axis at the origin, ", numsite(lattice.supercell), " sites")
report(p6mm)

# the same lattice with the origin at site A: the sixfold axis is now at c = [1/2, 0], and
# the point operation M about c is {M | c - M c}
unitcell_shifted = make_unitcell(latticevectors; SiteType=String)
addsite!(unitcell_shifted, "A", FractCoord([0.0, 0.0]))
addsite!(unitcell_shifted, "B", FractCoord([0.0, 0.5]))
addsite!(unitcell_shifted, "C", FractCoord([0.5, 0.5]))
lattice_shifted = make_lattice(unitcell_shifted, [4 -2; 2 2])
c = [1//2, 0//1]
generators = [SpaceOperation(g.matrix, c - g.matrix * c) for g in generator_elements(psym)]
p6mm_shifted = SpaceSymmetry(tsym, generators)

println("kagome lattice, p6mm, origin at a site")
report(p6mm_shifted)
println("  compatible with the shifted lattice : ", iscompatible(lattice_shifted, p6mm_shifted))
println("  compatible with the original lattice: ", iscompatible(lattice, p6mm_shifted))
