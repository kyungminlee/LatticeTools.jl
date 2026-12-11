# # Standard Names of Space Group Irreps
#
# With Crystalline.jl loaded, LatticeTools identifies the space group of a `SpaceSymmetry`
# among the 2 line groups, 17 plane groups and 230 space groups, and names the irreps of
# its little groups with the labels of the standard tables (Cracknell, Davies, Miller and
# Love; the same as those of ISOTROPY and of the Bilbao Crystallographic Server).
#
#   1. Shastry-Sutherland lattice, plane group p4gm
#   2. kagome lattice, plane group p6mm, with the origin at a site
#   3. diamond lattice, space group Fd-3m, with the primitive vectors of the fcc lattice
#

using LatticeTools
using Crystalline

function report(ssym::SpaceSymmetry)
    id = identify_space_group(ssym)
    println("  space group ", id.symbol, " (No. ", id.number, ")")
    println("  conventional basis vectors, in units of ours: ", [id.transformation[:, j] for j in axes(id.transformation, 2)])
    println("  origin of the standard setting: ", id.origin)
    println("  momentum            standard names   (Mulliken names)")
    irreducible = irreducible_momenta(ssym)
    for (k, ik) in zip(irreducible.momenta, irreducible.indices)
        irreps = little_irreps(ssym, ik; complete=false)
        standard = [irrep_name(ssym, irrep; notation=:cdml) for irrep in irreps]
        mulliken = [irrep_name(ssym, irrep) for irrep in irreps]
        println("  ", rpad(join(string.(k), ", "), 20), join(standard, " "), "   (", join(mulliken, " "), ")")
    end
    println()
end

# ## Shastry-Sutherland lattice
#
# The glides make the irreps at the zone boundary differ from those of a point group.
# The Mulliken names are then `#n`, while the standard names are those of the tables.

unitcell = make_unitcell([1.0 0.0; 0.0 1.0]; SiteType=String)
addsite!(unitcell, "A", FractCoord([0.2, 0.7]))
addsite!(unitcell, "B", FractCoord([0.8, 0.3]))
addsite!(unitcell, "C", FractCoord([0.3, 0.2]))
addsite!(unitcell, "D", FractCoord([0.7, 0.8]))
lattice = make_lattice(unitcell, [4 0; 0 4])
tsym = FiniteTranslationSymmetry(lattice)
p4gm = SpaceSymmetry(tsym, [PointOperation([0 -1; 1 0]), SpaceOperation([-1 0; 0 1], [1//2, 1//2])])
println("Shastry-Sutherland lattice")
report(p4gm)

# ## Kagome lattice, origin at a site
#
# The sixfold axis is at [1/2, 0]. The origin of the standard setting is found together
# with the group.

latticevectors = [1 -0.5; 0 0.5*sqrt(3.0)]
unitcell = make_unitcell(latticevectors; SiteType=String)
addsite!(unitcell, "A", FractCoord([0//1, 0//1]))
addsite!(unitcell, "B", FractCoord([0//1, 1//2]))
addsite!(unitcell, "C", FractCoord([1//2, 1//2]))
lattice = make_lattice(unitcell, [6 0; 0 6])
tsym = FiniteTranslationSymmetry(lattice)
c = [1//2, 0//1]
psym = PointSymmetryDatabase.find2d("6mm")
p6mm = SpaceSymmetry(tsym, [SpaceOperation(g.matrix, c - g.matrix * c) for g in generator_elements(psym)])
println("kagome lattice")
report(p6mm)

# ## Diamond lattice
#
# The lattice vectors are the primitive vectors of the fcc lattice, while the standard
# setting of Fd-3m is given with the cubic cell: the transformation is not unimodular.

a1, a2, a3 = [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]
unitcell = make_unitcell(hcat(a1, a2, a3); SiteType=String)
addsite!(unitcell, "A", FractCoord([0//1, 0//1, 0//1]))
addsite!(unitcell, "B", FractCoord([1//4, 1//4, 1//4]))
lattice = make_lattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
tsym = FiniteTranslationSymmetry(lattice)

# operations given in the cubic axes, converted to the primitive ones
cubic_to_primitive = inv(Rational{Int}.([0 1 1; 1 0 1; 1 1 0] .// 2))
primitive(w, t) = SpaceOperation(
    Matrix{Int}(cubic_to_primitive * w * inv(cubic_to_primitive)),
    cubic_to_primitive * Rational{Int}.(t),
)
fd3m = SpaceSymmetry(tsym, [
    primitive([0 -1 0; 1 0 0; 0 0 1], [1//4, 1//4, 1//4]),      # fourfold screw axis
    primitive([0 0 1; 1 0 0; 0 1 0], [0, 0, 0]),                # threefold axis along [111]
    primitive([-1 0 0; 0 -1 0; 0 0 -1], [1//4, 1//4, 1//4]),    # inversion about the centre of a bond
])
println("diamond lattice")
report(fd3m)
