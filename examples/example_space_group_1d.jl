# # Space Group in 1D
#
# The chain has two sites per unit cell, at 0 and 1/4. The inversion centres are at the
# middle of the bonds, at 1/8 and 5/8, so the inversion is {-1 | 1/4}: x -> -x + 1/4.
#

using LatticeTools

unitcell = make_unitcell(reshape([1.0], 1, 1); SiteType=String)
addsite!(unitcell, "A", FractCoord([0.0]))
addsite!(unitcell, "B", FractCoord([0.25]))
lattice = make_lattice(unitcell, reshape([6], 1, 1))      # six unit cells, periodic

tsym = FiniteTranslationSymmetry(lattice)
inversion = SpaceOperation(reshape([-1], 1, 1), [1//4])   # Seitz form {M|t}: x -> M x + t
ssym = SpaceSymmetry(tsym, [inversion])

println("order of the group        : ", group_order(ssym))
println("coset representatives     : ", join(element_names(ssym)[1, :], "; "))
println("symmorphic in this setting: ", issymmorphic(ssym))
println()

# the operations as permutations of the twelve sites
ssymbed = embed(lattice, ssym)
println("inversion as a site permutation: ", element(ssymbed, 1, 2).permutation.map)
println()

# irreducible representations of the little group at each momentum
println("momentum   little co-group   irreps")
for ik in 1:group_order(tsym)
    k = tsym.fractional_momenta[ik]
    little = little_cogroup_elements(ssym, ik)
    names = [irrep_name(ssym, irrep) for irrep in little_irreps(ssym, ik)]
    println(rpad(string(k[1]), 11), rpad(join(element_names(ssym)[1, little], "; "), 18), join(names, " "))
end
println()

# momenta which are not related by the symmetry
irreducible = irreducible_momenta(ssym)
println("irreducible momenta: ", [k[1] for k in irreducible.momenta], " with weights ", irreducible.weights)

# each irrep component gives the operations and amplitudes of a symmetry sector
components = get_irrep_components(ssymbed)
println("number of symmetry sectors: ", length(components))
sector = components[2]
println("sector 2 has momentum ", fractional_momentum(sector)[1], " and uses ", length(get_irrep_iterator(sector)), " operations")
