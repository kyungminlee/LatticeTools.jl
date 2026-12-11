# # Space Groups in 3D and Monkhorst-Pack Grids
#
#   1. diamond, Fd-3m (No. 227), in the primitive cell of the fcc lattice
#   2. hexagonal close-packed, P6_3/mmc (No. 194)
#   3. P2_13 (No. 198), where some irreps cannot be constructed
#   4. Monkhorst-Pack grids reduced by the symmetry
#

using LatticeTools

# For each point operation, find the translation (among the candidates) with which it maps
# the crystal onto itself.
function find_space_operations(unitcell, matrices, translations)
    out = SpaceOperation{Int, Rational{Int}}[]
    for matrix in matrices
        for t in translations
            op = SpaceOperation(Matrix{Int}(matrix), Rational{Int}.(t))
            if !isnothing(findsitemap(unitcell, op))
                push!(out, op)
                break
            end
        end
    end
    return out
end

function report(ssym::SpaceSymmetry)
    println("  order of the group: ", group_order(ssym.normal), " translations x ", length(representatives(ssym)), " representatives")
    println("  representatives with a fractional translation: ", count(r -> !iszero(r.translation), representatives(ssym)))
    irreducible = irreducible_momenta(ssym)
    for (k, ik, weight) in zip(irreducible.momenta, irreducible.indices, irreducible.weights)
        little = little_cogroup_elements(ssym, ik)
        irreps = little_irreps(ssym, ik)
        dims = irrep_dimension.(irreps)
        names = [irrep_name(ssym, irrep) for irrep in irreps]
        println("  k = (", rpad(join(string.(k), ", ") * ")", 20), " little co-group of order ", rpad(length(little), 3), " irreps ", join(names, " "), " of dimension ", dims, "  (", weight, " in the star)")
    end
    println()
end

# ## Diamond

# primitive lattice vectors of the fcc lattice (columns), in units of the cubic cell
A = [0 1 1; 1 0 1; 1 1 0] .// 2
unitcell = makeunitcell(Float64.(A); SiteType=String)
addsite!(unitcell, "C1", FractCoord([0.0, 0.0, 0.0]))
addsite!(unitcell, "C2", FractCoord([0.25, 0.25, 0.25]))
lattice = makelattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
tsym = FiniteTranslationSymmetry(lattice)

# the 48 operations of m-3m in the primitive basis; 24 of them need the translation
# (1/4, 1/4, 1/4), which exchanges the two sublattices
m3m = PointSymmetryDatabase.find3d("m-3m")
matrices = [Matrix{Int}(inv(A) * g.matrix * A) for g in elements(m3m)]
operations = find_space_operations(unitcell, matrices, ([0, 0, 0], [1//4, 1//4, 1//4]))
diamond = SpaceSymmetry(tsym, operations)

println("diamond, Fd-3m, ", numsites(lattice.supercell), " sites")
report(diamond)
# The momenta of this cluster are Γ, the four L points and the three X points.
# At X, all the irreps are two-dimensional.

# ## Hexagonal close-packed

unitcell = makeunitcell([1.0 -0.5 0.0; 0.0 0.5*sqrt(3.0) 0.0; 0.0 0.0 1.633]; SiteType=String)
addsite!(unitcell, "A", FractCoord([1/3, 2/3, 1/4]))
addsite!(unitcell, "B", FractCoord([2/3, 1/3, 3/4]))
lattice = makelattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
tsym = FiniteTranslationSymmetry(lattice)

sixmmm = PointSymmetryDatabase.find3d("6/mmm")            # in the hexagonal basis
operations = find_space_operations(unitcell, [g.matrix for g in elements(sixmmm)], ([0, 0, 0], [0, 0, 1//2]))
hcp = SpaceSymmetry(tsym, operations)

println("hexagonal close-packed, P6_3/mmc, ", numsites(lattice.supercell), " sites")
report(hcp)
# At A = (0, 0, 1/2) the irreps have dimensions 2, 2 and 4.

# ## P2_13

x = 0.1
unitcell = makeunitcell([1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]; SiteType=String)
addsite!(unitcell, "S1", FractCoord([x, x, x]))
addsite!(unitcell, "S2", FractCoord([0.5 - x, 1 - x, x + 0.5]))
addsite!(unitcell, "S3", FractCoord([1 - x, x + 0.5, 0.5 - x]))
addsite!(unitcell, "S4", FractCoord([x + 0.5, 0.5 - x, 1 - x]))
lattice = makelattice(unitcell, [2 0 0; 0 2 0; 0 0 2])
tsym = FiniteTranslationSymmetry(lattice)
p213 = SpaceSymmetry(tsym, [
    PointOperation([0 0 1; 1 0 0; 0 1 0]),                              # threefold axis along [111]
    SpaceOperation([-1 0 0; 0 -1 0; 0 0 1], [1//2, 0//1, 1//2]),        # twofold screw axis
])

println("P2_13, ", numsites(lattice.supercell), " sites")
# Most irreps are induced from one-dimensional representations of subgroups of the little
# group. At R = (1/2, 1/2, 1/2) of P2_13 no irrep is of this kind (`ismonomial`): the three
# two-dimensional irreps are found by decomposing the regular representation.
report(p213)
for irrep in little_irreps(p213, findfirst(==([1//2, 1//2, 1//2]), tsym.fractional_momenta))
    println("  R: dimension ", irrep_dimension(irrep), ", monomial: ", ismonomial(irrep), ", characters ", round.(irrep.characters; digits=3))
end
println()

# ## Monkhorst-Pack grids

# momenta in units of the reciprocal lattice vectors of the primitive cell
for (name, grid) in [
    ("4x4x4 Monkhorst-Pack", monkhorst_pack(4, 4, 4)),
    ("4x4x4 Γ-centred     ", monkhorst_pack(4, 4, 4; gamma_centered=true)),
]
    reduced = irreducible_momenta(diamond, grid)
    reduced_tr = irreducible_momenta(diamond, grid; time_reversal=true)
    println(name, " grid for diamond: ", length(grid), " points, ", length(reduced.momenta), " irreducible")
    println("  weights: ", reduced.weights)
    println("  with time reversal: ", length(reduced_tr.momenta), " irreducible")
end
