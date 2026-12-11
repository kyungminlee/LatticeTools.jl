# News

## 0.13.9

* Twisted boundary conditions: `twist_momentum(x, twist)` returns the momentum `κ` of the
  twist `ψ(r + A_i) = cis(2π twist[i]) ψ(r)` of a supercell (shape matrix, `Hypercube`,
  `Lattice`, `FiniteTranslationSymmetry` or `SpaceSymmetry`), and `twisted_momenta(x, twist)`
  the momenta it allows, e.g. a shifted Monkhorst-Pack grid. With the amplitudes of the
  terms which move a particle by `d` multiplied by `cis(-2π κ⋅d)`, the boundary condition is
  periodic and the symmetries are used as they are.
* The labels of `irrep_name` with `notation=:cdml` are documented and tested to be the same
  for the momenta of a star, with the parameter of a line or a plane in `(-1/2, 1/2]`.

## 0.13.8

* `little_irreps` returns all the irreps of the little group at every momentum. The irreps
  which are not induced from a one-dimensional representation of a subgroup (R of P2₁3,
  Pa-3, P4₃32 and P4₁32) are found by decomposing the regular representation of the
  little group numerically, and get their standard labels (`irrep_name` with
  `notation=:cdml`) like the others.
  * `SpaceIrrep` has a new field `matrices`: the unitary matrices of the representatives of
    the little group, for every irrep.
  * `ismonomial(irrep)` tells whether the irrep is induced from a subgroup. For an irrep
    which is not, `get_irrep_iterator` returns all the operations of the little group with
    the diagonal matrix elements as amplitudes, which are of any norm.
  * The keyword argument `complete` of `little_irreps` and `get_irrep_components` is
    deprecated and ignored.

## 0.13.7

* A `SpaceSymmetry` can be constructed from the number of a space group in the International
  Tables or from its Hermann-Mauguin symbol: `SpaceSymmetry(tsym, 198)`,
  `SpaceSymmetry(tsym, "P2₁3")`. Like `identify_space_group`, this uses the database of
  Crystalline.jl (`using Crystalline`).
  * `space_group_operations(number_or_symbol, dimension)` returns the operations of the
    standard setting in units of its primitive lattice vectors,
    `space_group_primitive_basis(number_or_symbol, dimension)` those lattice vectors, and
    `space_group_number(symbol, dimension)` the number of a symbol.

## 0.13.6

* `normal ⋊ rest` and `rest ⋉ normal` for two `SymmetryEmbedding`s construct the
  `SymmorphicSymmetryEmbedding(normal, rest)`, as they do for symmetries.

## 0.13.5

* One name per function. `makeunitcell`, `makelattice`, `numirreps`, `numsites`, and
  `numorbitals` are the names to use. The aliases `make_unitcell`, `make_lattice`,
  `num_irreps`, `irrepcount`, `numsite`, `sitecount`, `numorbital`, and `orbitalcount` are
  deprecated and warn when called.

## 0.13.3

* `FractCoord` takes rational coordinates: `FractCoord([1//3, 2//3])` is a
  `FractCoord{Rational{Int}}`, while `FractCoord([0.5, 0.25])` is a `FractCoord{Float64}` as
  before. `isexact(fc)` tells which.
  * Arithmetic of rational coordinates is exact (with integer or rational matrices and
    vectors), and their comparison uses no tolerance. This includes `addsite!`,
    `findsiteindex`, `whichunitcell`, and `findsitemap`, so that the embedding of point and
    space symmetries is exact for a unit cell with rational coordinates.
  * The sites of the supercell of `make_lattice` are rational if those of the unit cell are.
  * A unit cell can have both kinds of sites. Lattice vectors and Cartesian coordinates
    remain floating point numbers.

## 0.13.2

* Crystalline.jl is a weak dependency. Once it is loaded (`using Crystalline`),
  * `identify_space_group(ssym)` identifies the space group of a `SpaceSymmetry` among
    the 2 line groups, 17 plane groups and 230 space groups, and returns its number, its
    Hermann-Mauguin symbol, and the change of the basis and of the origin from the
    standard setting. The search for the setting is done by LatticeTools.
  * `irrep_name(ssym, irrep; notation=:cdml)` and `irrep_name(component; notation=:cdml)`
    return the standard label of an irrep of the little group (`Γ₁⁺`, `X₁`, `M₅`, ...;
    Cracknell-Davies-Miller-Love, as in ISOTROPY and the Bilbao Crystallographic Server),
    including the irreps at the zone boundary of nonsymmorphic groups, which have no
    Mulliken symbol.
* New example: standard names of the irreps of p4gm, p6mm and Fd-3m.

## 0.13.1

* Standard names of the irreducible representations.
  `irrep_name(psym, i)` and `irrep_names(psym)` return the Mulliken symbols (`A₁g`, `B₂`,
  `E′`, `¹E₁u`, `T₂g`, ...) of the irreps of a `PointSymmetry`, with the conventions of
  the tables of the Bilbao Crystallographic Server. `mulliken_symbol(matrices, characters)`
  does the same for any crystallographic point group given by integer matrices.
* `irrep_name(ssym, irrep)` and `irrep_name(component)` name an irrep of the little group
  of a `SpaceSymmetry` by the Mulliken symbol of the corresponding irrep of the little
  co-group, for the point operations about `symmetry_center(ssym)`. Where there is no such
  correspondence (zone boundary of a nonsymmorphic group), the name is `#n`.
  `irrep_name` also accepts `IrrepComponent` of a point symmetry and
  `SymmorphicIrrepComponent`.

## 0.13.0

### New features

* `SpaceSymmetry`: a general space group of a finite periodic cluster, made of the
  lattice translations and one representative `{M|τ}` for each element of the point
  group. The representatives may have fractional translations: screw axes, glide planes,
  and point operations about a centre other than the origin. Constructed from generators,
  `SpaceSymmetry(tsym, [SpaceOperation(...), ...])`, from a `PointSymmetry`, or from a
  `SymmorphicSymmetry`. With `representatives`, `issymmorphic`, `elements`,
  `symmetry_product`, `group`, `generator_elements` and `iscompatible`.
* `embed(lattice, ::SpaceSymmetry)` returns a `SpaceSymmetryEmbedding` (the operations as
  site permutations). `embed(lattice, ::SpaceOperation)` and `findsitemap` accept
  operations with fractional translations.
* `little_cogroup_elements` and `little_irreps`: irreducible representations of the
  little group at each momentum, of any dimension, with exact phases. They are induced
  from one-dimensional representations of subgroups of the little group. Irreps which
  are not of this kind (for example at the R point of P2₁3) are not supported;
  `little_irreps` throws for such a momentum unless `complete=false`.
* `get_irrep_components(::SpaceSymmetry)` and `get_irrep_iterator(::SpaceIrrepComponent)`:
  the operations and amplitudes of the projector to each row of each irrep, in the same
  form as for the other irrep components.
* `monkhorst_pack`: Monkhorst-Pack and Γ-centred momentum grids.
  `irreducible_momenta`: the momenta of a grid, or of the cluster of a `SpaceSymmetry`,
  which are not related by the symmetry (optionally with time reversal), with their
  weights.
* `symmetry_product` of a symmetry accepts operations of different types.
* Examples `example_space_group_1d.jl`, `example_space_group_2d.jl` and
  `example_space_group_3d.jl`.

## 0.12.0

### Breaking changes

* `SpaceOperation` is now stored in the Seitz form `{M|t}`, the point operation `M`
  followed by the translation `t`.

  |              | 0.11                        | 0.12                      |
  |:-------------|:----------------------------|:--------------------------|
  | fields       | `matrix`, `displacement`    | `matrix`, `translation`   |
  | action       | `r -> M * (r + d)`          | `r -> M * r + t`          |
  | product      | `{M1*M2, inv(M2)*d1 + d2}`  | `{M1*M2 \| M1*t2 + t1}`   |
  | inverse      | `{inv(M), -M*d}`            | `{inv(M) \| -inv(M)*t}`   |
  | `SpaceOperation(point, translation)` | `point * translation` | `translation * point` |

  The same operation has `t = M * d`. The field `displacement` of `SpaceOperation` is
  renamed to `translation`, without an alias. (`TranslationOperation` keeps its field
  `displacement`.) The composition rule `(a * b)(r) == a(b(r))` and the action of
  products of `TranslationOperation` and `PointOperation` on coordinates are unchanged;
  only the stored representation and the meaning of the two-argument constructor differ.
  Code that constructs `SpaceOperation(matrix, vector)` or reads the second field needs
  to be updated.
* `embed(lattice, sop::SpaceOperation)` follows the new convention: it is
  `embed(lattice, TranslationOperation(t)) * embed(lattice, PointOperation(M))`.
* `SymmorphicSymmetry`: the elements and their order are unchanged (the element at
  `[i, j]` is the product of the `j`th point operation and the `i`th translation, the
  translation acting first), but each element is now stored as the canonical
  representative `{M|t}` with `t` wrapped into the supercell, which is what
  `symmetry_product` returns. Element names are in Seitz order,
  `{ <point> | <translation> }`, where the translation is the wrapped `t`. Before, they
  were `{ <translation> | <point> }` with the translation that acts first. For example,
  for a 4x4 square lattice with `4mm`, the product of the fourfold rotation and the
  translation `[1, 0]` was named `{ [1, 0] | 4<sup>+</sup> }` and is now
  `{ 4<sup>+</sup> | [0, 1] }`.
* `get_irrep_iterator(::SymmorphicIrrepComponent)` yields the same canonical
  representatives (translation wrapped into the supercell), so its operations are
  elements of the symmorphic symmetry.
* Removed `little_symmetry_iso` (deprecated, correctness was not guaranteed) and the
  unimplemented `LocalUnitary`.
* Removed the unused directory `src/Group` (a stale copy of code that lives in
  GroupTools).
* Requires GroupTools 0.7.2.

### New features

* `FiniteTranslationSymmetry` (and with it `make_lattice`, the symmetry embeddings,
  little groups and `SymmorphicSymmetry`) works in three and higher dimensions.
  `find_generators` used to throw for anything but 1D and 2D; it now uses
  `find_generators_diagonalize`, which diagonalizes the shape matrix over the integers.
  Generators in 1D and 2D are unchanged.
* `IdentityOperation` is available again (it had been commented out): a dimension-only
  identity that multiplies, compares, converts and promotes with `TranslationOperation`,
  `PointOperation` and `SpaceOperation`, and is an element of every translation and
  point symmetry of the same dimension.

### Bug fixes

* `little_symmetry` applied the group isomorphism between the little group and the
  database point group in the wrong direction, and threw for some subgroups of the
  three-dimensional point groups. With GroupTools 0.7.2 (whose `group_isomorphism`
  returns a verified isomorphism) it now returns a valid `PointSymmetry` for every
  subgroup of every two- and three-dimensional point group.
* `symmetry_canonize(::FiniteTranslationSymmetry)` threw for a `SpaceOperation`.
* `symmetry_product(::PointSymmetry)` threw; it now returns a `PointOperation`.
