# News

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
