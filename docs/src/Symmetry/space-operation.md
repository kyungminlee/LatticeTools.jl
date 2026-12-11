# Symmetry Operations

[`AbstractSpaceSymmetryOperation{S}`](@ref) represent spatial symmetry,
including translation, and point operation, and the combination of the two.
Here `S` is the type for the coordinates.

```@setup tbl
using LatticeTools
```


## Translation Operation

The type [`TranslationOperation{S}`](@ref) represents translation operation
on the space of coordinates of type `S`.

A translation operation can be of integer type or non-integer type.
```@repl tbl
TranslationOperation([1, 2])
TranslationOperation([0.5, 0.0, 0.5])
TranslationOperation([1//2, 3//4])
```
On a lattice system with discrete translation symmetry, it is convenient to use
integer translations of type [`TranslationOperation{Int}`](@ref),
which represent lattice translations.

A translation operation can be applied to coordinates
```@repl tbl
t = TranslationOperation([1, 2])
t([3, 4])
apply_operation(t, [5, 6])
```


## Point Operation

Point operation is represented by the type [`PointOperation{S}`](@ref),
which includes rotation, inversion, and mirror operations.
A lattice system where lattice vectors are not orthogonal,
the matrix of the point operation need not be an orthogonal matrix.
For example, a sixfold rotation on a triangular Bravais lattice
may be written as the following

![Sixfold rotation](rotation.png)

```@repl tbl
p = PointOperation([1 -1; 1 0])
p([1, 0])
p([0, 1])
```

```@repl tbl
p = PointOperation([0 1; 1 0])
p([2, 5])
```


## Space Operation

The type [`SpaceOperation{Tp, Tt}`](@ref) combines a point operation and a translation.
It is written in the Seitz form ``\{ M | t \}``, which acts on a coordinate ``r`` as

```math
\{ M | t \}: r \mapsto M r + t ,
```

i.e. the point operation ``M`` is applied first, and the translation ``t`` after it.
The fields are `matrix` (``M``) and `translation` (``t``).

```@repl tbl
s = SpaceOperation([1 -1; 1 0], [1, 0])
s.matrix
s.translation
s([1, 0])
```

`SpaceOperation(point, translation)` is the same operation as `translation * point`:

```@repl tbl
p = PointOperation([1 -1; 1 0])
t = TranslationOperation([1, 0])
SpaceOperation(p, t) == t * p
```

Products are compositions of maps: `(a * b)(r) == a(b(r))`. In the Seitz form,

```math
\{ M_1 | t_1 \} \{ M_2 | t_2 \} = \{ M_1 M_2 | M_1 t_2 + t_1 \},
\qquad
\{ M | t \}^{-1} = \{ M^{-1} | - M^{-1} t \} .
```

Therefore a point operation and a translation do not commute in general:

```@repl tbl
t * p
p * t
(p * t)([1, 0]) == p(t([1, 0]))
inv(t * p)
```

The elements of a [`SymmorphicSymmetry`](@ref) are stored in this form, with the
translation wrapped into the supercell, and are named `{ <point> | <translation> }`.
