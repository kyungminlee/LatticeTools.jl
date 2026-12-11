export identify_space_group
export space_group_number
export space_group_operations
export space_group_primitive_basis


# Functions provided by the package extension which is loaded together with Crystalline.jl:
# a named tuple `(identify=..., irrep_name=..., ...)`, or `nothing` when it is not loaded.
const _SPACE_GROUP_BACKEND = Ref{Any}(nothing)

function _space_group_backend()
    backend = _SPACE_GROUP_BACKEND[]
    if isnothing(backend)
        throw(ArgumentError(
            "the database of space groups is provided by Crystalline.jl. Load it with `using Crystalline`"
        ))
    end
    return backend
end


function _small_determinant(m::AbstractMatrix{<:Integer})
    d = size(m, 1)
    d == 1 && return Int(m[1, 1])
    d == 2 && return Int(m[1, 1] * m[2, 2] - m[1, 2] * m[2, 1])
    d == 3 && return _det3(m)
    throw(ArgumentError("dimension should be 1, 2, or 3"))
end


# Unimodular d×d integer matrices with entries in -bound:bound, together with their inverses.
# The identity is the first, the matrices of determinant +1 come before those of -1 (which are
# left out if `proper`), and those closer to the identity come earlier.
function _unimodular_candidates(d::Integer, bound::Integer; proper::Bool=false)
    identity = Matrix{Int}(LinearAlgebra.I, d, d)
    out = Tuple{Matrix{Int}, Matrix{Int}}[]
    for entries in Iterators.product(ntuple(_ -> -bound:bound, d * d)...)
        p = reshape(collect(Int, entries), d, d)
        determinant = _small_determinant(p)
        (determinant == 1 || (!proper && determinant == -1)) || continue
        push!(out, (p, Matrix{Int}(inv(Rational{Int}.(p)))))
    end
    sort!(out; by=((p, _),) -> (_small_determinant(p) != 1, sum(abs, p - identity), -vec(p)))
    return out
end


# Those of the candidates `(P, P⁻¹)` with { P W P⁻¹ : W in standard_matrices } == matrices
function _point_group_conjugators(
    matrices::AbstractVector{<:AbstractMatrix{<:Integer}},
    standard_matrices::AbstractVector{<:AbstractMatrix{<:Integer}},
    candidates::AbstractVector{Tuple{Matrix{Int}, Matrix{Int}}},
)
    length(matrices) == length(standard_matrices) || return Tuple{Matrix{Int}, Matrix{Int}}[]
    lookup = Set(Matrix{Int}(m) for m in matrices)
    return [
        (p, pinv) for (p, pinv) in candidates
        if all(w -> (p * w * pinv) in lookup, standard_matrices)
    ]
end


"""
    _find_space_group_setting(matrices, translations, standard_matrices, standard_translations, candidates)

Find the change of the basis `P` (one of `candidates`, a vector of `(P, P⁻¹)`) and of the
origin `c` which bring the space group with the coset representatives
`{standard_matrices[j] | standard_translations[j]}` to the one with
`{matrices[i] | translations[i]}`: a point with coordinates `x` in the former has `P x + c` in
the latter. Both are given in units of primitive lattice vectors, with one representative for
each point operation.

Return `(P, c)` of the first candidate for which `c` exists, with the lexicographically
smallest `c` in the unit cell, or `nothing`.
"""
function _find_space_group_setting(
    matrices::AbstractVector{<:AbstractMatrix{<:Integer}},
    translations::AbstractVector{<:AbstractVector{<:Rational}},
    standard_matrices::AbstractVector{<:AbstractMatrix{<:Integer}},
    standard_translations::AbstractVector{<:AbstractVector{<:Rational}},
    candidates::AbstractVector{Tuple{Matrix{Int}, Matrix{Int}}},
)
    n = length(matrices)
    (n == length(standard_matrices) && n > 0) || return nothing
    lookup = Dict(Matrix{Int}(m) => i for (i, m) in enumerate(matrices))
    length(lookup) == n || return nothing
    for (p, pinv) in candidates
        indices = [get(lookup, p * w * pinv, 0) for w in standard_matrices]
        (all(!iszero, indices) && allunique(indices)) || continue
        centers = _symmetry_centers(
            [Matrix{Int}(matrices[i]) for i in indices],
            [
                Vector{Rational{Int}}(translations[i] - p * w)
                for (i, w) in zip(indices, standard_translations)
            ],
        )
        isempty(centers) || return (p, first(centers))
    end
    return nothing
end


"""
    identify_space_group(sym::SpaceSymmetry)

Identify the type of the space group, and the transformation from its standard setting.
This needs the database of Crystalline.jl, and is available after `using Crystalline`.

Return a named tuple with

* `number`: number of the space group in the International Tables (1–230 in three dimensions,
  1–17 for the plane groups, 1–2 for the line groups)
* `symbol`: its Hermann-Mauguin symbol
* `transformation`, `origin`: matrix `Q` and vector `c` such that a point with the coordinates
  `x` in the standard (conventional) setting has the coordinates `Q x + c` in units of the
  lattice vectors of `sym`.

The standard setting is that of Crystalline.jl, i.e. of the Bilbao Crystallographic Server
(unique axis `b`, cell choice 1 for the monoclinic groups; hexagonal axes for the rhombohedral
groups; origin choice 2 for the centrosymmetric groups with two origin choices).

Several transformations bring a space group to its standard setting (they differ by the
normalizer of the group, e.g. the origin at a corner or at the centre of the unit cell of the
square lattice). The one chosen keeps the basis and the origin of `sym` when that is possible.
In three dimensions the transformation preserves the handedness of the basis, which
distinguishes the enantiomorphic pairs (e.g. P4₁ and P4₃) when the lattice vectors of `sym`
are right-handed.

The lattice of `sym` should be primitive: the representatives of `sym` should not contain
a translation by a fraction of a lattice vector.
"""
identify_space_group(sym::SpaceSymmetry) = _space_group_backend().identify(sym)
identify_space_group(sym::SpaceSymmetryEmbedding) = identify_space_group(sym.symmetry)


"""
    space_group_number(symbol::AbstractString, dimension::Integer)

Return the number in the International Tables of the space group with the Hermann-Mauguin
symbol `symbol`, e.g. 198 for `"P2₁3"` in three dimensions and 12 for `"p4gm"` in two.
This needs the database of Crystalline.jl, and is available after `using Crystalline`.

The symbols are the short symbols of the standard settings, as `identify_space_group` returns
them. Spaces, underscores, and the case of the letters are ignored, and a subscript can be
written as a digit: `"P2₁3"`, `"P 2_1 3"`, and `"P213"` are the same.
"""
function space_group_number(symbol::AbstractString, dimension::Integer)
    return _space_group_backend().number(symbol, dimension)
end


"""
    space_group_primitive_basis(number::Integer, dimension::Integer)
    space_group_primitive_basis(symbol::AbstractString, dimension::Integer)

Return the primitive lattice vectors of the standard setting of the space group, as the columns
of a rational matrix in units of the conventional lattice vectors. It is the identity for
a primitive (P) lattice.
This needs the database of Crystalline.jl, and is available after `using Crystalline`.
"""
function space_group_primitive_basis(number::Integer, dimension::Integer)
    return _space_group_backend().primitive_basis(number, dimension)
end

function space_group_primitive_basis(symbol::AbstractString, dimension::Integer)
    return space_group_primitive_basis(space_group_number(symbol, dimension), dimension)
end


"""
    space_group_operations(number::Integer, dimension::Integer)
    space_group_operations(symbol::AbstractString, dimension::Integer)

Return the operations of the space group with the number `number` of the International Tables
(or with the Hermann-Mauguin symbol `symbol`), one for each point operation, in its standard
setting. This needs the database of Crystalline.jl, and is available after `using Crystalline`.

The operations are `SpaceOperation{Int, Rational{Int}}` in units of the *primitive* lattice
vectors [`space_group_primitive_basis`](@ref) of the standard setting, so that they can be
used with a `FiniteTranslationSymmetry`. See [`identify_space_group`](@ref) for the standard
setting.
"""
function space_group_operations(number::Integer, dimension::Integer)
    return _space_group_backend().operations(number, dimension)::Vector{RationalSpaceOperation}
end

function space_group_operations(symbol::AbstractString, dimension::Integer)
    return space_group_operations(space_group_number(symbol, dimension), dimension)
end


"""
    SpaceSymmetry(normal::FiniteTranslationSymmetry, number::Integer)
    SpaceSymmetry(normal::FiniteTranslationSymmetry, symbol::AbstractString)

Construct the space symmetry of the lattice translations `normal` and the space group with
the number `number` of the International Tables (or with the Hermann-Mauguin symbol `symbol`),
in its standard setting. The dimension is that of `normal`.
This needs the database of Crystalline.jl, and is available after `using Crystalline`.

The lattice vectors of `normal` are the primitive lattice vectors
[`space_group_primitive_basis`](@ref) of the standard setting. The supercell should be
compatible with the point operations of the group.

```julia
using LatticeTools, Crystalline
tsym = FiniteTranslationSymmetry([2 0 0; 0 2 0; 0 0 2])
ssym = SpaceSymmetry(tsym, "P2₁3")      # the same as SpaceSymmetry(tsym, 198)
```
"""
function SpaceSymmetry(normal::FiniteTranslationSymmetry, number::Integer)
    return SpaceSymmetry(normal, space_group_operations(number, dimension(normal)))
end

function SpaceSymmetry(normal::FiniteTranslationSymmetry, symbol::AbstractString)
    return SpaceSymmetry(normal, space_group_operations(symbol, dimension(normal)))
end
