export monkhorst_pack
export irreducible_momenta
export twist_momentum
export twisted_momenta


"""
    monkhorst_pack(sizes::AbstractVector{<:Integer}; shift=zeros(Int, length(sizes)))
    monkhorst_pack(sizes::Integer...; shift)

Return the Monkhorst-Pack grid of momenta, in units of the reciprocal lattice vectors:

```math
k_i = \\frac{2 r_i - q_i - 1}{2 q_i} + \\frac{s_i}{q_i}, \\quad r_i = 1, \\ldots, q_i
```

where `q = sizes` and `s = shift` (in units of the grid spacing; `shift = 0` is the grid of
Monkhorst and Pack, which contains the Γ point only for odd `q_i`). The momenta are exact
(`Vector{Rational{Int}}`) if the shift is integer or rational. The first index runs fastest.

Use `gamma_centered=true` for the grid `k_i = (r_i - 1) / q_i + s_i / q_i`, which
always contains the Γ point.

# Example
```jldoctest
julia> using LatticeTools

julia> monkhorst_pack(2, 2)
4-element Vector{Vector{Rational{Int64}}}:
 [-1//4, -1//4]
 [1//4, -1//4]
 [-1//4, 1//4]
 [1//4, 1//4]
```
"""
function monkhorst_pack(
    sizes::AbstractVector{<:Integer};
    shift::AbstractVector{<:Real}=zeros(Int, length(sizes)),
    gamma_centered::Bool=false,
)
    if any(x -> x <= 0, sizes)
        throw(ArgumentError("sizes should be positive"))
    elseif length(shift) != length(sizes)
        throw(DimensionMismatch("sizes and shift should have the same length"))
    end
    S = eltype(shift) <: Union{Integer, Rational} ? Rational{Int} : Float64
    coordinate(r, q, s) = gamma_centered ? (r - 1 + s) / S(q) : (2 * r - q - 1 + 2 * s) / S(2 * q)
    return vec([
        S[coordinate(r, q, s) for (r, q, s) in zip(rs, sizes, shift)]
        for rs in Iterators.product((1:q for q in sizes)...)
    ])
end

monkhorst_pack(sizes::Integer...; kwargs...) = monkhorst_pack(collect(sizes); kwargs...)


_point_matrix(op::AbstractMatrix{<:Integer}) = op
_point_matrix(op::PointOperation{<:Integer}) = op.matrix
_point_matrix(op::SpaceOperation{<:Integer, <:Real}) = op.matrix
_point_matrix(op::TranslationOperation) = Matrix{Int}(LinearAlgebra.I, dimension(op), dimension(op))
_point_matrix(op::IdentityOperation) = Matrix{Int}(LinearAlgebra.I, dimension(op), dimension(op))


"""
    irreducible_momenta(operations, momenta; time_reversal=false, tol=√eps)

Reduce the `momenta` (in units of the reciprocal lattice vectors) by the symmetry
`operations`. `operations` can be a [`PointSymmetry`](@ref), a [`SpaceSymmetry`](@ref),
a `SymmorphicSymmetry`, or a collection of operations or integer matrices in units of the
lattice vectors. Only their point parts matter: `{M|t}` maps the momentum `k` to
`transpose(inv(M)) * k`. With `time_reversal`, `k` and `-k` are also equivalent.
Momenta which differ by a reciprocal lattice vector are equivalent.

Return a named tuple with
* `momenta`: the irreducible momenta (the first of each set of equivalent momenta)
* `indices`: their indices in the given `momenta`
* `weights`: the number of the given momenta equivalent to each irreducible one
* `mapping`: for every given momentum, the position of its irreducible momentum in `indices`

The set of `momenta` does not need to be closed under the operations; images outside of
the set are ignored.

# Example
```jldoctest
julia> using LatticeTools

julia> psym = PointSymmetryDatabase.find2d("4mm");

julia> r = irreducible_momenta(psym, monkhorst_pack(4, 4));

julia> r.momenta
3-element Vector{Vector{Rational{Int64}}}:
 [-3//8, -3//8]
 [-1//8, -3//8]
 [-1//8, -1//8]

julia> r.weights
3-element Vector{Int64}:
 4
 8
 4
```
"""
function irreducible_momenta(
    operations::AbstractVector,
    momenta::AbstractVector{<:AbstractVector{<:Real}};
    time_reversal::Bool=false,
    tol::Real=sqrt(eps(Float64)),
)
    matrices = unique!([Matrix{Int}(_point_matrix(op)) for op in operations])
    # k -> transpose(inv(M)) k. The set of M is a group, so that using transpose(M) instead
    # gives the same orbits.
    actions = [transpose(m) for m in matrices]
    exact = all(k -> eltype(k) <: Union{Integer, Rational}, momenta)
    scale = round(Int, 1 / tol)
    key(k) = exact ? mod.(k, 1) : mod.(round.(Int, mod.(k, 1) .* scale), scale)
    lookup = Dict{Any, Int}()
    for (i, k) in enumerate(momenta)
        get!(lookup, key(k), i)
    end
    mapping = zeros(Int, length(momenta))
    indices = Int[]
    weights = Int[]
    for (i, k) in enumerate(momenta)
        mapping[i] != 0 && continue
        push!(indices, i)
        push!(weights, 0)
        for a in actions, s in (time_reversal ? (1, -1) : (1,))
            kp = key(s * (a * k))
            # all the momenta with the same key
            j = get(lookup, kp, 0)
            j == 0 && continue
            for (l, kl) in enumerate(momenta)
                if mapping[l] == 0 && (l == j || key(kl) == kp)
                    mapping[l] = length(indices)
                    weights[end] += 1
                end
            end
        end
        if mapping[i] == 0  # no operation at all
            mapping[i] = length(indices)
            weights[end] += 1
        end
    end
    return (momenta=momenta[indices], indices=indices, weights=weights, mapping=mapping)
end

function irreducible_momenta(sym::PointSymmetry, momenta::AbstractVector{<:AbstractVector{<:Real}}; kwargs...)
    return irreducible_momenta(elements(sym), momenta; kwargs...)
end

function irreducible_momenta(sym::SpaceSymmetry, momenta::AbstractVector{<:AbstractVector{<:Real}}; kwargs...)
    return irreducible_momenta(sym.representatives, momenta; kwargs...)
end

function irreducible_momenta(sym::SymmorphicSymmetry, momenta::AbstractVector{<:AbstractVector{<:Real}}; kwargs...)
    return irreducible_momenta(sym.rest, momenta; kwargs...)
end

"""
    irreducible_momenta(sym::SpaceSymmetry; time_reversal=false)

Reduce the momenta of the finite lattice (the `fractional_momenta` of the lattice
translations of `sym`) by the space symmetry. Irrep components at equivalent momenta have
the same spectrum, so that it is enough to compute those at the irreducible ones.
"""
function irreducible_momenta(sym::SpaceSymmetry; kwargs...)
    return irreducible_momenta(sym.representatives, sym.normal.fractional_momenta; kwargs...)
end


"""
    twist_momentum(shape::AbstractMatrix{<:Integer}, twist)
    twist_momentum(x, twist)

Return the momentum `κ`, in units of the reciprocal lattice vectors, of the twisted boundary
condition

    ψ(r + A_i) = cis(2π twist[i]) ψ(r)

where `A_i = shape[:, i]` are the vectors of the supercell in units of the lattice vectors:
`κ ⋅ A_i = twist[i]`. `x` can be a [`Hypercube`](@ref), a [`Lattice`](@ref), a
[`FiniteTranslationSymmetry`](@ref) or a [`SpaceSymmetry`](@ref). `κ` is exact
(`Vector{Rational{Int}}`) if the twist is integer or rational.

The twist can be removed from the boundary with the gauge transformation
`ψ(r) = cis(2π κ⋅r) φ(r)`, where `φ` is periodic. In this gauge the boundary condition is
periodic, the lattice translations are the symmetries as they are without the twist, and
every term of the Hamiltonian which moves a particle by the displacement `d` (in units of
the lattice vectors) has its amplitude multiplied by `cis(-2π κ⋅d)`. A sector of the momentum
`k` of the [`FiniteTranslationSymmetry`](@ref) then contains the states of the crystal
momentum `k + N κ`, where `N` is the number of particles ([`twisted_momenta`](@ref)).

A point operation `M` remains a symmetry in this gauge only if it leaves `κ` invariant:
`transpose(inv(M)) * κ == κ`. Operations which leave `κ` invariant only up to a momentum of
the finite lattice (e.g. the inversion with a twist of one half) need to be combined with a
gauge transformation, and can not be used as a [`SpaceSymmetry`](@ref).
QuantumHamiltonian builds these combined operations (`twisted_point_operations`,
`twisted_little_group_elements`, and `twisted_irrep_iterator`).

# Example
```jldoctest
julia> using LatticeTools

julia> twist_momentum([4 0; 0 4], [1//2, 0])
2-element Vector{Rational{Int64}}:
 1//8
  0
```
"""
function twist_momentum(shape::AbstractMatrix{<:Integer}, twist::AbstractVector{<:Real})
    LinearAlgebra.checksquare(shape)
    if length(twist) != size(shape, 1)
        throw(DimensionMismatch("shape and twist should have the same dimension"))
    end
    inverse = Matrix{Rational{Int}}(LinearAlgebraX.invx(shape))
    if eltype(twist) <: Union{Integer, Rational}
        return transpose(inverse) * Vector{Rational{Int}}(twist)
    else
        return transpose(inverse) * Vector{Float64}(twist)
    end
end

twist_momentum(hypercube::Hypercube, twist::AbstractVector{<:Real}) = twist_momentum(hypercube.shape_matrix, twist)
twist_momentum(lattice::Lattice, twist::AbstractVector{<:Real}) = twist_momentum(lattice.hypercube, twist)
twist_momentum(sym::FiniteTranslationSymmetry, twist::AbstractVector{<:Real}) = twist_momentum(sym.hypercube, twist)
twist_momentum(sym::SpaceSymmetry, twist::AbstractVector{<:Real}) = twist_momentum(sym.normal, twist)


"""
    twisted_momenta(x, twist)

Return the momenta allowed by the twisted boundary condition
`ψ(r + A_i) = cis(2π twist[i]) ψ(r)`, in units of the reciprocal lattice vectors: the
momenta of the finite lattice shifted by [`twist_momentum`](@ref), in the order of
`fractional_momenta`. `x` can be a [`FiniteTranslationSymmetry`](@ref) or a
[`SpaceSymmetry`](@ref).

With `shape = Diagonal(sizes)` this is, up to reciprocal lattice vectors, the grid
[`monkhorst_pack`](@ref)`(sizes; shift=twist, gamma_centered=true)`, and the grid of
Monkhorst and Pack with the shift `s` is that of `twist[i] = s[i] - (sizes[i] - 1) / 2`.

# Example
```jldoctest
julia> using LatticeTools

julia> tsym = FiniteTranslationSymmetry([2 0; 0 2]);

julia> twisted_momenta(tsym, [1//2, 1//2])
4-element Vector{Vector{Rational{Int64}}}:
 [1//4, 1//4]
 [3//4, 1//4]
 [1//4, 3//4]
 [3//4, 3//4]
```
"""
function twisted_momenta(sym::FiniteTranslationSymmetry, twist::AbstractVector{<:Real})
    kappa = twist_momentum(sym, twist)
    return [k + kappa for k in sym.fractional_momenta]
end

twisted_momenta(sym::SpaceSymmetry, twist::AbstractVector{<:Real}) = twisted_momenta(sym.normal, twist)
