export monkhorst_pack
export irreducible_momenta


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
