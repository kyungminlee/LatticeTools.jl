export mulliken_symbol
export irrep_name
export irrep_names


# A point operation, classified by its matrix in the basis of the lattice vectors.
struct _MullikenOperation
    determinant::Int    # +1 for a proper rotation, -1 for an improper one
    order::Int          # order of the proper part (1, 2, 3, 4, 6)
    axis::Vector{Int}   # axis of the proper part, with canonical orientation. Zero if order is 1
    sense::Int          # sense of the rotation of the proper part about the axis. Zero if order ≤ 2
end


function _pad_to_three(matrix::AbstractMatrix{<:Integer})
    d = size(matrix, 1)
    if size(matrix, 2) != d || !(1 <= d <= 3)
        throw(ArgumentError("matrix of a point operation should be 1×1, 2×2, or 3×3"))
    end
    out = zeros(Int, 3, 3)
    out[1:d, 1:d] = matrix
    # in one dimension, x → -x is taken as the inversion. In two dimensions, z → z.
    filler = d == 1 ? Int(matrix[1, 1]) : 1
    for i in (d+1):3
        out[i, i] = filler
    end
    return out
end


function _det3(m::AbstractMatrix{<:Integer})
    return (
        m[1,1] * (m[2,2] * m[3,3] - m[2,3] * m[3,2])
        - m[1,2] * (m[2,1] * m[3,3] - m[2,3] * m[3,1])
        + m[1,3] * (m[2,1] * m[3,2] - m[2,2] * m[3,1])
    )
end


function _MullikenOperation(matrix::AbstractMatrix{<:Integer})
    m = _pad_to_three(matrix)
    determinant = _det3(m)
    abs(determinant) == 1 || throw(ArgumentError("determinant of $matrix is not ±1"))
    p = determinant * m
    trace = p[1,1] + p[2,2] + p[3,3]
    order = get(Dict(3 => 1, -1 => 2, 0 => 3, 1 => 4, 2 => 6), trace, 0)
    order == 0 && throw(ArgumentError("$matrix is not a crystallographic point operation"))
    if p^order != [1 0 0; 0 1 0; 0 0 1]
        throw(ArgumentError("$matrix is not a crystallographic point operation"))
    end
    order == 1 && return _MullikenOperation(determinant, 1, [0, 0, 0], 0)

    # the sum of the powers of p projects to the axis
    projector = sum(p^j for j in 0:(order-1))
    axis = projector[:, findfirst(j -> !iszero(projector[:, j]), 1:3)]
    axis = div.(axis, gcd(axis))
    # canonical orientation: [001], [111], [-11-1], ...
    nonzeros = filter(!iszero, axis)
    if (isodd(length(nonzeros)) && prod(nonzeros) < 0) || (iseven(length(nonzeros)) && nonzeros[1] < 0)
        axis = -axis
    end
    sense = 0
    if order > 2
        for j in 1:3
            v = [Int(i == j) for i in 1:3]
            s = sign(_det3(hcat(axis, v, p * v)))
            if s != 0
                sense = s
                break
            end
        end
    end
    return _MullikenOperation(determinant, order, axis, sense)
end


_is_coordinate_axis(axis::AbstractVector{<:Integer}) = count(!iszero, axis) == 1

const _MULLIKEN_SUBSCRIPTS = ("₁", "₂", "₃")


"""
    mulliken_symbol(matrices, characters; tol=1E-8)

Return the Mulliken symbol (e.g. `"A₁g"`, `"B₂"`, `"E′"`, `"¹E₁u"`, `"T₂g"`) of an
irreducible representation of a crystallographic point group.

# Arguments
* `matrices`: matrices of all the operations of the point group, in the basis of the lattice
  vectors (integer matrices). They can be 3×3, 2×2 (taken as operations which leave `z`
  invariant, so that the groups are Cₙ and Cₙᵥ), or 1×1 (`-1` is taken as the inversion).
* `characters`: character of the irrep for each of the operations

# Convention
The symbols follow the tables of the Bilbao Crystallographic Server (which follow Altmann
and Herzig), for the standard settings of the point groups.

* `A`, `B`: one-dimensional, symmetric and antisymmetric under the principal rotation
  (the fourfold rotoinversion in S₄ and D₂d). In D₂ and D₂h, `B₁`, `B₂`, `B₃` are
  symmetric under the twofold rotation about `z`, `y`, `x`.
* `E`: two-dimensional, or one of a pair of complex conjugate one-dimensional irreps
  (`¹E`, `²E`). `T`: three-dimensional.
* Subscripts `1`, `2` of `A` and `B`: symmetric and antisymmetric under a twofold rotation
  perpendicular to the principal axis or, if there is none, a mirror which contains it.
  When there are two classes of those, the reference is the twofold rotation about a lattice
  vector (D₄, D₄h; in D₆ and D₆h it is the other class), the mirror perpendicular to a
  lattice vector (C₄ᵥ, C₆ᵥ), or the mirror which leaves the first axis invariant for C₂ᵥ
  with the principal axis along the third.
* Subscripts `1`, `2` of `E` (groups with a sixfold rotation): antisymmetric and symmetric
  under the twofold rotation about the principal axis.
* Subscripts `1`, `2` of `A` and `T` in the cubic groups O, O_h, T_d: character `+1` and
  `-1` of the fourfold rotation (rotoinversion in T_d).
* `g`, `u`: even and odd under the inversion. `′`, `″`: symmetric and antisymmetric under
  the horizontal mirror, in the groups without the inversion (C_s, C₃h, D₃h).
* `¹E`, `²E`: fixed by the character of the counterclockwise rotation `3⁺` (`4⁺` or `-4⁺`
  in C₄, S₄, C₄h) about the principal axis ([111] in T and T_h), assuming a right-handed
  basis.

When the operations are not in a standard setting (e.g. none of the twofold axes is along a
lattice vector), the reference operation is the first one in the given order.
"""
function mulliken_symbol(
    matrices::AbstractVector{<:AbstractMatrix{<:Integer}},
    characters::AbstractVector{<:Number};
    tol::Real=1E-8,
)
    if length(matrices) != length(characters)
        throw(ArgumentError("number of matrices and characters should match"))
    end
    ops = [_MullikenOperation(m) for m in matrices]
    χ = ComplexF64.(characters)

    proper(n) = findall(o -> o.determinant == 1 && o.order == n, ops)
    improper(n) = findall(o -> o.determinant == -1 && o.order == n, ops)
    positive(i) = real(χ[i]) > 0

    identities = proper(1)
    length(identities) == 1 || throw(ArgumentError("operations should contain exactly one identity"))
    dim = round(Int, real(χ[identities[1]]))
    isapprox(χ[identities[1]], dim; atol=tol) && 1 <= dim <= 3 || throw(ArgumentError("invalid dimension of the irrep"))
    isreal = all(x -> abs(imag(x)) < tol, χ)

    inversions = improper(1)
    mirrors = improper(2)
    twofolds = proper(2)
    cubic = length(proper(3)) > 2
    N = maximum(o.order for o in ops if o.determinant == 1)
    rotoinversion4 = isempty(proper(4)) ? improper(4) : Int[]

    principal = nothing     # principal axis
    if cubic
    elseif N >= 3
        principal = ops[first(proper(N))].axis
    elseif !isempty(rotoinversion4)
        principal = ops[first(rotoinversion4)].axis
    elseif length(twofolds) == 1
        principal = ops[first(twofolds)].axis
    end

    letter, prefix, subscript, parity, prime = "", "", "", "", ""

    if dim == 1 && !isreal
        letter = "E"
        threes = proper(3)
        if !isempty(threes)
            g = first(threes)
            v = imag(χ[g]) * ops[g].sense
            first_of_pair = cubic ? (v > 0) : (v < 0)
        else
            fours = vcat(proper(4), improper(4))
            isempty(fours) && throw(ArgumentError("complex characters in a group without threefold or fourfold axis"))
            g = first(fours)
            v = imag(χ[g]) * ops[g].sense
            first_of_pair = v < 0
        end
        abs(v) > tol || throw(ArgumentError("characters are not of an irrep of the point group"))
        prefix = first_of_pair ? "¹" : "²"
    elseif dim == 1
        if cubic
            letter = "A"
        elseif !isempty(rotoinversion4)
            letter = positive(first(rotoinversion4)) ? "A" : "B"
        elseif N == 4 || N == 6
            letter = positive(first(proper(N))) ? "A" : "B"
        elseif N == 2 && length(twofolds) == 1
            letter = positive(first(twofolds)) ? "A" : "B"
        elseif N == 2
            # D₂, D₂h
            if all(positive, twofolds)
                letter = "A"
            else
                letter = "B"
                order = twofolds
                if all(i -> _is_coordinate_axis(ops[i].axis), twofolds)
                    order = sort(twofolds; by=i -> findfirst(!iszero, ops[i].axis), rev=true)   # z, y, x
                end
                subscript = _MULLIKEN_SUBSCRIPTS[findfirst(positive, order)]
            end
        else
            letter = "A"
        end
    elseif dim == 2
        letter = "E"
    else
        letter = "T"
    end

    # numeric subscripts
    if cubic
        fours = vcat(proper(4), improper(4))
        if (dim == 1 && isreal || dim == 3) && !isempty(fours)
            subscript = positive(first(fours)) ? "₁" : "₂"
        end
    elseif dim == 1 && isreal && !isnothing(principal)
        perpendicular = [i for i in twofolds if ops[i].axis != principal]
        vertical = [i for i in mirrors if ops[i].axis != principal]
        reference = 0
        flip = false
        if !isempty(perpendicular)
            j = findfirst(i -> _is_coordinate_axis(ops[i].axis), perpendicular)
            reference = perpendicular[something(j, 1)]
            # D₆, D₆h: the twofold rotations about the lattice vectors are the other class
            flip = !isnothing(j) && N == 6 && letter == "B"
        elseif !isempty(vertical)
            if N == 2
                j = nothing
                if _is_coordinate_axis(principal)
                    normal = mod1(findfirst(!iszero, principal) - 1, 3)
                    j = findfirst(i -> _is_coordinate_axis(ops[i].axis) && !iszero(ops[i].axis[normal]), vertical)
                end
                reference = vertical[something(j, 1)]
            else
                j = findfirst(i -> _is_coordinate_axis(ops[i].axis), vertical)
                reference = vertical[something(j, 1)]
            end
        end
        if reference != 0
            subscript = xor(positive(reference), flip) ? "₁" : "₂"
        end
    elseif letter == "E" && N == 6 && !cubic
        j = findfirst(i -> ops[i].axis == principal, twofolds)
        subscript = positive(twofolds[j]) ? "₂" : "₁"
    end

    if !isempty(inversions)
        parity = positive(first(inversions)) ? "g" : "u"
    elseif !cubic && (N == 1 || N == 3)
        horizontal = 0
        if N == 1
            length(mirrors) == 1 && (horizontal = first(mirrors))
        else
            horizontal = something(findfirst(i -> ops[i].axis == principal, mirrors), 0)
            horizontal != 0 && (horizontal = mirrors[horizontal])
        end
        if horizontal != 0
            prime = positive(horizontal) ? "′" : "″"
        end
    end

    return prefix * letter * subscript * parity * prime
end


"""
    irrep_name(psym::PointSymmetry, irrep_index::Integer)

Return the Mulliken symbol of the irrep of the point symmetry. See [`mulliken_symbol`](@ref).
"""
function irrep_name(psym::PointSymmetry, irrep_index::Integer)
    characters = zeros(ComplexF64, group_order(psym))
    for (icls, cls) in enumerate(psym.conjugacy_classes)
        characters[cls] .= psym.character_table[irrep_index, icls]
    end
    return mulliken_symbol(psym.matrix_representations, characters)
end


"""
    irrep_names(psym::PointSymmetry)

Return the Mulliken symbols of all the irreps of the point symmetry.
See [`mulliken_symbol`](@ref).
"""
irrep_names(psym::PointSymmetry) = [irrep_name(psym, i) for i in 1:num_irreps(psym)]
