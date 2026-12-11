export SpaceOperation
export apply_operation
export dimension
export isidentity, istranslation, ispoint

import LinearAlgebra
import LinearAlgebraX

"""
    SpaceOperation{Tp<:Real, Tt<:Real}

Represent a spatial symmetry operation in the Seitz form ``\\{ M | \\mathbf{t} \\}``,
```math
\\{ M | \\mathbf{t} \\}: \\mathbf{r} \\mapsto M \\cdot \\mathbf{r} + \\mathbf{t}
```
i.e. the point operation ``M`` followed by the translation ``\\mathbf{t}``.
Products compose as maps, `(a * b)(r) == a(b(r))`, so that
```math
\\{ M_1 | \\mathbf{t}_1 \\} \\{ M_2 | \\mathbf{t}_2 \\} = \\{ M_1 M_2 | M_1 \\mathbf{t}_2 + \\mathbf{t}_1 \\},
\\qquad
\\{ M | \\mathbf{t} \\}^{-1} = \\{ M^{-1} | - M^{-1} \\mathbf{t} \\}
```

# Fields
* `matrix`: Matrix of the point operation ``M``
* `translation`: Translation vector ``\\mathbf{t}``
"""
struct SpaceOperation{Tp<:Real, Tt<:Real} <:AbstractSpaceSymmetryOperation{Tt}
    matrix::Matrix{Tp}
    translation::Vector{Tt}

    function SpaceOperation{Tp, Tt}(dim::Integer) where {Tp<:Real, Tt<:Real}
        return new{Tp, Tt}(Matrix{Tp}(LinearAlgebra.I, dim, dim), zeros(Tt, dim))
    end

    function SpaceOperation(::Type{Tp}, ::Type{Tt}, dim::Integer) where {Tp<:Real, Tt<:Real}
        return new{Tp, Tt}(Matrix{Tp}(LinearAlgebra.I, dim, dim), zeros(Tt, dim))
    end

    function SpaceOperation{Tp, Tt}(
        matrix::AbstractMatrix,
        translation::AbstractVector,
    ) where {Tp<:Real, Tt<:Real}
        dim = size(matrix, 1)
        if size(matrix, 2) != dim
            throw(DimensionMismatch("matrix is not square: dimensions are $(size(matrix))"))
        elseif length(translation) != dim
            throw(DimensionMismatch(
                "dimensions of matrix and translation do not match:"*
                " matrix dimensions are $(size(matrix)),"*
                " and vector dimension is $(length(translation))"
            ))
        end
        return new{Tp, Tt}(matrix, translation)
    end

    @doc """
        SpaceOperation(matrix::AbstractMatrix{Tp}, translation::AbstractVector{Tt}) where {Tp<:Real, Tt<:Real}

    Construct the space operation `{matrix | translation}`: `r -> matrix * r + translation`.
    """
    function SpaceOperation(
        matrix::AbstractMatrix{Tp},
        translation::AbstractVector{Tt},
    ) where {Tp<:Real, Tt<:Real}
        return SpaceOperation{Tp, Tt}(matrix, translation)
    end

    @doc """
        SpaceOperation([point], [translation])

    Construct the space operation `{point | translation}`, i.e. `point` followed by
    `translation`. `SpaceOperation(point, translation) == translation * point`.

    # Arguments
    * `point::PointOperation{Tp}`
    * `translation::TranslationOperation{Tt}`
    """
    function SpaceOperation(
        point::PointOperation{Tp},
        translation::TranslationOperation{Tt},
    ) where {Tp<:Real, Tt<:Real}
        return SpaceOperation{Tp, Tt}(point.matrix, translation.displacement)
    end

    function SpaceOperation(point::PointOperation{Tp}) where {Tp}
        dim = dimension(point)
        return SpaceOperation{Tp, Tp}(point.matrix, zeros(Tp, dim))
    end

    function SpaceOperation(translation::TranslationOperation{Tt}) where {Tt}
        dim = dimension(translation)
        return SpaceOperation{Int, Tt}(
            Matrix{Int}(LinearAlgebra.I, dim, dim),
            translation.displacement,
        )
    end
end

## Conversion

function Base.convert(::Type{SpaceOperation{Tp1, Tt1}}, arg::SpaceOperation{Tp2, Tt2}) where {Tp1, Tt1, Tp2, Tt2}
    return SpaceOperation(convert(Matrix{Tp1}, arg.matrix), convert(Vector{Tt1}, arg.translation))
end

function Base.convert(::Type{SpaceOperation{Tp1, Tt1}}, op::IdentityOperation{T}) where {Tp1, Tt1, T}
    dim = dimension(op)
    mat = Matrix{Tp1}(LinearAlgebra.I, (dim, dim))
    dis = zeros(Tt1, size(mat, 1))
    return SpaceOperation(mat, dis)
end

function Base.convert(::Type{SpaceOperation{Tp1, Tt1}}, op::PointOperation{Tp2}) where {Tp1, Tt1, Tp2}
    dim = dimension(op)
    mat = convert(Matrix{Tp1}, op.matrix)
    dis = zeros(Tt1, dim)
    return SpaceOperation(mat, dis)
end

function Base.convert(::Type{SpaceOperation{Tp1, Tt1}}, op::TranslationOperation{Tt2}) where {Tp1, Tt1, Tt2}
    dim = dimension(op)
    mat = Matrix{Tp1}(LinearAlgebra.I, (dim, dim))
    dis = convert(Vector{Tt1}, op.displacement)
    return SpaceOperation(mat, dis)
end

function Base.convert(::Type{SpaceOperation{Tp1, Tt1}}, arg::AbstractVector{Tt2}) where {Tp1, Tt1, Tt2}
    dim = length(arg)
    mat = Matrix{Tp1}(LinearAlgebra.I, (dim, dim))
    dis = convert(Vector{Tt1}, arg)
    return SpaceOperation(mat, dis)
end

function Base.convert(::Type{SpaceOperation{Tp1, Tt1}}, arg::AbstractMatrix{Tp2}) where {Tp1, Tt1, Tp2}
    dim = size(arg, 1)
    mat = convert(Matrix{Tp1}, arg)
    dis = zeros(Tt1, dim)
    return SpaceOperation(mat, dis)
end


function Base.promote_rule(::Type{SpaceOperation{Tp1, Tt1}}, ::Type{SpaceOperation{Tp2, Tt2}}) where {Tp1, Tt1, Tp2, Tt2}
    Tp = promote_type(Tp1, Tp2)
    Tt = promote_type(Tt1, Tt2)
    return SpaceOperation{Tp, Tt}
end

function Base.promote_rule(::Type{SpaceOperation{Tp, Tt}}, ::Type{IdentityOperation{T}}) where {Tp, Tt, T}
    return SpaceOperation{Tp, Tt}
end

function Base.promote_rule(::Type{SpaceOperation{Tp1, Tt1}}, ::Type{TranslationOperation{Tt2}}) where {Tp1, Tt1, Tt2}
    Tt = promote_type(Tt1, Tt2)
    return SpaceOperation{Tp1, Tt}
end

function Base.promote_rule(::Type{SpaceOperation{Tp1, Tt1}}, ::Type{PointOperation{Tp2}}) where {Tp1, Tt1, Tp2}
    Tp = promote_type(Tp1, Tp2)
    return SpaceOperation{Tp, Tt1}
end

function Base.promote_rule(::Type{TranslationOperation{Tt}}, ::Type{PointOperation{Tp}}) where {Tp, Tt}
    return SpaceOperation{Tp, Tt}
end


## Properties

"""
    isidentity(arg::SpaceOperation)

Check whether `arg` is identity (i.e. identity point and identity translation)
"""
isidentity(arg::SpaceOperation) = isone(arg.matrix) && iszero(arg.translation)

"""
    istranslation(arg::SpaceOperation)

Check whether `arg` is a translation operation (i.e., point operation is identity)
"""
istranslation(arg::SpaceOperation) = isone(arg.matrix)

"""
    ispoint(arg::SpaceOperation)

Check whether `arg` is a point operation (i.e. translation is identity)
"""
ispoint(arg::SpaceOperation) = iszero(arg.translation)

"""
    dimension(arg::SpaceOperation)

Return the spatial dimension of `arg`.
"""
dimension(arg::SpaceOperation) = length(arg.translation)


function Base.hash(op::SpaceOperation{Tp, Tt}, h::UInt) where {Tp, Tt}
    h = hash(op.matrix, h)
    h = hash(op.translation, h)
    h = hash(SpaceOperation{Tp, Tt}, h)
    return h
end


## operators
function Base.:(==)(lhs::SpaceOperation{Tp, Tt}, rhs::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    return lhs.matrix == rhs.matrix && lhs.translation == rhs.translation
end

function Base.:(==)(lhs::SpaceOperation{Tp, Tt}, rhs::TranslationOperation{Tt}) where {Tp, Tt}
    return isone(lhs.matrix) && lhs.translation == rhs.displacement
end

function Base.:(==)(lhs::SpaceOperation{Tp, Tt}, rhs::PointOperation{Tp}) where {Tp, Tt}
    return iszero(lhs.translation) && lhs.matrix == rhs.matrix
end

function Base.:(==)(lhs::TranslationOperation{Tt}, rhs::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    return isone(rhs.matrix) && lhs.displacement == rhs.translation
end

function Base.:(==)(lhs::PointOperation{Tp}, rhs::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    return iszero(rhs.translation) && lhs.matrix == rhs.matrix
end

function Base.:(==)(sop::SpaceOperation{Tp, Tt}, iden::IdentityOperation{<:Union{Tp, Tt}}) where {Tp, Tt}
    return dimension(sop) == dimension(iden) && iszero(sop.translation) && isone(sop.matrix)
end

function Base.:(==)(iden::IdentityOperation{<:Union{Tp, Tt}}, sop::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    return dimension(sop) == dimension(iden) && iszero(sop.translation) && isone(sop.matrix)
end

# Seitz form: {M|t}: r ↦ M r + t. Products compose as maps, (a * b)(r) = a(b(r)).
#
#   {ML|tL} {MR|tR} r = ML ( MR r + tR ) + tL
#                     = ML MR r + ( ML tR + tL )
#                     = {ML MR | ML tR + tL} r
#
#   {M|t}⁻¹ = {M⁻¹ | -M⁻¹ t},   since   M⁻¹ ( M r + t ) - M⁻¹ t = r
#
# A point operation is {M|0}, and a translation is {1|R}.

function Base.:(*)(lhs::PointOperation{Tp}, rhs::TranslationOperation{Tt}) where {Tp, Tt}
    return SpaceOperation{Tp, Tt}(lhs.matrix, lhs.matrix * rhs.displacement)
end

function Base.:(*)(lhs::TranslationOperation{Tt}, rhs::PointOperation{Tp}) where {Tp, Tt}
    return SpaceOperation{Tp, Tt}(rhs.matrix, lhs.displacement)
end

function Base.:(*)(lhs::SpaceOperation{Tp, Tt}, rhs::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    matrix = lhs.matrix * rhs.matrix
    translation = lhs.matrix * rhs.translation + lhs.translation
    return SpaceOperation{Tp, Tt}(matrix, translation)
end

function Base.:(*)(lhs::SpaceOperation{Tp, Tt}, rhs::TranslationOperation{Tt}) where {Tp, Tt}
    matrix = lhs.matrix
    translation = lhs.translation + lhs.matrix * rhs.displacement
    return SpaceOperation{Tp, Tt}(matrix, translation)
end

function Base.:(*)(lhs::TranslationOperation{Tt}, rhs::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    matrix = rhs.matrix
    translation = rhs.translation + lhs.displacement
    return SpaceOperation{Tp, Tt}(matrix, translation)
end

function Base.:(*)(lhs::SpaceOperation{Tp, Tt}, rhs::PointOperation{Tp}) where {Tp, Tt}
    matrix = lhs.matrix * rhs.matrix
    translation = lhs.translation
    return SpaceOperation{Tp, Tt}(matrix, translation)
end

function Base.:(*)(lhs::PointOperation{Tp}, rhs::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    matrix = lhs.matrix * rhs.matrix
    translation = lhs.matrix * rhs.translation
    return SpaceOperation{Tp, Tt}(matrix, translation)
end

function Base.inv(arg::SpaceOperation{Tp, Tt}) where {Tp, Tt}
    matrix_inv = Matrix{Tp}(LinearAlgebraX.invx(arg.matrix))
    return SpaceOperation{Tp, Tt}(matrix_inv, -matrix_inv * arg.translation)
end

function Base.:(^)(op::SpaceOperation{Tp, Tt}, power::Integer) where {Tp, Tt}
    if power == 0
        return SpaceOperation(Tp, Tt, dimension(op))
    elseif power < 0
        op_inv = inv(op)
        return op_inv^(-power)
    else
        return op * op^(power-1)
    end
end


"""
    apply_operation(op::SpaceOperation{Tp, Tt}, coord::AbstractArray{<:Union{Tp, Tt}}) where {Tp, Tt}

Apply the space operation `{M|t}` to the coordinate(s): `r -> M * r + t`.
"""
function apply_operation(op::SpaceOperation{Tp, Tt}, coord::AbstractArray{<:Union{Tp, Tt}}) where {Tp, Tt}
    return op.matrix * coord .+ op.translation
end

function (op::SpaceOperation{Tp, Tt})(coord::AbstractArray{<:Union{Tp, Tt}}) where {Tp, Tt}
    return op.matrix * coord .+ op.translation
end
