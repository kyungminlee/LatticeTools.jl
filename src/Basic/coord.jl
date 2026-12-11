export CarteCoord
export FractCoord
export dimension
export isexact
export fract2carte, carte2fract


"""
    CarteCoord

Cartesian coordinates. `Vector{Float64}`.
"""
const CarteCoord = Vector{Float64}


"""
    FractCoord{T<:Real}

Fractional coordinates, in units of the lattice vectors.

The fractional part is stored either as floating point numbers (`FractCoord{Float64}`, the
default) or as rational numbers (`FractCoord{Rational{Int}}`), which is chosen by the
element type of the argument of the constructor:

```julia
FractCoord([0.5, 0.25])      # FractCoord{Float64}
FractCoord([1//3, 2//3])     # FractCoord{Rational{Int}}
```

Arithmetic and comparisons between rational coordinates are exact and use no tolerance.
A rational coordinate combined with a floating point one gives a floating point one.
`FractCoord{T}(coord)` and `FractCoord{T}(fc)` give the coordinates with the fractional part
of type `T`; integers and rationals can be converted to rationals, but floating point
numbers cannot (use `rationalize`).

# Fields
* `whole::Vector{Int}`: Integer part of fractional coordinates
* `fraction::Vector{T}`: [0,1) part of fractional coordinates
"""
struct FractCoord{T<:Real}
    whole::Vector{Int}
    fraction::Vector{T}

    function FractCoord{T}(
        w::AbstractVector{<:Integer}, f::AbstractVector{<:Real};
        tol::Real=Base.rtoldefault(Float64)
    ) where {T<:Real}
        if length(w) != length(f)
            throw(ArgumentError("w and f need to be of same the length"))
        elseif tol < 0
            throw(ArgumentError("tol must be non-negative"))
        end
        neww = Vector{Int}(w)
        newf = Vector{T}(f)
        if T <: Rational
            if !all(x -> 0 <= x < 1, newf)
                throw(ArgumentError("f must be a list of rational numbers in [0, 1) (got $f)"))
            end
            return new{T}(neww, newf)
        end
        if !all(x -> 0 <= x < 1+tol, newf)
            throw(ArgumentError("f must be a list of floating points in [0, 1) (got $f)"))
        end
        for (idx, fval) in enumerate(newf)
            if fval <= tol
                newf[idx] = zero(T)
            elseif fval + tol >= 1
                newf[idx] = zero(T)
                neww[idx] += 1
            end
        end
        return new{T}(neww, newf)
    end
end


# element type of the fractional part, for the element type of the input
_fraction_type(::Type{<:Rational}) = Rational{Int}
_fraction_type(::Type{<:Real}) = Float64


"""
    FractCoord(w, f; tol)

# Arguments
* `w::AbstractVector{<:Integer}`: whole part of the coordinate
* `f::AbstractVector{<:Real}`: fractional part. In [0, 1). If its elements are rational,
  the coordinates are exact, and `tol` is not used.
"""
function FractCoord(
    w::AbstractVector{<:Integer}, f::AbstractVector{T};
    tol::Real=Base.rtoldefault(Float64)
) where {T<:Real}
    return FractCoord{_fraction_type(T)}(w, f; tol=tol)
end


"""
    FractCoord(coord; tol)

Create a `FractCoord` from `coord`, where `whole` is determined by `fld(x, 1)` and
`fraction` by `mod(x, 1)`. The fractional part is rational if the elements of `coord` are.

# Arguments
* `coord::AbstractVector{<:Real}`
"""
function FractCoord(coord::AbstractVector{T}; tol::Real=Base.rtoldefault(Float64)) where {T<:Real}
    F = _fraction_type(T)
    w = Int[fld(x,1) for x in coord]
    f = F[mod(x,1) for x in coord]
    return FractCoord{F}(w, f; tol=tol)
end


# FractCoord{T}(coord): fractional part of type T
function FractCoord{T}(coord::AbstractVector{<:Real}; tol::Real=Base.rtoldefault(Float64)) where {T<:Real}
    c = T <: Rational ? [_exact_rational(T, x) for x in coord] : coord
    w = Int[fld(x,1) for x in c]
    f = T[mod(x,1) for x in c]
    return FractCoord{T}(w, f; tol=tol)
end

_exact_rational(::Type{T}, x::Union{Integer, Rational}) where {T<:Rational} = T(x)
function _exact_rational(::Type{T}, x::Real) where {T<:Rational}
    throw(ArgumentError(
        "cannot convert $x to a rational fractional coordinate. Use `rationalize` with a tolerance"
    ))
end


"""
    FractCoord(ndim)
    FractCoord{T}(ndim)

Construct a zero `FractCoord` of `ndim` dimensions.

# Arguments
* `ndim::Integer`: spatial dimensions
"""
FractCoord(ndim::Integer) = FractCoord{Float64}(ndim)

function FractCoord{T}(ndim::Integer) where {T<:Real}
    ndim <= 0 && throw(ArgumentError("ndim should be positive"))
    return FractCoord{T}(zeros(Int, ndim), zeros(T, ndim))
end


FractCoord{T}(fc::FractCoord{T}) where {T<:Real} = fc
function FractCoord{T}(fc::FractCoord; tol::Real=Base.rtoldefault(Float64)) where {T<:Real}
    f = T <: Rational ? [_exact_rational(T, x) for x in fc.fraction] : fc.fraction
    return FractCoord{T}(fc.whole, f; tol=tol)
end
Base.convert(::Type{FractCoord{T}}, fc::FractCoord) where {T<:Real} = FractCoord{T}(fc)


"""
    isexact(fc::FractCoord)

Whether the fractional part of the coordinates is rational.
"""
isexact(::FractCoord{<:Rational}) = true
isexact(::FractCoord) = false


# whether two fractional parts are the same: exact if both are rational
function _isapprox_fraction(
    f1::AbstractVector{<:Rational}, f2::AbstractVector{<:Rational};
    atol::Real=0, rtol::Real=0,
)
    return f1 == f2
end

function _isapprox_fraction(
    f1::AbstractVector{<:Real}, f2::AbstractVector{<:Real};
    atol::Real=0, rtol::Real=Base.rtoldefault(Float64),
)
    return isapprox(Float64.(f1), Float64.(f2); atol=atol, rtol=rtol)
end


"""
    dimension(fc::FractCoord)

Dimension of the fractional coordinates

# Arguments
* `fc::FractCoord`: Fractional coordinates.
"""
dimension(fc::FractCoord) = length(fc.whole)

Base.:(+)(fc::FractCoord) = fc

Base.:(-)(fc::FractCoord) = FractCoord(-(fc.whole + fc.fraction))

function Base.:(+)(fractcoord::FractCoord, R::AbstractVector{<:Integer})
    return FractCoord(fractcoord.whole + R, fractcoord.fraction)
end

function Base.:(-)(fractcoord::FractCoord, R::AbstractVector{<:Integer})
    return FractCoord(fractcoord.whole - R, fractcoord.fraction)
end

function Base.:(+)(fc1::FractCoord, fc2::FractCoord)
    R = Int[fld(x+y,1) for (x,y) in zip(fc1.fraction, fc2.fraction)]
    r = [mod(x+y,1) for (x,y) in zip(fc1.fraction, fc2.fraction)]
    return FractCoord(fc1.whole + fc2.whole + R, r)
end

function Base.:(-)(fc1::FractCoord, fc2::FractCoord)
    R = Int[fld(x-y,1) for (x,y) in zip(fc1.fraction, fc2.fraction)]
    r = [mod(x-y,1) for (x,y) in zip(fc1.fraction, fc2.fraction)]
    return FractCoord(fc1.whole - fc2.whole + R, r)
end

"""
    isapprox(fc1::FractCoord, fc2::FractCoord; atol, rtol)

Compare two fractional coordinates. The comparison is exact if both are rational.
"""
function Base.isapprox(
    fc1::FractCoord, fc2::FractCoord;
    atol::Real=Base.rtoldefault(Float64), rtol::Real=Base.rtoldefault(Float64)
)::Bool
    return (
        (fc1.whole == fc2.whole) &&
        _isapprox_fraction(fc1.fraction, fc2.fraction; atol=atol, rtol=rtol)
    )
end

function Base.:(*)(mat::AbstractMatrix{<:Real}, fc::FractCoord)
    return FractCoord(mat * (fc.whole + fc.fraction))
end

function Base.:(==)(fc1::FractCoord, fc2::FractCoord)::Bool
    return (fc1.whole == fc2.whole) && (fc1.fraction == fc2.fraction)
end

Base.hash(fc::FractCoord, h::UInt) = hash(fc.fraction, hash(fc.whole, hash(:FractCoord, h)))

function Base.show(io::IO, fc::FractCoord)
    print(io, "FractCoord(", fc.whole, " + ", fc.fraction,")")
end


"""
    fract2carte(latticevectors, fc)

# Arguments
* `latticevectors::AbstractArray{<:Real, 2}`: square matrix whose columns are lattice vectors.
* `fc::FractCoord`: fractional coordinates
"""
function fract2carte(latticevectors::AbstractMatrix{<:Real}, fc::FractCoord)::CarteCoord
    d1, d2 = size(latticevectors)
    d3 = dimension(fc)
    if d1 != d2
        throw(ArgumentError("latticevectors should be a square matrix "))
    elseif d1 != d3
        throw(ArgumentError("Dimensions of latticevectors and fc "))
    end
    mc = fc.whole + fc.fraction
    cc = latticevectors * mc
    return CarteCoord(cc)
end


"""
    carte2fract(latticevectors, cc; tol=√ϵ)

# Arguments
* `latticevectors::AbstractArray{<:Real, 2}`: square matrix whose columns are lattice vectors.
* `cc::CarteCoord`: cartesian coordinates
* `tol::Real=Base.rtoldefault(Float64)`: tolerance
"""
function carte2fract(
    latticevectors::AbstractMatrix{<:Real},
    cc::CarteCoord;
    tol::Real=Base.rtoldefault(Float64)
)::FractCoord
    fc = inv(latticevectors) * cc
    w = Int[fld(x, 1) for x in fc]
    f = Float64[mod(x, 1) for x in fc]
    return FractCoord(w, f; tol=tol)
end
