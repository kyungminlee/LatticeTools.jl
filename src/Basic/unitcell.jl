export UnitCell
export makeunitcell
export dimension

export numsites
export addsite!
export hassite
export getsite
export getsiteindex
export getsitecoord
export getsiteindexcoord
export getsitename
       
export numorbitals
export addorbital!
export hasorbital
export getorbital
export getorbitalindex
export getorbitalsiteindex
export getorbitalcoord
export getorbitalindexcoord
export getorbitalname

export carte2fract,
       fract2carte,
       whichunitcell,
       momentumgrid

export findsiteindex

import LinearAlgebra


"""
    UnitCell{S, O}

Represent a unitcell of a lattice, which contains sites at fixed locations, and orbitals
each of which belongs to one of the sites. It is recommended to use `makeunitcell`
rather than the constructor to make a UnitCell object.

# Parameters
- `S`: type of the name of a site. Any type other than integers can be used, but we
  recommend using `String` or tuple of `String` and `Int` for compatibility with JSON.
- `O`: type of the name of an orbital. Any type other than integers can be used.

# Fields
- `latticevectors::Array{Float64, 2}`: Lattice vectors
- `sites::Vector{Tuple{S, FractCoord}}`: List of sites within unit cell
- `orbitals::Vector{Tuple{O, Int}}`: List of orbitals, each with the index of its site
- `reducedreciprocallatticevectors::Array{Float64, 2}`: Reduced reciprocal lattice vectors
   (transpose of inverse of `latticevectors`)
- `reciprocallatticevectors ::Array{Float64, 2}`: Reciprocal lattice vectors.
  `2π * reducedreciprocallatticevectors`
- `siteindices::Dict{S, Int}`: Indices of sites
- `orbitalindices::Dict{O, Int}`: Indices of orbitals
"""
mutable struct UnitCell{S, O}
    latticevectors::Matrix{Float64}
    sites::Vector{Tuple{S, FractCoord}}
    orbitals::Vector{Tuple{O, Int}}

    reducedreciprocallatticevectors::Matrix{Float64}
    reciprocallatticevectors::Matrix{Float64}
    siteindices::Dict{S, Int}
    orbitalindices::Dict{O, Int}

    function UnitCell{S,O}(
        latticevectors::AbstractMatrix{<:Real},
        sites::AbstractVector{Tuple{S, FractCoord}},
        orbitals::AbstractVector{Tuple{O, Int}},
        reducedreciprocallatticevectors::AbstractMatrix{<:Real},
        reciprocallatticevectors::AbstractMatrix{<:Real},
        siteindices::AbstractDict{S, Int},
        orbitalindices::AbstractDict{O, Int},
    ) where {S, O}
        (S <: Integer) && throw(ArgumentError("Integer SiteType is disallowed to avoid confusion"))
        (O <: Integer) && throw(ArgumentError("Integer OrbitalType is disallowed to avoid confusion"))
        new{S, O}(
            latticevectors,
            sites,
            orbitals,
            reducedreciprocallatticevectors,
            reciprocallatticevectors,
            siteindices,
            orbitalindices,
        )
    end
end


"""
    makeunitcell(latticevectors; SiteType=Any, tol=√ϵ)

Construct an n-dimensional lattice.

# Arguments
* `latticevectors`: Lattice vectors. Can be a nested array of lattice vectors,
  or a two-dimensional array whose columns are lattice vectors, or a real number.

# Optional Arguments
* `SiteType::DataType`
* `tol=√ϵ`: Epsilon
"""
function makeunitcell(
    latticevectors::AbstractArray{<:Real, 2};
    SiteType::DataType=Any,
    OrbitalType::DataType=Any,
    tol::Real=Base.rtoldefault(Float64)
)
    (ndim, ndim_) = size(latticevectors)
    if ndim != ndim_
        throw(ArgumentError("lattice vectors has dimension ($(ndim), $(ndim_))"))
    elseif abs(LinearAlgebra.det(latticevectors)) <= tol
        throw(ArgumentError("lattice vectors define zero volume $(latticevectors)"))
    elseif tol < 0
        throw(ArgumentError("tol must be non-negative"))
    end

    reduced_rlv = transpose(inv(latticevectors))
    sites = Tuple{SiteType, FractCoord}[]
    siteindices = Dict{SiteType, Int}()
    orbitals = Tuple{OrbitalType, Int}[]
    orbitalindices = Dict{OrbitalType, Int}()
    return UnitCell{SiteType, OrbitalType}(
        latticevectors, sites, orbitals,
        reduced_rlv, 2*π*reduced_rlv, siteindices, orbitalindices
    )
end


function makeunitcell(
    latticevectors::AbstractVector{<:AbstractVector};
    SiteType::DataType=Any,
    OrbitalType::DataType=Any,
    tol::Real=Base.rtoldefault(Float64),
)
    return makeunitcell(hcat(latticevectors...); SiteType=SiteType, OrbitalType=OrbitalType, tol=tol)
end


function makeunitcell(
    latticeconstant::Real;
    SiteType::DataType=Any,
    OrbitalType::DataType=Any,
    tol::Real=Base.rtoldefault(Float64),
)
    return makeunitcell(hcat(latticeconstant); SiteType=SiteType, OrbitalType=OrbitalType, tol=tol)
end


"""
    dimension(uc)

Spatial dimension of the unit cell.
"""
dimension(uc::UnitCell) = size(uc.latticevectors, 1)


"""
    numsites(unitcell)

Number of sites of the unit cell.

# Arguments
* `uc ::UnitCell`
"""
numsites(uc::UnitCell) = length(uc.sites)


"""
    addsite!(unitcell, sitename, sitecoord)

Add an site to the unit cell.

# Arguments
* `uc ::UnitCell{T}`
* `sitename ::{T}`
* `sitecoord ::FractCoord`
"""
function addsite!(uc::UnitCell{S, O}, sitename::S, sitecoord::FractCoord) where {S, O}
    (ndim, ndim_) = size(uc.latticevectors)
    if dimension(sitecoord) != ndim
        throw(ArgumentError("sitecoord has wrong dimension"))
    elseif haskey(uc.siteindices, sitename)
        throw(ArgumentError( "duplicate site name"))
    end

    for site in uc.sites
        if _isapprox_fraction(site[2].fraction, sitecoord.fraction)
            throw(ArgumentError("site $(site[1]) is already at $(sitecoord.fraction)"))
        end
    end

    push!(uc.sites, (sitename, sitecoord))
    index = length(uc.siteindices)+1
    uc.siteindices[sitename] = index
    return index
end


function addsite!(uc::UnitCell{S, O}, sitename::S, wholecoord::AbstractVector{<:Integer}, fractcoord::AbstractVector{<:Real}) where {S, O}
    return addsite!(uc, sitename, FractCoord(wholecoord, fractcoord))
end

function addsite!(uc::UnitCell{S, O}, sitename::S, cartecoord::CarteCoord) where {S, O}
    fractcoord = carte2fract(uc, cartecoord)
    return addsite!(uc, sitename, fractcoord)
end



"""
    hassite(unitcell, name)

Test whether the unit cell contains the site of given name.

# Arguments
* `unitcell::UnitCell{O}`
* `name::O`
"""
function hassite(uc::UnitCell{S, O}, name::S) where {S, O}
    return haskey(uc.siteindices, name)
end


"""
    getsiteindex(unitcell, name)

Get index of the given site.

# Arguments
* `unitcell::UnitCell{O}`
* `name::O`
"""
function getsiteindex(uc::UnitCell{S, O}, name::S) where {S, O}
    return uc.siteindices[name]
end


"""
    getsite(unitcell, name)

Get the site (its site name and its fractional coordinates) with the given name.

# Arguments
* `unitcell::UnitCell{O}`
* `name::O`

# Return
* `(sitename, fractcoord)`
"""
function getsite(uc::UnitCell{S, O}, name::S) where {S, O}
    return uc.sites[uc.siteindices[name]]
end


"""
    getsitecoord(unitcell, name)

Get the fractional coordinates of the site with the given name.

# Arguments
* `uc ::UnitCell{O}`
* `name ::O`

# Return
* `fractcoord`
"""
function getsitecoord(uc::UnitCell{O}, name::O) where {O}
    return getsite(uc, name)[2]
end


"""
    getsiteindexcoord(unitcell, name)

# Arguments
* `unitcell::UnitCell{T}`
* `name::T`

# Return
* `(index, fractcoord)`
"""
function getsiteindexcoord(uc::UnitCell{O}, name::O) where {O}
    index = getsiteindex(uc, name)
    coord = getsitecoord(uc, index)
    return (index, coord)
end


"""
    getsite(unitcell, index)

# Arguments
* `unitcell::UnitCell`
* `index::Integer`

# Return
* `(sitename, fractcoord)`
"""
function getsite(uc::UnitCell, index::Integer)
    return uc.sites[index]
end


"""
    getsitename(unitcell, index)

# Arguments
* `uc::UnitCell`
* `index::Integer`

# Return
* `sitename`
"""
function getsitename(uc::UnitCell, index::Integer)
    return uc.sites[index][1]
end


"""
    getsitecoord(unitcell, index)

# Arguments
* `unitcell::UnitCell`
* `index::Integer`

# Return
* `FractCoord`
"""
function getsitecoord(uc::UnitCell, index::Integer)::FractCoord
    return uc.sites[index][2]
end


# === Orbitals ===

"""
    numorbitals(unitcell)

Number of orbitals of the unit cell.

# Arguments
* `uc ::UnitCell`
"""
function numorbitals(uc::UnitCell)
    return length(uc.orbitals)
end


"""
    addorbital!(unitcell, orbitalname, siteindex)
    addorbital!(unitcell, orbitalname, sitename)

Add an orbital to the unit cell, at the site specified by its index or its name.
Return the index of the new orbital.

# Arguments
* `uc ::UnitCell{S, O}`
* `orbitalname ::O`
* `siteindex ::Integer` or `sitename ::S`
"""
function addorbital!(uc::UnitCell{S, O}, orbitalname::O, siteindex::Integer) where {S, O}
    1 <= siteindex <= numsites(uc) || throw(ArgumentError("siteindex out of bounds"))
    haskey(uc.orbitalindices, orbitalname) && throw(ArgumentError("duplicate orbital name"))
    push!(uc.orbitals, (orbitalname, siteindex))
    uc.orbitalindices[orbitalname] = length(uc.orbitals)
    return length(uc.orbitals)
end


function addorbital!(uc::UnitCell{S, O}, orbitalname::O, sitename::S) where {S, O}
    siteindex = getsiteindex(uc, sitename)
    return addorbital!(uc, orbitalname, siteindex)
end


"""
    addorbital!(unitcell, orbitalname, coord::FractCoord; sitename=orbitalname, tol=√ϵ)

Add an orbital to the unit cell, at the site located at `coord`.
If the unit cell has no site there, a site of name `sitename` is added first.
Return the index of the new orbital.

This form always reads a `FractCoord` as a location, never as the name of a site.

# Arguments
* `uc ::UnitCell{S, O}`
* `orbitalname ::O`
* `coord ::FractCoord`

# Optional Arguments
* `sitename`: name of the site to add, if there is no site at `coord`
* `tol=√ϵ`: tolerance in comparing `coord` with the coordinates of the sites
"""
function addorbital!(
    uc::UnitCell{S, O},
    orbitalname::O,
    coord::FractCoord;
    sitename=orbitalname,
    tol::Real=Base.rtoldefault(Float64),
) where {S, O}
    return _addorbitalat!(uc, orbitalname, coord, sitename, tol)
end


# Resolves the ambiguity with `addorbital!(unitcell, orbitalname, sitename)` when a
# `FractCoord` is a valid name of a site.
function addorbital!(
    uc::UnitCell{S, O},
    orbitalname::O,
    coord::FractCoord;
    sitename=orbitalname,
    tol::Real=Base.rtoldefault(Float64),
) where {S>:FractCoord, O}
    return _addorbitalat!(uc, orbitalname, coord, sitename, tol)
end


function _addorbitalat!(uc::UnitCell{S, O}, orbitalname::O, coord::FractCoord, sitename, tol::Real) where {S, O}
    if dimension(coord) != dimension(uc)
        throw(ArgumentError("coord has wrong dimension"))
    elseif haskey(uc.orbitalindices, orbitalname)
        throw(ArgumentError("duplicate orbital name"))
    end
    (siteindex, R) = findsiteindex(uc, coord; tol=tol)
    if siteindex > 0
        iszero(R) || throw(ArgumentError(
            "site $(getsitename(uc, siteindex)) is at $(getsitecoord(uc, siteindex)), " *
            "which differs from $(coord) by the lattice vector $(R)"
        ))
    else
        sitename isa S || throw(ArgumentError(
            "there is no site at $(coord), and $(repr(sitename)) is not a valid name " *
            "of a new site (the site type is $(S)); give `sitename`"
        ))
        siteindex = addsite!(uc, sitename, coord)
    end
    return addorbital!(uc, orbitalname, siteindex)
end


"""
    hasorbital(unitcell, name)

Test whether the unit cell contains the orbital of given name.

# Arguments
* `uc ::UnitCell{S, O}`
* `name ::O`
"""
function hasorbital(uc::UnitCell{S, O}, name::O) where {S, O}
    return haskey(uc.orbitalindices, name)
end


"""
    getorbitalindex(unitcell, name)

Get the index of the given orbital.

# Arguments
* `uc ::UnitCell{S, O}`
* `name ::O`
"""
function getorbitalindex(uc::UnitCell{S, O}, name::O) where {S, O}
    return uc.orbitalindices[name]
end


"""
    getorbital(unitcell, name)
    getorbital(unitcell, index)

Get the orbital (its name and the index of its site) with the given name or index.

# Arguments
* `uc ::UnitCell{S, O}`
* `name ::O` or `index ::Integer`

# Return
* `(orbitalname, siteindex)`
"""
function getorbital(uc::UnitCell{S, O}, name::O) where {S, O}
    return uc.orbitals[uc.orbitalindices[name]]
end


function getorbital(uc::UnitCell, index::Integer)
    return uc.orbitals[index]
end


"""
    getorbitalname(unitcell, index)

Get the name of the orbital at the given index.

# Arguments
* `uc ::UnitCell`
* `index ::Integer`
"""
function getorbitalname(uc::UnitCell, index::Integer)
    return uc.orbitals[index][1]
end


"""
    getorbitalsiteindex(unitcell, index)

Get the index of the site which the orbital at the given index belongs to.

# Arguments
* `uc ::UnitCell`
* `index ::Integer`
"""
function getorbitalsiteindex(uc::UnitCell, index::Integer)
    return uc.orbitals[index][2]
end


"""
    getorbitalcoord(unitcell, index)

Get the fractional coordinates of the orbital at the given index, i.e. those of its site.

# Arguments
* `uc ::UnitCell`
* `index ::Integer`

# Return
* `FractCoord`
"""
function getorbitalcoord(uc::UnitCell, index::Integer)
    return getsitecoord(uc, getorbitalsiteindex(uc, index))
end


"""
    getorbitalcoord(unitcell, name)

Get the fractional coordinates of the orbital of the given name, i.e. those of its site.

# Arguments
* `uc ::UnitCell{S, O}`
* `name ::O`

# Return
* `FractCoord`
"""
function getorbitalcoord(uc::UnitCell{S, O}, name::O) where {S, O}
    return getorbitalcoord(uc, getorbitalindex(uc, name))
end


"""
    getorbitalindexcoord(unitcell, name)

Get the index and the fractional coordinates of the orbital of the given name.

# Arguments
* `uc ::UnitCell{S, O}`
* `name ::O`

# Return
* `(index, coord)`
"""
function getorbitalindexcoord(uc::UnitCell{S, O}, name::O) where {S, O}
    index = getorbitalindex(uc, name)
    return (index, getorbitalcoord(uc, index))
end


"""
    fract2carte(unitcell, fractcoord)

# Arguments
* `unitcell::UnitCell`
* `fractcoord::FractCoord`
"""
function fract2carte(unitcell::UnitCell, fc::FractCoord)::CarteCoord
    if dimension(unitcell) != dimension(fc)
        throw(ArgumentError("unitcell and fractcoord must have the same dimension"))
    end
    mc = fc.whole + fc.fraction
    cc = unitcell.latticevectors * mc
    return CarteCoord(cc)
end


"""
    carte2fract(unitcell, cartecoord; tol=√ϵ)

# Arguments
* `unitcell::UnitCell`
* `cc::CarteCoord`
* `tol::Real=Base.rtoldefault(Float64)`
"""
function carte2fract(
    unitcell::UnitCell, cc::CarteCoord;
    tol::Real=Base.rtoldefault(Float64)
)
    if dimension(unitcell) != length(cc)
        throw(ArgumentError("unitcell and cartecoord must have the same dimension"))
    end
    fc = transpose(unitcell.reducedreciprocallatticevectors) * cc
    w = Int[fld(x, 1) for x in fc]
    f = Float64[mod(x, 1) for x in fc]
    return FractCoord(w, f; tol=tol)
end


"""
    whichunitcell(unitcell, name, cartecoord; tol=√ϵ)

# Return
- `Vector{Int}`: the integer coordinate of the unitcell that the specified site/cartesian
  coordinate belongs to.
"""
function whichunitcell(
    uc::UnitCell{O},
    name::O,
    cc::CarteCoord;
    tol::Real=Base.rtoldefault(Float64)
) where {O}
    fc1 = getsitecoord(uc, name)
    fc2 = carte2fract(uc, cc)
    if !_isapprox_fraction(fc1.fraction, fc2.fraction; atol=tol)
        throw(ArgumentError("$(fc1.fraction) != $(fc2.fraction) [tol=$(tol)]"))
    end
    R = fc2.whole - fc1.whole
    return R
end


"""
    whichunitcell(unitcell, name, fractcoord; tol=√ϵ)

# Return
- `Vector{Int}`: the integer coordinate of the unitcell that the specified site/fractional
  coordinate belongs to.
"""
function whichunitcell(
    uc::UnitCell{O},
    name::O,
    fc::FractCoord;
    tol::Real=Base.rtoldefault(Float64)
) where {O}
    fc1 = getsitecoord(uc, name)
    fc2 = fc
    if !_isapprox_fraction(fc1.fraction, fc2.fraction; atol=tol)
        throw(ArgumentError("$(fc1.fraction) != $(fc2.fraction) [tol=$(tol)]"))
    end
    R = fc2.whole - fc1.whole
    return R
end


"""
    momentumgrid(unitcell, shape)

Generate an n-dimensional grid of momenta of given shape.

Returns an n-dimensional array of the following form:
```math
   k[i_1, i_2, \\ldots ] = G \\cdot ( \\frac{i_1}{n_1}, \\frac{i_2}{n_2}, \\ldots )
````
where G is the reciprocal lattice vector
"""
function momentumgrid(uc::UnitCell, shape::AbstractVector{<:Integer})
    if length(shape) != dimension(uc)
        throw(ArgumentError("dimension mismatch"))
    elseif !all((x) -> x>0, shape)
        throw(ArgumentError("shape should be positive"))
    end
    ranges = [range(0,stop=1,length=n+1)[1:end-1] for n in shape]
    cubicgrid = map((x) -> [x...], Base.product(ranges...))
    momentumgrid = map((x) -> uc.reciprocallatticevectors * x, cubicgrid)
    return momentumgrid
end


function Base.show(io::IO, uc::UnitCell)
    print(
        io, "UnitCell(", dimension(uc), "D, ", numsites(uc), " sites, ",
        numorbitals(uc), " orbitals)",
    )
end


function Base.:(==)(lhs::UnitCell{O}, rhs::UnitCell{O}) where O
    return (
        lhs.latticevectors == rhs.latticevectors &&
        lhs.sites == rhs.sites &&
        lhs.orbitals == rhs.orbitals
    )
end


"""
    findsiteindex(unitcell::UnitCell, fc::FractCoord; tol=√ϵ)

Find the index of the site, and the unitcell coordinate at the specified fractional coordinate.

# Arguments
- `unitcell::UnitCell`
- `fc::FractCoord`

# Returns
- `(site_index, unitcell_vector)`, or `(-1, [])` if not found.
"""
function findsiteindex(
    unitcell::UnitCell,
    fc::FractCoord;
    tol::Real=Base.rtoldefault(Float64)
)
    i = findfirst(
        site -> _isapprox_fraction(site[2].fraction, fc.fraction; atol=tol),
        unitcell.sites
    )
    if i !== nothing
        (orbname, orbfc) = unitcell.sites[i]
        return (i, fc.whole - orbfc.whole)
    else
        return (-1, Int[])
    end
end
