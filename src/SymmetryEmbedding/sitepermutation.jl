export AbstractSymmetryOperationEmbedding
export AbstractSpaceSymmetryOperationEmbedding

export SitePermutation

export embed
export isidentity

"""
    AbstractSymmetryOperationEmbedding <: AbstractSymmetryOperation

Abstract type for a symmetry operation embedded onto a lattice, i.e. its action on the
sites of the lattice.
"""
abstract type AbstractSymmetryOperationEmbedding <: AbstractSymmetryOperation end

"""
    AbstractSpaceSymmetryOperationEmbedding <: AbstractSymmetryOperationEmbedding

Abstract type for an embedding of a space symmetry operation (translation, point, or
space operation) onto a lattice. See [`SitePermutation`](@ref).
"""
abstract type AbstractSpaceSymmetryOperationEmbedding <: AbstractSymmetryOperationEmbedding end


"""
    SitePermutation

Represents a permutation of sites as a symmetry operation of a lattice.

# Fields
* `permutation::Permutation`
"""
struct SitePermutation <: AbstractSpaceSymmetryOperationEmbedding
    permutation::Permutation
    SitePermutation(p::Permutation) = new(p)
    SitePermutation(p::AbstractVector{<:Integer}) = new(Permutation(p))
end

Base.:(==)(lhs::SitePermutation, rhs::SitePermutation) = lhs.permutation == rhs.permutation
Base.:(*)(lhs::SitePermutation, rhs::SitePermutation) = SitePermutation(lhs.permutation * rhs.permutation)
Base.:(^)(lhs::SitePermutation, rhs::Integer) = SitePermutation(lhs.permutation^rhs)
Base.inv(sp::SitePermutation) = SitePermutation(inv(sp.permutation))

# import Base.isless

Base.hash(arg::SitePermutation, h::UInt) = hash(SitePermutation, hash(arg.permutation, h))

(p::SitePermutation)(i::Integer) = p.permutation(i)

Base.size(p::SitePermutation, args...; kwargs...) = size(p.permutation, args...; kwargs...)


"""
    embed(lattice, translation_operation)

Embed the simplest version of integer translation (no mapping between sites etc.)
"""
function embed(lattice::Lattice, top::TranslationOperation{<:Integer})
    p = zeros(Int, numsites(lattice.supercell))
    for (site_index1, ((site_name1, uc_coord1), _)) in enumerate(lattice.supercell.sites)
        _, uc_coord2 = lattice.hypercube.wrap( top(uc_coord1) )
        site_index1 = getsiteindex(lattice.supercell, (site_name1, uc_coord1))
        site_index2 = getsiteindex(lattice.supercell, (site_name1, uc_coord2))
        p[site_index1] = site_index2
    end
    return SitePermutation(p)
end


"""
    embed(lattice, point_operation)

Embed the simplest version of point operation. (no local unitary operation)
"""
function embed(lattice::Lattice, pop::PointOperation{<:Integer})
    site_map = findsitemap(lattice.unitcell, pop)
    if isnothing(site_map)
        throw(ArgumentError("lattice not compatible with $pop"))
    end
    p = zeros(Int, numsites(lattice.supercell))
    for (i, (j, dR)) in enumerate(site_map)
        namei = getsitename(lattice.unitcell, i)
        namej = getsitename(lattice.unitcell, j)
        for Ri in lattice.bravais_coordinates
            _, Rj = lattice.hypercube.wrap(pop.matrix * Ri + dR)
            i_super = lattice.supercell.siteindices[(namei, Ri)]
            j_super = lattice.supercell.siteindices[(namej, Rj)]
            p[i_super] = j_super
        end
    end
    return SitePermutation(p)
end


"""
    embed(lattice, sop::SpaceOperation{<:Integer, <:Integer})

Embed the space operation `{M|t}`, which is the point operation `M` followed by the
translation `t`.
"""
function embed(lattice::Lattice, sop::SpaceOperation{<:Integer, <:Integer})
    return embed(lattice, TranslationOperation(sop.translation)) * embed(lattice, PointOperation(sop.matrix))
end


"""
    isidentity(perm::SitePermutation)

Test whether `perm` is an identity.
"""
isidentity(perm::SitePermutation) = isidentity(perm.permutation)
