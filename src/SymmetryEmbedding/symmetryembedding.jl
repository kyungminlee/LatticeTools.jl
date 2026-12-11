export AbstractSymmetryEmbedding

export SymmetryEmbedding

export embed
export element, elements
export symmetry
export generator_elements, generator_indices
export fractional_momentum

"""
    AbstractSymmetryEmbedding

Abstract type for an embedding of a symmetry onto a lattice, whose elements are the
embeddings of the elements of the symmetry.
"""
abstract type AbstractSymmetryEmbedding end

const SymmetryOrEmbedding = Union{<:AbstractSymmetry, <:AbstractSymmetryEmbedding}

"""
    SymmetryEmbedding{SymmetryType<:AbstractSymmetry}

# Fields
- `lattice::Lattice`
- `symmetry::SymmetryType`
- `elements::Vector{SitePermutation}`
"""
struct SymmetryEmbedding{SymmetryType}<:AbstractSymmetryEmbedding
    lattice::Lattice
    symmetry::SymmetryType
    elements::Vector{SitePermutation}

    @doc """
        SymmetryEmbedding(lattice::Lattice, symmetry::SymmetryType)

    Construct a `SymmetryEmbedding`.
    """
    function SymmetryEmbedding(
        lattice::Lattice,
        symmetry::SymmetryType,
    ) where {SymmetryType<:AbstractSymmetry}
        if !iscompatible(lattice, symmetry)
            throw(ArgumentError("lattice and symmetry are not compatible"))
        end
        elems = [embed(lattice, elem) for elem in elements(symmetry)]
        if !allunique(elems)
            if isa(symmetry, PointSymmetry)
                reduced_elements = SitePermutation[]
                for elem in elems
                    if !in(elem, reduced_elements)
                        push!(reduced_elements, elem)
                    end
                end
                reduced_group = FiniteGroup(generate_multiplication_table(reduced_elements))
                isomorphic_group_names = String[]
                for i in 1:32
                    target_symmetry = PointSymmetryDatabase.get(i)
                    if !isnothing(group_isomorphism(reduced_group, target_symmetry.group))
                        push!(isomorphic_group_names, target_symmetry.hermann_mauguin)
                    end
                end
                @warn "Lattice $(lattice.hypercube.shape_matrix) is too small for $(symmetry_name(symmetry)) (embedding not faithful).\n"*
                      "Reduced point group isomorphic to: $(join(isomorphic_group_names, ", "))" # COV_EXCL_LINE
            else
                @warn "Lattice $(lattice.hypercube.shape_matrix) is too small for $(symmetry_name(symmetry)) (embedding not faithful)." # COV_EXCL_LINE
            end
        end
        new{SymmetryType}(lattice, symmetry, elems)
    end
end

function Base.show(io::IO, symbed::SymmetryEmbedding)
    print(
        io, "SymmetryEmbedding(", symbed.symmetry, ", ",
        numsite(symbed.lattice.supercell), " sites)",
    )
end


Base.eltype(::SymmetryEmbedding) = SitePermutation
Base.valtype(::SymmetryEmbedding) = SitePermutation
Base.eltype(::Type{<:SymmetryEmbedding}) = SitePermutation
Base.valtype(::Type{<:SymmetryEmbedding}) = SitePermutation

"""
    elements(symbed::SymmetryEmbedding)

Get elements of the symmetry embedding
"""
elements(symbed::SymmetryEmbedding) = symbed.elements

"""
    element(symbed::SymmetryEmbedding, g...)

Get the `g`th element of the symmetry embedding.
"""
element(symbed::SymmetryEmbedding, g...) = symbed.elements[g...]

"""
    symmetry(symbed::SymmetryEmbedding)

Return the underlying symmetry of the symmetry embedding
"""
symmetry(symbed::SymmetryEmbedding) = symbed.symmetry

"""
    generator_elements(symbed::SymmetryEmbedding)

Get the generators of the symmetry embedding, based on the generators of the underlying
symmetry. The embedding is not required to be faithful (it can be many-to-one), in which
case the return value may contain duplicates.
"""
generator_elements(symbed::SymmetryEmbedding) = element(symbed, generator_indices(symbed))


function Base.:(==)(lhs::SymmetryEmbedding{S}, rhs::SymmetryEmbedding{S}) where S
    return lhs.lattice == rhs.lattice && lhs.symmetry == rhs.symmetry && lhs.elements == rhs.elements
end


Base.iterate(sym::SymmetryEmbedding) = iterate(elements(sym))
Base.iterate(sym::SymmetryEmbedding, i) = iterate(elements(sym), i)


Base.length(sym::SymmetryEmbedding) = length(elements(sym))


for f in [
    :group_order,
    :group_multiplication_table,
    :element_names,
    :element_name,
    :generator_indices,
    :character_table,
    :irreps,
    :irrep,
    :irrep_dimension,
    :num_irreps, :numirreps, :irrepcount,
]
    eval(quote
        @doc """
            $($f)(::SymmetryEmbedding, args...)

        Calls `$($f)` for the underlying symmetry.
        See [`$($f)(::FiniteTranslationSymmetry)`](@ref), [`$($f)(::PointSymmetry)`](@ref).
        """
        ($f)(symbed::SymmetryEmbedding, args...) = ($f)(symmetry(symbed), args...)
    end)
end


"""
    fractional_momentum(symbed::SymmetryEmbedding{FiniteTranslationSymmetry}, args...)

Return fractional momentum(s) of the translation symmetry embedding.
"""
function fractional_momentum(symbed::SymmetryEmbedding{FiniteTranslationSymmetry}, args...)
    return fractional_momentum(symmetry(symbed), args...)
end


"""
    iscompatible(tsymbed, psymbed)

Check whether the point symmetry embedding `psymbed` is compatible with
the translation symmetry embedding `tsymbed`, i.e. whether they have
the same "lattice".
"""
function iscompatible(
    tsymbed::SymmetryEmbedding{FiniteTranslationSymmetry},
    psymbed::SymmetryEmbedding{PointSymmetry},
)::Bool
    return tsymbed.lattice == psymbed.lattice
end


"""
    iscompatible(tsymbed, tsym_irrep_index, psymbed)

Check whether the point symmetry embedding `psymbed` is compatible with
the translation symmetry irrep defined by `tsym_irrep_index` and `symmetry(tsymbed)`.
In other words, test whether every element of `psymbed` belongs to the little group of the
momentum of the irrep.
"""
function iscompatible(
    tsymbed::SymmetryEmbedding{FiniteTranslationSymmetry},
    tsym_irrep_index::Integer,
    psymbed::SymmetryEmbedding{PointSymmetry},
)::Bool
    !iscompatible(tsymbed, psymbed) && return false
    return little_group_elements(tsymbed, tsym_irrep_index, psymbed) == 1:group_order(psymbed)
end


"""
    little_group_elements(tsymbed, psymbed)
"""
function little_group_elements(
    tsymbed::SymmetryEmbedding{FiniteTranslationSymmetry},
    psymbed::SymmetryEmbedding{PointSymmetry},
)
    if !iscompatible(tsymbed, psymbed)
        throw(ArgumentError("translation and point symmetry-embeddings not compatible"))
    end
    return little_group_elements(symmetry(tsymbed), symmetry(psymbed))
end


"""
    little_group_elements(tsymbed, tsym_irrep_index, psymbed)
"""
function little_group_elements(
    tsymbed::SymmetryEmbedding{FiniteTranslationSymmetry},
    tsym_irrep_index::Integer,
    psymbed::SymmetryEmbedding{PointSymmetry},
)
    if !iscompatible(tsymbed, psymbed)
        throw(ArgumentError("translation and point symmetry-embeddings not compatible"))
    end
    return little_group_elements(symmetry(tsymbed), tsym_irrep_index, symmetry(psymbed))
end


"""
    little_symmetry(tsymbed, psymbed)
"""
function little_symmetry(
    tsymbed::SymmetryEmbedding{FiniteTranslationSymmetry},
    psymbed::SymmetryEmbedding{PointSymmetry},
)
    if !iscompatible(tsymbed, psymbed)
        throw(ArgumentError("translation and point symmetry-embeddings not compatible"))
    end
    psym_little = little_symmetry(symmetry(tsymbed), symmetry(psymbed))
    return SymmetryEmbedding(psymbed.lattice, psym_little)
end


"""
    little_symmetry(tsymbed, tsym_irrep_index, psymbed)
"""
function little_symmetry(
    tsymbed::SymmetryEmbedding{FiniteTranslationSymmetry},
    tsym_irrep_index::Integer,
    psymbed::SymmetryEmbedding{PointSymmetry},
)
    if !iscompatible(tsymbed, psymbed)
        throw(ArgumentError("translation and point symmetry-embeddings not compatible"))
    end
    psym_little = little_symmetry(symmetry(tsymbed), tsym_irrep_index, symmetry(psymbed))
    return SymmetryEmbedding(psymbed.lattice, psym_little)
end


"""
    symmetry_name(arg::SymmetryEmbedding)

Return the name of the symmetry embedding.
"""
function symmetry_name(arg::SymmetryEmbedding)
    return "Embed[$(symmetry_name(symmetry(arg))) on $(arg.lattice.hypercube.shape_matrix)"*
        " with $(numsite(arg.lattice.unitcell)) sites]"
end


"""
    embed(lattice::Lattice, tsym::FiniteTranslationSymmetry)

Embed translation symmetry `tsym` to lattice.
"""
embed(lattice::Lattice, tsym::FiniteTranslationSymmetry) = SymmetryEmbedding(lattice, tsym)


"""
    embed(lattice::Lattice, psym::PointSymmetry)

Embed point symmetry `psym` to lattice.
"""
embed(lattice::Lattice, psym::PointSymmetry) = SymmetryEmbedding(lattice, psym)


"""
    translation_symmetry_embedding(lattice::Lattice)
"""
function translation_symmetry_embedding(lattice::Lattice)
    tsym = FiniteTranslationSymmetry(lattice)
    return embed(lattice, tsym)
end
