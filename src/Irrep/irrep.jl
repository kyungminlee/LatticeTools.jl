export IrrepData

export AbstractSymmetryIrrepComponent
export IrrepComponent

export group_order
export get_irrep_components
export get_irrep_iterator
export little_symmetry
export make_product_irrep

"""
    IrrepData

Irreps of a finite group.

# Fields
* `group::FiniteGroup`
* `conjugacy_classes::Vector{Vector{Int}}`
* `character_table::Matrix`: rows are the irreps, and columns the conjugacy classes
* `irreps::Vector{Vector{Matrix{ComplexF64}}}`: `irreps[i][g]` is the matrix of the `g`th
  element of the group in the `i`th irrep
"""
struct IrrepData
    group::FiniteGroup
    conjugacy_classes::Vector{Vector{Int}}
    character_table::Matrix
    irreps::Vector{Vector{Matrix{ComplexF64}}}
end


"""
    AbstractSymmetryIrrepComponent

Abstract type for symmetry irrep component.
"""
abstract type AbstractSymmetryIrrepComponent end


"""
    IrrepComponent{SymmetryType}

Represent an irrep component.
Consider a symmetry `S`, and  the i'th irrep Γᵢ, which has D dimensions.
The d-dimensional component (1 ≤ d ≤ D) is represented by `IrrepComponent(S, i, d)`.
This type serves as a subscript for iterating over all components of all irreps.

# Parameters
* `SymmetryType<:SymmetryOrEmbedding`

# Fields
* `symmetry::SymmetryType`
* `irrep_index::Int`
* `irrep_component::Int`
"""
struct IrrepComponent{SymmetryType<:SymmetryOrEmbedding}<:AbstractSymmetryIrrepComponent
    symmetry::SymmetryType
    irrep_index::Int
    irrep_component::Int

    function IrrepComponent(
        sym::S,
        irrep_index::Integer,
        irrep_compo::Integer=1,
    ) where {S<:SymmetryOrEmbedding}
        if !(1 <= irrep_index <= num_irreps(sym))
            throw(ArgumentError("irrep index must be between 1 and $(num_irreps(sym))"))
        elseif !(1 <= irrep_compo <= irrep_dimension(sym, irrep_index))
            throw(ArgumentError("irrep component must be between 1 and $(irrep_dimension(sym, irrep_index))"))
        end
        return new{S}(sym, irrep_index, irrep_compo)
    end
end


function Base.show(io::IO, sic::IrrepComponent)
    print(
        io, "IrrepComponent(", sic.symmetry, ", irrep ", sic.irrep_index,
        ", component ", sic.irrep_component, ")",
    )
end


function Base.:(==)(lhs::IrrepComponent, rhs::IrrepComponent)
    return (
        lhs.symmetry == rhs.symmetry &&
        lhs.irrep_index == rhs.irrep_index &&
        lhs.irrep_component == rhs.irrep_component
    )
end


"""
    group_order(sic::IrrepComponent)

Get order of the symmetry group of `sic`.
"""
GroupTools.group_order(sic::IrrepComponent) = group_order(sic.symmetry)


"""
    get_irrep_components(sym::SymmetryOrEmbedding)

Return a generator which gives `IrrepComponent(sym, irrep_index, irrep_component)`.
"""
function get_irrep_components(sym::SymmetryOrEmbedding)
    return (
        IrrepComponent(sym, irrep_index, irrep_compo)
        for irrep_index in 1:num_irreps(sym)
        for irrep_compo in 1:irrep_dimension(sym, irrep_index)
    )
end


"""
    get_irrep_iterator(sic::IrrepComponent)

Return a generator which gives (element, amplitude),
where amplitude is the irrep component of `element`.
"""
function get_irrep_iterator(sic::IrrepComponent)
    sym = sic.symmetry
    elems = elements(sic.symmetry)
    irrep_components = let irrep = irrep(sym, sic.irrep_index),
                           c = sic.irrep_component
                           [m[c, c] for m in irrep]
                       end
    @assert length(elems) == length(irrep_components)
    return zip(elems, irrep_components)
end


function get_irrep_iterator(sym::SymmetryOrEmbedding, index::Integer, component::Integer=1)
    elems = elements(sym)
    irrep_components = [m[component, component] for m in irrep(sym, index)]
    @assert length(elems) == length(irrep_components)
    return zip(elems, irrep_components)
end


"""
    little_group_elements(tsic, psym)

Return little group elements (i.e. indices) of `psym` corresponding to the irrep of translation symmetry specified by `tsic`.
`tsic` and `psym` are either
- `IrrepComponent{FiniteTranslationSymmetry}` and `PointSymmetry`, or
- `IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}}` and `SymmetryEmbedding{PointSymmetry}`
"""
function little_group_elements(
    tsic::IrrepComponent{FiniteTranslationSymmetry},
    psym::PointSymmetry,
) ::Vector{Int}
    return little_group_elements(tsic.symmetry, tsic.irrep_index, psym)
end


function little_group_elements(
    tsic::IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}},
    psymbed::SymmetryEmbedding{PointSymmetry}
)::Vector{Int}
    return little_group_elements(
        symmetry(tsic.symmetry),
        tsic.irrep_index,
        symmetry(psymbed)
    )
end


"""
    little_group(tsic, psym)

Return the `FiniteGroup` object that corresponds to the little group of `psym` at `tsic`.
"""
function little_group(
    tsic::IrrepComponent{FiniteTranslationSymmetry},
    psym::PointSymmetry,
)::FiniteGroup
    return little_group(tsic.symmetry, tsic.irrep_index, psym)
end


"""
    little_group(tsic, psymbed)

Return the `FiniteGroup` object that corresponds to the little group of `psymbed` at `tsic`.
"""
function little_group(
    tsic::IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}},
    psymbed::SymmetryEmbedding{PointSymmetry},
)::FiniteGroup
    return little_group(symmetry(tsic.symmetry), tsic.irrep_index, symmetry(psymbed))
end


"""
    little_symmetry(tsic, psym)

Return the `PointSymmetry` object that corresponds to the little group of psym at `tsic`.
"""
function little_symmetry(
    tsic::IrrepComponent{FiniteTranslationSymmetry},
    psym::PointSymmetry,
)::PointSymmetry
    return little_symmetry(tsic.symmetry, tsic.irrep_index, psym)
end


function little_symmetry(
    tsic::IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}},
    psymbed::SymmetryEmbedding{PointSymmetry},
)::SymmetryEmbedding{PointSymmetry}
    psym_little = little_symmetry(symmetry(tsic.symmetry), tsic.irrep_index, symmetry(psymbed))
    return embed(psymbed.lattice, psym_little)
end


"""
    iscompatible(tsic, psym)

Test whether the point symmetry `psym` is compatible with the irrep component `tsic`
(i.e. momentum) of the translation symmetry.
"""
function iscompatible(
    tsic::IrrepComponent{FiniteTranslationSymmetry},
    psym::PointSymmetry,
)::Bool
    return iscompatible(tsic.symmetry, tsic.irrep_index, psym)
end


function iscompatible(
    tsic::IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}},
    psymbed::SymmetryEmbedding{PointSymmetry},
)::Bool
    return (
        iscompatible(tsic.symmetry, psymbed) &&
        iscompatible(symmetry(tsic.symmetry), tsic.irrep_index, symmetry(psymbed))
    )
end


"""
    make_product_irrep(irrep_iterators...; tol=√ϵ)

Combine iterators of `(operation, amplitude)` (see [`get_irrep_iterator`](@ref)) into a
vector of `(operation, amplitude)` of their product: for every combination of elements
`(s, ϕs), (t, ϕt), ..., (p, ϕp)` with nonzero amplitudes, one from each iterator, the
result contains `(p * ... * t * s, ϕp * ... * ϕt * ϕs)`.

# Arguments
* `irrep_iterators...`: iterators of `(operation, amplitude)`
* `tol::Real=Base.rtoldefault(Float64)`: tolerance for an amplitude to be considered zero
"""
function make_product_irrep(irrep_iterators...; tol::Real=Base.rtoldefault(Float64))
    nested_symops_and_amplitude_list = [
        [(x, y) for (x, y) in irrep_iterator if !isapprox(y, zero(y); atol=tol)]
            for irrep_iterator in irrep_iterators
    ]
    symops_and_amplitudes = [
        (prod(reverse([op for (op, amp) in elems])), prod(amp for (op, amp) in elems))
            for elems in Iterators.product(nested_symops_and_amplitude_list...)
            # elems has the form of ((s, phis), (t, phit), (p, phit), ...)
            # we want the resulting element to be (p*t*s, ϕp*ϕt*ϕs). the phase commutes, while operations do not necessarily. 
    ]
    return symops_and_amplitudes
end
