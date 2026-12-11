# Symmetry Embedding

## SitePermutation

```@docs
AbstractSymmetryOperationEmbedding
AbstractSpaceSymmetryOperationEmbedding
SitePermutation
```

```@docs
embed(::Lattice, ::TranslationOperation{<:Integer})
embed(::Lattice, ::PointOperation{<:Integer})
embed(::Lattice, ::SpaceOperation{<:Integer, <:Integer})
isidentity(::SitePermutation)
```


## SymmetryEmbedding

```@docs
AbstractSymmetryEmbedding
SymmetryEmbedding
```

```@docs
elements(::SymmetryEmbedding)
element(::SymmetryEmbedding, ::Vararg{Any})
symmetry(::SymmetryEmbedding)
generator_elements(::SymmetryEmbedding)
```

```@docs
group_order(::SymmetryEmbedding, ::Vararg{Any})
group_multiplication_table(::SymmetryEmbedding, ::Vararg{Any})
generator_indices(::SymmetryEmbedding, ::Vararg{Any})
element_names(::SymmetryEmbedding, ::Vararg{Any})
element_name(::SymmetryEmbedding, ::Vararg{Any})
character_table(::SymmetryEmbedding, ::Vararg{Any})
irreps(::SymmetryEmbedding, ::Vararg{Any})
irrep(::SymmetryEmbedding, ::Vararg{Any})
irrep_dimension(::SymmetryEmbedding, ::Vararg{Any})
num_irreps(::SymmetryEmbedding, ::Vararg{Any})
numirreps(::SymmetryEmbedding, ::Vararg{Any})
irrepcount(::SymmetryEmbedding, ::Vararg{Any})
```

```@docs
fractional_momentum(::SymmetryEmbedding{FiniteTranslationSymmetry}, ::Vararg{Any})
iscompatible(::SymmetryEmbedding{FiniteTranslationSymmetry}, ::SymmetryEmbedding{PointSymmetry})
iscompatible(::SymmetryEmbedding{FiniteTranslationSymmetry}, ::Int, ::SymmetryEmbedding{PointSymmetry})
little_group_elements(::SymmetryEmbedding{FiniteTranslationSymmetry}, ::SymmetryEmbedding{PointSymmetry})
little_group_elements(::SymmetryEmbedding{FiniteTranslationSymmetry}, ::Int, ::SymmetryEmbedding{PointSymmetry})
little_symmetry(::SymmetryEmbedding{FiniteTranslationSymmetry}, ::SymmetryEmbedding{PointSymmetry})
little_symmetry(::SymmetryEmbedding{FiniteTranslationSymmetry}, ::Int, ::SymmetryEmbedding{PointSymmetry})
symmetry_name(::SymmetryEmbedding)
```

## Embedding a Symmetry onto a Lattice

```@docs
embed(::Lattice, ::FiniteTranslationSymmetry) 
embed(::Lattice, ::PointSymmetry)
embed(::Lattice, ::SymmorphicSymmetry)
SymmorphicSymmetryEmbedding
translation_symmetry_embedding(::Lattice)
```

## findsitemap

```@docs
findsitemap
```
