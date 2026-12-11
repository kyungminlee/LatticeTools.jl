# Symmetry

```@meta
CurrentModule = LatticeTools
```


## FiniteTranslationSymmetry

```@docs
FiniteTranslationSymmetry
TranslationSymmetry
```

### Constructors
```@docs
FiniteTranslationSymmetry(::Matrix{Int})
FiniteTranslationSymmetry(::Lattice)
FiniteTranslationSymmetry(::Hypercube)
FiniteTranslationSymmetry(::Hypercube, ::Matrix{Int})
```

### Common Functions for Symmetry
```@docs
dimension(::FiniteTranslationSymmetry)
elements(::FiniteTranslationSymmetry)
element(::FiniteTranslationSymmetry, ::Any)
element_names(::FiniteTranslationSymmetry)
element_name(::FiniteTranslationSymmetry, ::Any)
group(::FiniteTranslationSymmetry)
group_order(::FiniteTranslationSymmetry, ::Vararg{Any})
group_multiplication_table(::FiniteTranslationSymmetry)
generator_indices(::FiniteTranslationSymmetry)
generator_elements(::FiniteTranslationSymmetry)
symmetry_name(::FiniteTranslationSymmetry)
symmetry_product(::FiniteTranslationSymmetry)
```

### Irreducible Representations
```@docs
character_table(::FiniteTranslationSymmetry)
irreps(::FiniteTranslationSymmetry)
irrep(::FiniteTranslationSymmetry, ::Any)
num_irreps(::FiniteTranslationSymmetry)
numirreps(::FiniteTranslationSymmetry)
irrepcount(::FiniteTranslationSymmetry)
irrep_dimension(::FiniteTranslationSymmetry, ::Integer)
```

### Functions Specific to Translation Symmetry
```@docs
fractional_momentum(::FiniteTranslationSymmetry, ::Vararg{Any})
isbragg(::AbstractVector{<:Integer}, ::AbstractVector{<:Integer}, ::AbstractVector{<:Integer})
isbragg(::AbstractVector{<:Integer}, ::AbstractVector{<:Integer}, ::AbstractVector{<:AbstractVector{<:Integer}})
isbragg(::AbstractVector{<:Rational}, ::AbstractVector{<:Integer})
isbragg(::AbstractVector{<:Rational}, ::AbstractVector{<:AbstractVector{<:Integer}})
isbragg(::FiniteTranslationSymmetry, ::Integer, ::TranslationOperation{<:Integer})
isbragg(::FiniteTranslationSymmetry, ::Integer, ::AbstractVector{<:TranslationOperation{<:Integer}})
```

## PointSymmetry

```@docs
PointSymmetry
```

### Common Functions for Symmetry
```@docs
dimension(::PointSymmetry)
elements(::PointSymmetry)
element(::PointSymmetry, ::Any)
element_names(::PointSymmetry)
element_name(::PointSymmetry, ::Any)
group(::PointSymmetry)
group_order(::PointSymmetry, ::Vararg{Any})
group_multiplication_table(::PointSymmetry)
generator_indices(::PointSymmetry)
generator_elements(::PointSymmetry)
symmetry_name(::PointSymmetry)
symmetry_product(::PointSymmetry)
```

### Irreducible Representations
```@docs
character_table(::PointSymmetry)
irreps(::PointSymmetry)
irrep(::PointSymmetry, ::Integer)
num_irreps(::PointSymmetry)
numirreps(::PointSymmetry)
irrepcount(::PointSymmetry)
irrep_dimension(::PointSymmetry, ::Integer)
irrep_name(::PointSymmetry, ::Integer)
irrep_names(::PointSymmetry)
mulliken_symbol
```

### Projection to Subspace
```@docs
project(::PointSymmetry, ::Matrix{Int})
```

## Little Symmetry

```@docs
little_group_elements
little_group
little_symmetry
```


## Compatibility

```@docs
iscompatible
```


## PointSymmetryDatabase

```@docs
LatticeTools.PointSymmetryDatabase
LatticeTools.PointSymmetryDatabase.get2d
LatticeTools.PointSymmetryDatabase.get3d
LatticeTools.PointSymmetryDatabase.find2d
LatticeTools.PointSymmetryDatabase.find3d
LatticeTools.PointSymmetryDatabase.findindex2d(::AbstractVector{<:AbstractString})
LatticeTools.PointSymmetryDatabase.findindex3d(::AbstractVector{<:AbstractString})
LatticeTools.read_point_symmetry(::AbstractDict)
```


## IrrepDatabase

```@docs
LatticeTools.IrrepDatabase
IrrepData
```


## Symmorphic Symmetry

```@docs
SymmorphicSymmetry
```

## Operators


```@docs
symmetry_product(::SymmorphicSymmetry{FiniteTranslationSymmetry, PointSymmetry, S}) where {S<:SpaceOperation{<:Integer}}
```

```@docs
group(::SymmorphicSymmetry)
group_order(::SymmorphicSymmetry)
group_multiplication_table(::SymmorphicSymmetry)
elements(::SymmorphicSymmetry)
element(::SymmorphicSymmetry, ::Vararg{Any})
element_names(::SymmorphicSymmetry)
element_name(::SymmorphicSymmetry, ::Vararg{Any})
fractional_momentum(::SymmorphicSymmetry{<:FiniteTranslationSymmetry, S2, E}, ::Vararg{Any}) where {S2, E}
generator_indices(::SymmorphicSymmetry)
generator_elements(::SymmorphicSymmetry)
```
