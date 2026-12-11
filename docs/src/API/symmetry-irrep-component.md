# Symmetry Irrep Components

```@docs
AbstractSymmetryIrrepComponent
```

## IrrepComponent

```@docs
IrrepComponent
```

```@docs
group_order(::IrrepComponent)
get_irrep_components(::Union{AbstractSymmetryEmbedding, AbstractSymmetry})
get_irrep_iterator(::IrrepComponent)
irrep_name(::IrrepComponent{<:Union{PointSymmetry, SymmetryEmbedding{PointSymmetry}}})
```

## Little Group

```@docs
little_group_elements(::IrrepComponent{FiniteTranslationSymmetry}, ::PointSymmetry)
little_group(::IrrepComponent{FiniteTranslationSymmetry}, ::PointSymmetry)
little_group(::IrrepComponent{SymmetryEmbedding{FiniteTranslationSymmetry}}, ::SymmetryEmbedding{PointSymmetry})
little_symmetry(::IrrepComponent{FiniteTranslationSymmetry}, ::PointSymmetry)
iscompatible(::IrrepComponent{FiniteTranslationSymmetry}, ::PointSymmetry)
```


## SymmorphicIrrepComponent

```@docs
SymmorphicIrrepComponent
```

```@docs
group_order(::SymmorphicIrrepComponent)
get_irrep_components(::SymmorphicSymmetry)
get_irrep_components(::SymmorphicSymmetryEmbedding)
get_irrep_iterator(::SymmorphicIrrepComponent)
make_product_irrep
irrep_name(::SymmorphicIrrepComponent)
```
