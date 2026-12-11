# Symmetry Operation


## AbstractSpaceSymmetryOperation
```@docs
AbstractSpaceSymmetryOperation
domaintype(::AbstractSpaceSymmetryOperation)
```

## IdentityOperation
```@docs
IdentityOperation
apply_operation(::IdentityOperation{S}, ::AbstractArray{S}) where {S<:Real}
isidentity(::IdentityOperation)
istranslation(::IdentityOperation)
ispoint(::IdentityOperation)
dimension(::IdentityOperation)
```

## TranslationOperation
```@docs
TranslationOperation
```

### Constructors
```@docs
TranslationOperation{Int}(::Vector{Int})
TranslationOperation(::Vector{Int})
```

### Properties
```@docs
isidentity(::TranslationOperation)
istranslation(::TranslationOperation)
ispoint(::TranslationOperation)
dimension(::TranslationOperation)
```

### Apply
```@docs
apply_operation(::TranslationOperation{S}, ::AbstractArray{S}) where {S<:Real}
```


## PointOperation
```@docs
PointOperation
```

### Constructors
```@docs
PointOperation(::Matrix{Int})
```

### Properties
```@docs
isidentity(::PointOperation)
istranslation(::PointOperation)
ispoint(::PointOperation)
dimension(::PointOperation)
```

### Apply
```@docs
apply_operation(::PointOperation{S}, ::AbstractVector{S}) where {S}
```


## SpaceOperation
```@docs
SpaceOperation
```

### Constructors
```@docs
SpaceOperation(::Matrix{Int}, ::Vector{Int})
SpaceOperation(::PointOperation{Int}, ::TranslationOperation{Int})
```

### Properties
```@docs
isidentity(::SpaceOperation)
istranslation(::SpaceOperation)
ispoint(::SpaceOperation)
dimension(::SpaceOperation)
```

### Apply
```@docs
apply_operation(::SpaceOperation{Tp, Tt}, ::AbstractArray{<:Union{Tp, Tt}}) where {Tp, Tt}
```
