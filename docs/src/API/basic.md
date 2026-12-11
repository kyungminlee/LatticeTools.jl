# Basics

```@meta
CurrentModule = LatticeTools
```

## Coordinate Types

```@docs
CarteCoord
FractCoord
```

### Functions
```@docs
FractCoord(::Vector{Int}, ::Vector{Float64})
FractCoord(::Vector{Float64})
FractCoord(::Int)
isexact
isapprox(::FractCoord, ::FractCoord)
fract2carte(::AbstractMatrix{<:Real}, ::FractCoord)
carte2fract(::AbstractMatrix{<:Real}, ::CarteCoord)
```

## UnitCell

```@docs
LatticeTools.UnitCell
LatticeTools.makeunitcell
```

### Functions
```@docs
LatticeTools.dimension
LatticeTools.numsites
LatticeTools.addsite!
LatticeTools.hassite
LatticeTools.getsite
LatticeTools.getsiteindex
LatticeTools.getsitecoord
LatticeTools.getsiteindexcoord
LatticeTools.getsitename
LatticeTools.numorbitals
LatticeTools.addorbital!
LatticeTools.hasorbital
LatticeTools.getorbital
LatticeTools.getorbitalindex
LatticeTools.getorbitalname
LatticeTools.getorbitalsiteindex
LatticeTools.getorbitalcoord
LatticeTools.getorbitalindexcoord
LatticeTools.carte2fract(::UnitCell, ::CarteCoord)
LatticeTools.fract2carte(::UnitCell, ::FractCoord)
LatticeTools.whichunitcell
LatticeTools.momentumgrid(::UnitCell, ::Vector{Int})
LatticeTools.findsiteindex
LatticeTools.momentumpath(::UnitCell, ::AbstractVector{<:AbstractVector{<:Number}})
LatticeTools.linpath(::Vararg{AbstractVector})
```

## Hypercube

```@docs
LatticeTools.Hypercube
```

```@docs
LatticeTools.dimension(::Hypercube)
LatticeTools.volume(::Hypercube)
LatticeTools.isequiv(::Hypercube, ::Hypercube)
LatticeTools.find_generators(::Hypercube)
LatticeTools.find_generators_2d(::Hypercube)
LatticeTools.find_generators_diagonalize(::Hypercube)
LatticeTools.generate_coordinates(::Hypercube, ::Matrix{Int})
```

## Lattice

```@docs
LatticeTools.Lattice
LatticeTools.makelattice
```

```@docs
LatticeTools.dimension(::Lattice)
```

## Deprecated

```@docs
make_unitcell
make_lattice
num_irreps
irrepcount
numsite
sitecount
numorbital
orbitalcount
```
