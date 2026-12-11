# Space Symmetry

```@meta
CurrentModule = LatticeTools
```

A [`SpaceSymmetry`](@ref) is a space group of a finite periodic cluster: the lattice
translations together with one representative `{M|τ}` for each element of the point
group. The representatives may carry fractional translations, so screw axes, glide
planes and point operations about a centre other than the origin are all allowed.

## SpaceSymmetry

```@autodocs
Modules = [LatticeTools]
Pages = ["Space/spacesymmetry.jl"]
```

## Irreducible Representations

The irreps of the little group at each momentum are constructed by induction from
one-dimensional representations of subgroups of the little group. The few irreps which are
not of this kind (for example at the R point of P2₁3) are found by decomposing the regular
representation of the little group.

```@autodocs
Modules = [LatticeTools]
Pages = ["Space/spaceirrep.jl"]
```

## Space Group Database

The tables of the space groups and of the irreps of their little groups are those of
[Crystalline.jl](https://github.com/thchr/Crystalline.jl), which is a weak dependency:
the functions below, and `irrep_name` with `notation=:cdml`, work once it is loaded.

```julia
using LatticeTools
using Crystalline

id = identify_space_group(ssym)                 # (number=12, symbol="p4gm", ...)
irrep_name(ssym, irrep; notation=:cdml)         # "M₅"

tsym = FiniteTranslationSymmetry([4 0; 0 4])
ssym = SpaceSymmetry(tsym, "p4gm")              # from the symbol, or from the number 12
```

The space group is identified by LatticeTools itself, by a search for the change of the
basis and of the origin which bring the standard setting of the tables to the given
operations.

```@autodocs
Modules = [LatticeTools]
Pages = ["Space/spacegroupsetting.jl"]
```

## Momentum Grids

```@autodocs
Modules = [LatticeTools]
Pages = ["Space/momentumgrid.jl"]
```
