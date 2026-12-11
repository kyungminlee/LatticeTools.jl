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
one-dimensional representations of subgroups of the little group. Irreps which are not
of this kind (for example at the R point of P2₁3) are not supported.

```@autodocs
Modules = [LatticeTools]
Pages = ["Space/spaceirrep.jl"]
```

## Momentum Grids

```@autodocs
Modules = [LatticeTools]
Pages = ["Space/momentumgrid.jl"]
```
