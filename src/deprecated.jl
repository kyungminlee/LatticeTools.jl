# Deprecated aliases. Each forwards to its primary name.

@deprecate make_unitcell(args...; kwargs...) makeunitcell(args...; kwargs...)
@deprecate make_lattice(args...; kwargs...) makelattice(args...; kwargs...)
@deprecate num_irreps(sym) numirreps(sym)
@deprecate irrepcount(sym) numirreps(sym)
@deprecate numsite(uc) numsites(uc)
@deprecate sitecount(uc) numsites(uc)
@deprecate numorbital(uc) numorbitals(uc)
@deprecate orbitalcount(uc) numorbitals(uc)

@doc """
    make_unitcell(args...; kwargs...)

Deprecated alias of [`makeunitcell`](@ref).
""" make_unitcell

@doc """
    make_lattice(args...; kwargs...)

Deprecated alias of [`makelattice`](@ref).
""" make_lattice

@doc """
    num_irreps(sym)

Deprecated alias of [`numirreps`](@ref).
""" num_irreps

@doc """
    irrepcount(sym)

Deprecated alias of [`numirreps`](@ref).
""" irrepcount

@doc """
    numsite(unitcell)

Deprecated alias of [`numsites`](@ref).
""" numsite

@doc """
    sitecount(unitcell)

Deprecated alias of [`numsites`](@ref).
""" sitecount

@doc """
    numorbital(unitcell)

Deprecated alias of [`numorbitals`](@ref).
""" numorbital

@doc """
    orbitalcount(unitcell)

Deprecated alias of [`numorbitals`](@ref).
""" orbitalcount
