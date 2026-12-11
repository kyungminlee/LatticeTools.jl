module LatticeToolsCrystallineExt

import LinearAlgebra
import LatticeTools
import Crystalline

const TOLERANCE = 1E-8


# A space group of the database, in a primitive basis.
struct StandardGroup
    number::Int
    dimension::Int
    primitive_basis::Matrix{Rational{Int}}          # primitive lattice vectors (columns), in the conventional basis
    matrices::Vector{Matrix{Int}}                   # one for each point operation, primitive basis
    translations::Vector{Vector{Rational{Int}}}
    signature::Vector{Tuple{Int, Int}}              # sorted (determinant, trace) of the matrices
    conventional_matrices::Vector{Matrix{Float64}}  # the same operations, conventional basis
    conventional_translations::Vector{Vector{Float64}}
end


# An entry of the table of the irreps of the little groups: a point, line or plane of momenta
struct MomentumEntry
    label::String
    constant::Vector{Float64}       # momentum = constant + free * α, conventional reciprocal basis
    free::Matrix{Float64}
    num_free::Int
    matrices::Vector{Matrix{Float64}}       # operations of the little group, conventional basis
    translations::Vector{Vector{Float64}}
    irreps::Vector{Any}
end


struct Identification
    group::StandardGroup
    symbol::String
    transformation::Matrix{Int}             # from the standard primitive basis
    origin::Vector{Rational{Int}}
end


const STANDARD_GROUPS = Dict{Int, Vector{StandardGroup}}()
const MOMENTUM_ENTRIES = Dict{Tuple{Int, Int}, Vector{MomentumEntry}}()
const IDENTIFICATIONS = Dict{Any, Union{Nothing, Identification}}()
const CHARACTER_TABLES = Dict{Any, Any}()
const CACHE_LOCK = ReentrantLock()


function _rationalize(x::Real)
    r = round(Int, 24 * x) // 24
    abs(r - x) < TOLERANCE || (r = rationalize(Int, x; tol=TOLERANCE))
    return r
end

_signature(matrices) = sort!([
    (round(Int, LinearAlgebra.det(Float64.(m))), Int(LinearAlgebra.tr(m))) for m in matrices
])


function _standard_group(number::Integer, dim::Integer)
    ops = collect(Crystalline.spacegroup(number, Val(dim)))
    centering = Crystalline.centering(number, dim)
    primitive_basis = _rationalize.(Matrix(Crystalline.primitivebasismatrix(centering, Val(dim))))
    inverse = inv(primitive_basis)
    matrices = Matrix{Int}[]
    translations = Vector{Rational{Int}}[]
    conventional_matrices = Matrix{Float64}[]
    conventional_translations = Vector{Float64}[]
    for op in ops
        w = _rationalize.(Matrix(Crystalline.rotation(op)))
        t = _rationalize.(Vector(Crystalline.translation(op)))
        m = Matrix{Int}(inverse * w * primitive_basis)
        m in matrices && continue      # the same operation followed by a centring translation
        push!(matrices, m)
        push!(translations, mod.(inverse * t, 1))
        push!(conventional_matrices, Float64.(w))
        push!(conventional_translations, Float64.(t))
    end
    return StandardGroup(
        number, dim, primitive_basis, matrices, translations, _signature(matrices),
        conventional_matrices, conventional_translations,
    )
end


function _standard_groups(dim::Integer)
    return get!(STANDARD_GROUPS, dim) do
        [_standard_group(n, dim) for n in 1:Crystalline.MAX_SGNUM[dim]]
    end
end


function _momentum_entries(number::Integer, dim::Integer)
    return get!(MOMENTUM_ENTRIES, (number, dim)) do
        entries = MomentumEntry[]
        for (klabel, irreps) in Crystalline.lgirreps(number, Val(dim))
            isempty(irreps) && continue
            little_group = Crystalline.group(first(irreps))
            kv = Crystalline.position(little_group)
            free = Matrix{Float64}(kv.free)
            ops = collect(little_group)
            push!(entries, MomentumEntry(
                String(klabel),
                Vector{Float64}(kv.cnst),
                free,
                count(j -> !iszero(free[:, j]), 1:dim),
                [Matrix{Float64}(Crystalline.rotation(op)) for op in ops],
                [Vector{Float64}(Crystalline.translation(op)) for op in ops],
                collect(Any, irreps),
            ))
        end
        sort!(entries; by=e -> (e.num_free, e.label))
    end
end


function _identify(matrices::Vector{Matrix{Int}}, translations::Vector{Vector{Rational{Int}}})
    dim = size(first(matrices), 1)
    allunique(matrices) || return nothing
    signature = _signature(matrices)
    groups = [g for g in _standard_groups(dim) if g.signature == signature]
    for bound in (1, 2)
        candidates = LatticeTools._unimodular_candidates(dim, bound; proper=(dim == 3))
        conjugators = Dict{Any, Any}()
        for group in groups
            subset = get!(conjugators, sort(vec.(group.matrices))) do
                LatticeTools._point_group_conjugators(matrices, group.matrices, candidates)
            end
            isempty(subset) && continue
            found = LatticeTools._find_space_group_setting(
                matrices, translations, group.matrices, group.translations, subset,
            )
            isnothing(found) && continue
            (p, c) = found
            symbol = String(Crystalline.iuc(group.number, dim))
            return Identification(group, symbol, p, c)
        end
    end
    return nothing
end


function _identification(sym::LatticeTools.SpaceSymmetry)
    matrices = [Matrix{Int}(rep.matrix) for rep in sym.representatives]
    translations = [Vector{Rational{Int}}(rep.translation) for rep in sym.representatives]
    id = lock(CACHE_LOCK) do
        get!(() -> _identify(matrices, translations), IDENTIFICATIONS, (matrices, translations))
    end
    if isnothing(id)
        throw(ArgumentError(
            "failed to identify the space group. " *
            "The lattice of the symmetry should be primitive, and its operations should form a space group"
        ))
    end
    return id
end


function identify(sym::LatticeTools.SpaceSymmetry)
    id = _identification(sym)
    return (
        number=id.group.number,
        symbol=id.symbol,
        transformation=id.transformation * inv(id.group.primitive_basis),
        origin=id.origin,
    )
end


# Solve B (constant + free α) = κ (mod 1) for α. Return the solution closest to zero
# (positive if there are two), or nothing.
function _solve_parameter(entry::MomentumEntry, b::Matrix{Float64}, kappa::Vector{Float64})
    dim = length(kappa)
    rhs0 = kappa - b * entry.constant
    if entry.num_free == 0
        return all(x -> abs(x - round(x)) < TOLERANCE, rhs0) ? zeros(dim) : nothing
    end
    a = b * entry.free
    a_pinv = LinearAlgebra.pinv(a)
    best = nothing
    for shift in Iterators.product(ntuple(_ -> -2:2, dim)...)
        rhs = rhs0 + collect(Float64, shift)
        alpha = a_pinv * rhs
        LinearAlgebra.norm(a * alpha - rhs) < TOLERANCE || continue
        key = (round(LinearAlgebra.norm(alpha); digits=6), -round.(alpha; digits=6))
        if isnothing(best) || key < best[1]
            best = (key, alpha)
        end
    end
    return isnothing(best) ? nothing : best[2]
end


# Characters of the irreps of the tables, for the representatives `indices` of `sym` at the
# momentum `k`: a vector of (label, characters), or nothing if the tables have no such momentum.
function _character_table(
    sym::LatticeTools.SpaceSymmetry,
    id::Identification,
    k::Vector{Rational{Int}},
    indices::Vector{Int},
)
    group = id.group
    dim = group.dimension
    p = id.transformation
    c = id.origin
    q = p * inv(group.primitive_basis)      # x(sym) = q x(conventional) + c
    q_inverse = inv(q)
    primitive_inverse = Float64.(inv(group.primitive_basis))
    # same representation of the translations: cis(-2π k⋅R) = cis(+2π κ⋅R'), R = p R'
    kappa = Float64.(mod.(-transpose(p) * k, 1))
    primitive_transpose = Float64.(transpose(group.primitive_basis))

    ours = map(indices) do i
        rep = sym.representatives[i]
        m = Matrix{Int}(rep.matrix)
        w = Float64.(q_inverse * m * q)
        t = Float64.(q_inverse * (rep.translation - (LinearAlgebra.I - m) * c))
        (w, t)
    end

    for entry in _momentum_entries(group.number, dim)
        rotations = unique(round.(Int, w) for w in entry.matrices)
        length(rotations) == length(indices) || continue
        best = nothing
        for (ih, wh) in enumerate(group.conventional_matrices)
            b = primitive_transpose * transpose(inv(wh))
            alpha = _solve_parameter(entry, b, kappa)
            isnothing(alpha) && continue
            key = (round(LinearAlgebra.norm(alpha); digits=6), -round.(alpha; digits=6), ih)
            if isnothing(best) || key < best[1]
                best = (key, alpha, ih)
            end
        end
        isnothing(best) && continue
        (_, alpha, ih) = best
        wh = group.conventional_matrices[ih]
        th = group.conventional_translations[ih]
        wh_inverse = inv(wh)
        momentum = entry.constant + entry.free * alpha

        # h⁻¹ g h = {1|Δ} (operation j of the little group), for each of our operations g
        positions = Int[]
        phases = ComplexF64[]
        for (w, t) in ours
            w2 = wh_inverse * w * wh
            t2 = wh_inverse * (w * th + t - th)
            j = findfirst(x -> isapprox(x, w2; atol=TOLERANCE), entry.matrices)
            isnothing(j) && break
            delta = t2 - entry.translations[j]
            n = primitive_inverse * delta
            all(x -> abs(x - round(x)) < TOLERANCE, n) || break
            push!(positions, j)
            push!(phases, cispi(2 * LinearAlgebra.dot(momentum, delta)))
        end
        length(positions) == length(indices) || continue

        table = Tuple{String, Vector{ComplexF64}}[]
        for irrep in entry.irreps
            representation = irrep(alpha)
            characters = [
                phase * LinearAlgebra.tr(representation[j]) for (j, phase) in zip(positions, phases)
            ]
            push!(table, (String(Crystalline.label(irrep)), characters))
        end
        return table
    end
    return nothing
end


function irrep_name(sym::LatticeTools.SpaceSymmetry, irrep::LatticeTools.SpaceIrrep)
    id = _identification(sym)
    k = Vector{Rational{Int}}(sym.normal.fractional_momenta[irrep.momentum_index])
    indices = Vector{Int}(irrep.little_cogroup)
    key = (id.group.number, id.group.dimension, id.transformation, id.origin, k,
           [(Matrix{Int}(sym.representatives[i].matrix), Vector{Rational{Int}}(sym.representatives[i].translation)) for i in indices])
    table = lock(CACHE_LOCK) do
        get!(() -> _character_table(sym, id, k, indices), CHARACTER_TABLES, key)
    end
    isnothing(table) && return nothing
    matches = [
        label for (label, characters) in table
        if isapprox(characters, irrep.characters; atol=1E-6)
    ]
    return length(matches) == 1 ? only(matches) : nothing
end


function _check_number(number::Integer, dim::Integer)
    dim in 1:3 || throw(ArgumentError("dimension should be 1, 2, or 3"))
    if !(1 <= number <= Crystalline.MAX_SGNUM[dim])
        throw(ArgumentError(
            "space group number should be between 1 and $(Crystalline.MAX_SGNUM[dim]) " *
            "in $dim dimension$(dim == 1 ? "" : "s")"
        ))
    end
    return
end


function operations(number::Integer, dim::Integer)
    _check_number(number, dim)
    group = _standard_group(number, dim)
    return [
        LatticeTools.SpaceOperation(m, t) for (m, t) in zip(group.matrices, group.translations)
    ]
end


function primitive_basis(number::Integer, dim::Integer)
    _check_number(number, dim)
    return _rationalize.(Matrix(Crystalline.primitivebasismatrix(Crystalline.centering(number, dim), Val(dim))))
end


const SUBSCRIPTS = Dict(c => '0' + i for (i, c) in zip(0:9, "₀₁₂₃₄₅₆₇₈₉"))

# "P 2_1 3", "P2₁3", and "p213" are the same symbol
_normalize_symbol(symbol::AbstractString) = lowercase(
    join(get(SUBSCRIPTS, c, c) for c in symbol if !(isspace(c) || c == '_'))
)


function number(symbol::AbstractString, dim::Integer)
    dim in 1:3 || throw(ArgumentError("dimension should be 1, 2, or 3"))
    key = _normalize_symbol(symbol)
    for n in 1:Crystalline.MAX_SGNUM[dim]
        _normalize_symbol(Crystalline.iuc(n, dim)) == key && return n
    end
    throw(ArgumentError(
        "\"$symbol\" is not the Hermann-Mauguin symbol of a space group in $dim dimension$(dim == 1 ? "" : "s")"
    ))
end


function __init__()
    LatticeTools._SPACE_GROUP_BACKEND[] = (
        identify=identify, irrep_name=irrep_name,
        operations=operations, primitive_basis=primitive_basis, number=number,
    )
    return
end

end # module
