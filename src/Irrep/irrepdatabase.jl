"""
Irrep database module.
Provides irreducible representation data of point symmetries in three dimensions (and therefore two and one).
"""
module IrrepDatabase

using LinearAlgebra

import YAML
import MathExpr

using ..LatticeTools: FiniteGroup, IrrepData
using ..LatticeTools: group_isomorphism, group_multiplication_table, simplify_name, generate_multiplication_table


const DATA_FILE = joinpath(@__DIR__, "..", "..", "data", "Irreps", "irrep_database.yaml")


function load_yaml(file_path::AbstractString=DATA_FILE)
    tol = Base.rtoldefault(Float64)
    database = IrrepData[]
    database_raw = YAML.load_file(file_path)

    for data in database_raw
        group = FiniteGroup(transpose(hcat(data["MultiplicationTable"]...)))
        conjugacy_classes = data["ConjugacyClasses"]

        if group.conjugacy_classes != conjugacy_classes
            error("Conjugacy class not canonical") # COV_EXCL_LINE
        end

        character_table = MathExpr.cleanupnumber(transpose(hcat(MathExpr.parseexpr(data["CharacterTable"])...)), tol)
        let nc = length(conjugacy_classes)
            size(character_table) != (nc, nc) && error("character table has wrong size")
        end

        irreps = Vector{Matrix{ComplexF64}}[]
        for item in data["IrreducibleRepresentations"]
            matrices = Matrix{ComplexF64}[MathExpr.cleanupnumber(transpose(hcat(MathExpr.parseexpr(elem)...)), tol) for elem in item]
            push!(irreps, matrices)
        end
        push!(database, IrrepData(group, conjugacy_classes, character_table, irreps))
    end
    return database
end


# The database is read from the YAML file when the package is precompiled,
# and stored in the package image.
include_dependency(DATA_FILE)
const IRREP_DATABASE = load_yaml()


function find(group::FiniteGroup)
    for irrep_item in IRREP_DATABASE
        group_found = irrep_item.group
        emap = group_isomorphism(group_found, group)
        if !isnothing(emap)
            return (irrep=irrep_item, element_map=emap)
        end
    end
    return nothing
end


function find_irrep(matrep::AbstractVector{<:AbstractMatrix{<:Integer}})
    group = FiniteGroup(generate_multiplication_table(matrep))
    found = IrrepDatabase.find(group)
    isnothing(found) && throw(ArgumentError("the group of the matrix representation is not in the irrep database"))
    (irrep, ϕ) = found
    matrep_new = matrep[ϕ]
    return (irrep, matrep_new, ϕ)
end


end
