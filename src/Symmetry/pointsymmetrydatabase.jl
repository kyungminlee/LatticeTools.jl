"""
Point symmetry database module.
Provides matrix representations (in units of lattice vectors) and other information about the point symmetries
(Hermann-Mauguin notation, names of the elements, etc.), together with character tables and irreducible representations.
"""
module PointSymmetryDatabase

using YAML

import ..LatticeTools: PointSymmetry, read_point_symmetry, simplify_name


const DATA_DIRECTORY_2D = joinpath(@__DIR__, "..", "..", "data", "PointGroup2D")
const DATA_DIRECTORY_3D = joinpath(@__DIR__, "..", "..", "data", "PointGroup3D")

const NUM_POINT_SYMMETRIES_2D = 11
const NUM_POINT_SYMMETRIES_3D = 32


function load_group_2d(group_index::Integer)
    file_path = joinpath(DATA_DIRECTORY_2D, "PointGroup2D-$group_index.yaml")
    return read_point_symmetry(YAML.load_file(file_path))
end


function load_group_3d(group_index::Integer)
    file_path = joinpath(DATA_DIRECTORY_3D, "PointGroup3D-$group_index.yaml")
    return read_point_symmetry(YAML.load_file(file_path))
end


function make_lookup(database::AbstractVector{PointSymmetry})
    return Dict{Vector{String}, Int}(
        sort(simplify_name.(psym.element_names)) => group_index
        for (group_index, psym) in enumerate(database)
    )
end


# The database is read from the YAML files when the package is precompiled,
# and stored in the package image.
for i in 1:NUM_POINT_SYMMETRIES_2D
    include_dependency(joinpath(DATA_DIRECTORY_2D, "PointGroup2D-$i.yaml"))
end
for i in 1:NUM_POINT_SYMMETRIES_3D
    include_dependency(joinpath(DATA_DIRECTORY_3D, "PointGroup3D-$i.yaml"))
end

const POINT_SYMMETRY_DATABASE_2D = PointSymmetry[load_group_2d(i) for i in 1:NUM_POINT_SYMMETRIES_2D]
const POINT_SYMMETRY_DATABASE_3D = PointSymmetry[load_group_3d(i) for i in 1:NUM_POINT_SYMMETRIES_3D]
const POINT_SYMMETRY_LOOKUP_2D = make_lookup(POINT_SYMMETRY_DATABASE_2D)
const POINT_SYMMETRY_LOOKUP_3D = make_lookup(POINT_SYMMETRY_DATABASE_3D)


# 3D by default
get(args...) = get3d(args...)
find(args...) = find3d(args...)
findindex(args...) = findindex3d(args...)


"""
    get2d(group_index::Integer)

Get the `group_index`th two-dimensional point group symmetry.
Ref: [https://www.cryst.ehu.es]
"""
function get2d(group_index::Integer)
    if !(1 <= group_index <= NUM_POINT_SYMMETRIES_2D)
        throw(ArgumentError("Point group 2D #$group_index not found"))
    end
    return POINT_SYMMETRY_DATABASE_2D[group_index]
end


"""
    get3d(group_index::Integer)

Get the `group_index`th three-dimensional point group symmetry.
Ref: [https://www.cryst.ehu.es]
"""
function get3d(group_index::Integer)
    if !(1 <= group_index <= NUM_POINT_SYMMETRIES_3D)
        throw(ArgumentError("Point group 3D #$group_index not found"))
    end
    return POINT_SYMMETRY_DATABASE_3D[group_index]
end


"""
    find2d(group_name::AbstractString)

Find a two-dimensional point group symmetry by Hermann-Mauguin name.
Ref: https://www.cryst.ehu.es/
"""
function find2d(group_name::AbstractString)
    for i in 1:NUM_POINT_SYMMETRIES_2D
        psym = get2d(i)
        if group_name == psym.hermann_mauguin
            return psym
        end
    end
    return nothing
end


"""
    find3d(group_name::AbstractString)

Find a three-dimensional point group symmetry by Hermann-Mauguin name.
Ref: https://www.cryst.ehu.es/
"""
function find3d(group_name::AbstractString)
    for i in 1:NUM_POINT_SYMMETRIES_3D
        psym = get3d(i)
        if group_name == psym.hermann_mauguin
            return psym
        end
    end
    return nothing
end


"""
    findindex2d(element_names::AbstractVector{<:AbstractString})

Find the index of a two-dimensional point group symmetry by element names.
The names will be "simplified", without any subscripts.
"""
function findindex2d(element_names::AbstractVector{<:AbstractString})
    simple_names = sort(simplify_name.(element_names))
    return POINT_SYMMETRY_LOOKUP_2D[simple_names]
end


"""
    find2d(element_names::AbstractVector{<:AbstractString})

Find a two-dimensional point group symmetry by element names.
The names will be "simplified", without any subscripts.
"""
function find2d(element_names::AbstractVector{<:AbstractString})
    return get2d(findindex2d(element_names))
end

"""
    findindex3d(element_names::AbstractVector{<:AbstractString})

Find the index of a three-dimensional point group symmetry by element names.
The names will be "simplified", without any subscripts.
"""
function findindex3d(element_names::AbstractVector{<:AbstractString})
    simple_names = sort(simplify_name.(element_names))
    return POINT_SYMMETRY_LOOKUP_3D[simple_names]
end

"""
    find3d(element_names::AbstractVector{<:AbstractString})

Find a three-dimensional point group symmetry by element names.
The names will be "simplified", without any subscripts.
"""
function find3d(element_names::AbstractVector{<:AbstractString})
    return get3d(findindex3d(element_names))
end

end # module PointSymmetryDatabase
