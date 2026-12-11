export linpath
export momentumpath

"""
    linpath(anchors...; nseg=100)

Generate a piecewise linear path which passes through the `anchors` in the given order.
Return a matrix whose columns are the points of the path. Each segment between two
consecutive anchors is divided into `nseg` intervals, so that the number of columns is
`(length(anchors) - 1) * nseg + 1`.

# Arguments
* `anchors`: two or more points (vectors of the same length)
* (Optional) `nseg` - number of intervals in each segment
"""
function linpath(anchors::AbstractVector...; nseg::Integer=100)
    n = length(anchors)
    if n <= 1
        throw(ArgumentError("Number of anchor points should be more than one"))
    end
    d = length(anchors[1])
    for i in 2:n
        if length(anchors[i]) != d
            throw(DimensionMismatch("All anchor points should have the same dimension"))
        end
    end
    out = Matrix{Float64}(undef, (d, (n-1) * nseg + 1))
    for i in 1:n-1
        from = anchors[i]
        to = anchors[i+1]
        dvec = (to - from) ./ nseg
        for j in 0:(nseg-1)
            out[:, (i-1)*nseg + j + 1] = from + dvec * j
        end
    end
    out[:, end] = anchors[end]
    return out
end

"""
    momentumpath(unitcell, anchorpoints; nseg=100)

Generate a list of momenta along the piecewise linear path through `anchorpoints`.
The anchorpoints are given in units of the reciprocal lattice vectors of `unitcell`.
Return a matrix whose columns are the momenta in Cartesian coordinates.
See also [`linpath`](@ref).

# Arguments
* `unitcell::UnitCell`
* `anchorpoints`: vector of two or more momenta, in units of the reciprocal lattice vectors
* (Optional) `nseg` - number of intervals in each segment
"""
function momentumpath(
    unitcell::UnitCell,
    anchorpoints::AbstractVector{<:AbstractVector{<:Number}};
    nseg::Integer=100,
)
    real_anchorpoints = [unitcell.reciprocallatticevectors * ap for ap in anchorpoints]
    return linpath(real_anchorpoints...; nseg=nseg)
end
