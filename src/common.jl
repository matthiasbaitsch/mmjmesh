# -------------------------------------------------------------------------------------------------
# Operations for various mesh components
# -------------------------------------------------------------------------------------------------


"""
    id(o)

Returns the numerical id of an object
"""
function id end

"""
    pdim(o)

Parametric dimension of object `o`.
"""
function pdim end

"""
    gdim(o)

Dimension of space object `o` is embedded in.
"""
function gdim end

"""
    coordinates(o)
    coordinates(o, s)
    coordinates(o, s, c)

Returns coordinates of `o`. For a mesh or a mesh entity, `s` selects the nodes (an index, a vector of indices, a group name or `:` for all nodes) and `c` the component (an index or `:` for all components), e.g. `coordinates(m, :, 1)` for the x-coordinates of all nodes. For a mesh entity, indices are local to the entity and a group name selects those nodes of the entity which belong to the group.

For a node, `coordinates(node, c)` returns component `c`, e.g. `coordinates(node, 1)` for the x-coordinate.
"""
function coordinates end

"""
    dimension(o)

The dimension of object `o`. 
"""
function dimension end

"""
    mesh(o)

Returns the mesh, object `o` belongs to.
"""
function mesh end


## Export

export id
export pdim, gdim
export coordinates
export dimension
export mesh


# -------------------------------------------------------------------------------------------------
# Common vector types
# -------------------------------------------------------------------------------------------------

"""
Vector of real numbers.
"""
const RealVec = AbstractVector{<:Real}

"""
Matrix of real numbers.
"""
const RealMat = AbstractMatrix{<:Real}

"""
Vector or matrix of real numbers.
"""
const RealVecOrMat = Union{RealVec,RealMat}

"""
Vector of vectors of real numbers, e.g. a list of points.
"""
const RealVecVec = AbstractVector{<:AbstractVector{<:Real}}

"""
Vector of integers.
"""
const IntegerVec = AbstractVector{<:Integer}

"""
Matrix of integers.
"""
const IntegerMat = AbstractMatrix{<:Integer}

"""
Vector or matrix of integers.
"""
const IntegerVecOrMat = Union{IntegerVec,IntegerMat}

"""
Vector of vectors of integers, e.g. the node indices of several elements.
"""
const IntegerVecVec = AbstractVector{<:AbstractVector{<:Integer}}


## Export

export RealVec, RealMat, RealVecOrMat, RealVecVec
export IntegerVec, IntegerMat, IntegerVecOrMat, IntegerVecVec
