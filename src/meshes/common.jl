# -------------------------------------------------------------------------------------------------
# Names for dimensions
# -------------------------------------------------------------------------------------------------

"""
    nnodes(o)

Number of nodes of a mesh or a mesh entity `o`.
"""
nnodes(o) = nentities(o, 0)

"""
    nedges(o)

Number of edges of a mesh or a mesh entity `o`.
"""
nedges(o) = nentities(o, 1)

"""
    nfaces(o)

Number of faces of a mesh or a mesh entity `o`.
"""
nfaces(o) = nentities(o, 2)

"""
    nsolids(o)

Number of solids of a mesh or a mesh entity `o`.
"""
nsolids(o) = nentities(o, 3)

"""
    node(o, i)

Node `i` of a mesh or a mesh entity `o`. For a mesh entity, `i` is local to the entity, e.g. `node(edge, 1)` is the first node connected to `edge`.
"""
node(o, index) = entity(o, 0, index)

"""
    edge(o, i)

Edge `i` of a mesh or a mesh entity `o`. For a mesh entity, `i` is local to the entity, e.g. `edge(node, 1)` is the first edge connected to `node`.
"""
edge(o, index) = entity(o, 1, index)

"""
    face(o, i)

Face `i` of a mesh or a mesh entity `o`. For a mesh entity, `i` is local to the entity, e.g. `face(node, 1)` is the first face connected to `node`.
"""
face(o, index) = entity(o, 2, index)

"""
    solid(o, i)

Solid `i` of a mesh or a mesh entity `o`. For a mesh entity, `i` is local to the entity, e.g. `solid(node, 1)` is the first solid connected to `node`.
"""
solid(o, index) = entity(o, 3, index)

"""
    nodes(o)
    nodes(m, idxs)
    nodes(m, predicate)
    nodes(m, name; select)

Nodes of `o`, which is a mesh, a mesh entity, a list of mesh entities or a group. For a mesh `m`, nodes can be selected by a vector of indices, by a predicate such as [`on`](@ref) or by the name of a group.

If the group contains entities of another dimension, the nodes connected to these are selected. The keyword `select` is described in [`indices`](@ref).

# Examples

```julia
nodes(m)                          # All nodes
nodes(m, 1:3)                     # Nodes 1, 2, 3
nodes(m, on(Point(1, 0)))         # Nodes at a point
nodes(m, :boundarynodes)          # Nodes in a group
nodes(face(m, 1))                 # Nodes of a face
```
"""
nodes(o, args...; kwargs...) = entities(o, 0, args...; kwargs...)

"""
    edges(o)
    edges(m, idxs)
    edges(m, predicate)
    edges(m, name; select)

Edges of `o`. Arguments are the same as for [`nodes`](@ref).
"""
edges(o, args...; kwargs...) = entities(o, 1, args...; kwargs...)

"""
    faces(o)
    faces(m, idxs)
    faces(m, predicate)
    faces(m, name; select)

Faces of `o`. Arguments are the same as for [`nodes`](@ref).
"""
faces(o, args...; kwargs...) = entities(o, 2, args...; kwargs...)

"""
    solids(o)
    solids(m, idxs)
    solids(m, predicate)
    solids(m, name; select)

Solids of `o`. Arguments are the same as for [`nodes`](@ref).
"""
solids(o, args...; kwargs...) = entities(o, 3, args...; kwargs...)

"""
    nodeindex(m, predicate)
    nodeindex(e, i)

Index of the first node of mesh `m` which satisfies `predicate`, `-1` if there is none. For a mesh entity `e`, index of its `i`-th node in the mesh.
"""
nodeindex(o, args...) = index(o, 0, args...)

"""
    nodeindices(o, args...; select)

Indices of the nodes of `o`, short for `indices(o, 0, args...; select)`, see [`indices`](@ref).
"""
nodeindices(o, args...; kwargs...) = indices(o, 0, args...; kwargs...)

"""
    edgeindices(o, args...; select)

Indices of the edges of `o`, short for `indices(o, 1, args...; select)`, see [`indices`](@ref).
"""
edgeindices(o, args...; kwargs...) = indices(o, 1, args...; kwargs...)

"""
    faceindices(o, args...; select)

Indices of the faces of `o`, short for `indices(o, 2, args...; select)`, see [`indices`](@ref).
"""
faceindices(o, args...; kwargs...) = indices(o, 2, args...; kwargs...)

"""
    solidindices(o, args...; select)

Indices of the solids of `o`, short for `indices(o, 3, args...; select)`, see [`indices`](@ref).
"""
solidindices(o, args...; kwargs...) = indices(o, 3, args...; kwargs...)


# -------------------------------------------------------------------------------------------------
# Indices
# -------------------------------------------------------------------------------------------------

function indices(o::Union{MeshEntityGroup,MeshEntityList}, pdim::Int)
    if edim(o) == pdim
        return indices(o)
    else
        return Set(vcat(indices.(entities(o), pdim)...)) |> collect |> sort
    end
end


# -------------------------------------------------------------------------------------------------
# Coordinates
# -------------------------------------------------------------------------------------------------

_nodecoordinates(m::Mesh) = m.geometry.points.coordinates
_nodecoordinates(me::MeshEntity) = _nodecoordinates(me.mesh)

_selectnodes(o::Union{Mesh,MeshEntity}, s) = nodeindices(o)[s]
_selectnodes(m::Mesh, g::Symbol) = nodeindices(m, g)
_selectnodes(me::MeshEntity, g::Symbol) = filter(∈(nodeindices(me.mesh, g)), nodeindices(me))

coordinates(n::Node) = coordinates(n, :)
coordinates(n::Node, c) = _nodecoordinates(n)[c, n.index]
coordinates(o::Union{Mesh,MeshEntity}) = coordinates(o, :)
coordinates(o::Union{Mesh,MeshEntity}, s) = coordinates(o, s, :)
coordinates(o::Union{Mesh,MeshEntity}, s, c::Union{Integer,Colon}) =
    _nodecoordinates(o)[c, _selectnodes(o, s)]


# -------------------------------------------------------------------------------------------------
# Iterate over all entities
# -------------------------------------------------------------------------------------------------

struct EntityIterator
    m
end

Base.iterate(it::EntityIterator) = node(it.m, 1), (0, 1)

function Base.iterate(it::EntityIterator, state)
    dim, index = state
    index += 1
    if index > nentities(it.m, dim)
        dim += 1
        index = 1
    end
    dim > pdim(it.m) && return nothing
    return entity(it.m, dim, index), (dim, index)
end

"""
    entities(o)
    entities(o, pdim)
    entities(m, pdim, idxs)
    entities(m, pdim, predicate)
    entities(m, pdim, name; select)
    entities(m, name)

Entities of parametric dimension `pdim` of `o`, which is a mesh, a mesh entity, a list of mesh entities or a group. For a mesh `m`, entities can be selected by a vector of indices, by a predicate such as [`on`](@ref) or by the name of a group. See [`nodes`](@ref) for examples and [`indices`](@ref) for the keyword `select`.

Without `pdim`, an iterator over the entities of all dimensions is returned for a mesh or a mesh entity, and the entities themselves for a group or a list. `entities(m, name)` returns the entities in group `name`.
"""
entities(m::Union{Mesh,MeshEntity}) = EntityIterator(m)