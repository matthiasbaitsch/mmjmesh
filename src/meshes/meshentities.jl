"""
    MeshEntity{DT,DG,NN,G}

Entity of a finite element mesh of parametric dimension `DT` embeded in `DG` dimensional 
space connected to `NN` nodes with a geometry of type `G`.
"""
struct MeshEntity{DT,DG,NN,G}
    mesh::Mesh
    index::Integer
end

function MeshEntity(
    mesh::Mesh{DT,DG}, pdim::Integer, idx::Integer, g=GeometricObjectI{DT,DG}
) where {DT,DG}
    nn = pdim == 0 ? 1 : nlinks(mesh.topology, pdim, 0, idx)
    me = MeshEntity{pdim,DG,nn,g}(mesh, idx)
    return me
end

# Short names

"""
    Node{DG}

Node of a mesh, a [`MeshEntity`](@ref) of parametric dimension 0 in `DG` dimensional space.
"""
const Node{DG} = MeshEntity{0,DG,1}

"""
    Edge{DG,NN}

Edge of a mesh, a [`MeshEntity`](@ref) of parametric dimension 1 in `DG` dimensional space connected to `NN` nodes.
"""
const Edge{DG,NN} = MeshEntity{1,DG,NN}

"""
    Face{DG,NN}

Face of a mesh, a [`MeshEntity`](@ref) of parametric dimension 2 in `DG` dimensional space connected to `NN` nodes.
"""
const Face{DG,NN} = MeshEntity{2,DG,NN}

"""
    Solid{DG,NN}

Solid of a mesh, a [`MeshEntity`](@ref) of parametric dimension 3 in `DG` dimensional space connected to `NN` nodes.
"""
const Solid{DG,NN} = MeshEntity{3,DG,NN}

# Basic
MMJMesh.pdim(::Type{<:MeshEntity{DT}}) where {DT} = DT
MMJMesh.pdim(me::MeshEntity) = pdim(typeof(me))
MMJMesh.gdim(::Type{<:MeshEntity{DT,DG}}) where {DT,DG} = DG
MMJMesh.gdim(me::MeshEntity) = gdim(typeof(me))
MMJMesh.id(me::MeshEntity{DT}) where {DT} = MMJMesh.id(me.mesh.topology, DT, me.index)

nnodes(::Type{<:Node}) = 1
nnodes(::Type{<:MeshEntity{DT,DG,NN}}) where {DT,DG,NN} = NN
nnodes(me::MeshEntity) = nnodes(typeof(me))

"""
    geometrytype(e)
    geometrytype(m, pdim)

Type of the geometric object which represents mesh entity `e` or the entities of dimension `pdim` of mesh `m`.
"""
geometrytype(::MeshEntity{DT,DG,NN,G}) where {DT,DG,NN,G} = G

"""
    index(e)
    index(e, pdim, i)
    index(m, pdim, predicate)

Index of mesh entity `e` in its mesh. With `pdim` and `i`, index of the `i`-th entity of dimension `pdim` connected to `e`. For a mesh `m`, index of the first entity of dimension `pdim` which satisfies `predicate`, `-1` if there is none.
"""
index(me::MeshEntity) = me.index
index(me::MeshEntity, pdim::Integer, i::Integer) = indices(me, pdim)[i]
indices(me::MeshEntity{DT}, pdim::Integer) where {DT} =
    pdim == DT ? [me.index] : links(me.mesh.topology, DT, pdim)[me.index]
nentities(me::MeshEntity{DT}, pdim::Integer) where {DT} =
    pdim == DT ? 1 : nlinks(me.mesh.topology, DT, pdim, me.index)

entity(me::MeshEntity, pdim::Int, idx::Int) = entity(me.mesh, pdim, index(me, pdim, idx))
entities(me::MeshEntity, pdim::Integer) = MeshEntityList{pdim}(me.mesh, indices(me, pdim))

# Show
function _mpname(t::Type)
    s = string(t)
    return s[1:findfirst('{', s)-1]
end

Base.show(io::IO, e::T) where {T<:MeshEntity{0}} =
    print(io, "$(_mpname(T))($(id(e)))$(coordinates(e))")
Base.show(io::IO, e::T) where {T<:MeshEntity} =
    print(io, "$(_mpname(T))($(id(e)))$(indices(e, 0))")

# Specialized functions
Base.length(e::Edge{DG,2}) where {DG} = measure(geometry(e))

"""
    area(f)

Area of face `f` in two dimensional space. The nodes have to be ordered counterclockwise, otherwise the result is negative.
"""
area(f::Face{2}) = measure(geometry(f))
Geometries.center(me::MeshEntity) = center(geometry(me))

# Geometry

"""
    geometry(e)

Geometric object which represents mesh entity `e`: a [`Point`](@ref) for a node, a [`Box`](@ref) for the quadrilaterals of a mesh generated on a rectangle and a [`GeometricObjectI`](@ref) otherwise.
"""
geometry(node::Node{DG}) where {DG} = Point{DG}(coordinates(node))
geometry(face::Face{2,4,Box}) = Box(coordinates(face, 1), coordinates(face, 3))
geometry(me::MeshEntity{DT,DG,NN,GeometricObjectI}) where {DT,DG,NN} =
    GeometricObjectI{pdim(me)}(coordinates(me))
