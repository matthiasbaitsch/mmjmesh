"""
    Mesh(dt, dg, nn=0; g1=GeometricObjectI, g2=GeometricObjectI)
    Mesh(coordinates, dt; g1=GeometricObjectI, g2=GeometricObjectI)
    Mesh(coordinates, elements, dt; g1=GeometricObjectI, g2=GeometricObjectI)

Mesh of parametric dimension `dt` embedded in `dg` dimensional space. Types `g1` and `g2` 
are default types for geometric objects of parametric dimension 1 and 2.
"""
struct Mesh{DT,DG,G1,G2}
    topology::Topology{DT}
    geometry::Geometry{DG}
    groups::GroupCollection
    data::Data
end

function Mesh(
    dt::Int, dg::Int, nn::Int=0;
    g1=GeometricObjectI, g2=GeometricObjectI
)
    T = Mesh{dt,dg,g1,g2}
    mesh = T(Topology(dt, nn), Geometry(dg, nn), GroupCollection(), Data())
    mesh.data.mesh = mesh
    _registergrouprecipies(mesh)
    return mesh
end

function Mesh(
    coordinates::Matrix, dt::Int;
    g1=GeometricObjectI, g2=GeometricObjectI
)
    m = Mesh(dt, size(coordinates, 1), size(coordinates, 2), g1=g1, g2=g2)
    m.geometry.points.coordinates[:, :] = coordinates[:, :] # TODO think again
    return m
end

function Mesh(
    coordinates::Matrix,
    elements::Vector{Vector{Int}}, dt::Int;
    g1=GeometricObjectI, g2=GeometricObjectI
)
    m = Mesh(coordinates, dt, g1=g1, g2=g2)
    addlinks!(m.topology, dt, 0, elements)
    return m
end


# -------------------------------------------------------------------------------------------------
# Dimensions, entities and indices
# -------------------------------------------------------------------------------------------------

function geometrytype(::Mesh{DT,DG,G1,G2}, pdim::Integer) where {DT,DG,G1,G2}
    pdim == 0 && return Point
    pdim == 1 && return G1
    pdim == 2 && return G2
    error()
end

MMJMesh.pdim(::Mesh{DT}) where {DT} = DT
MMJMesh.gdim(::Mesh{DT,DG}) where {DT,DG} = DG


# -------------------------------------------------------------------------------------------------
# Indices
# -------------------------------------------------------------------------------------------------


function index(m::Mesh, pdim::Integer, predicate)
    for n = entities(m, pdim)
        !isnan(predicate(n)) && return index(n)
    end
    return -1
end

"""
    indices(o)
    indices(o, pdim)
    indices(m, pdim, predicate)
    indices(m, pdim, name; select)

Indices of the entities in a group or a list of mesh entities `o`. With `pdim`, indices of the entities of this dimension which belong to `o`, where `o` can also be a mesh or a mesh entity.

For a mesh `m`, entities can be selected by

- a `predicate` which maps an entity to a number, or to `NaN` if the entity is not selected, see [`on`](@ref). The indices are sorted by this number, for instance along a line.

- the `name` of a group. If the group contains entities of another dimension, `select` decides which entities are taken: with `any`, one connected entity in the group is sufficient, with `all`, all connected entities have to be in the group. The default is `any` if the entities in the group are of higher dimension and `all` otherwise.
"""
indices(m::Mesh, pdim::Int) = 1:nentities(m, pdim)

function indices(m::Mesh, pdim::Integer, predicate)
    ps = predicate.(entities(m, pdim))
    idxs = [i for i = eachindex(ps) if !isnan(ps[i])]
    pars = ps[idxs]
    perm = sortperm(pars)
    return idxs[perm]
end

_false(_) = false

function indices(m::Mesh, pdim_entities::Integer, groupname::Symbol; select::Function=_false)
    g = group(m, groupname)
    pdim_group = edim(g)

    if pdim_entities == pdim_group
        return indices(g)
    else
        if select == _false
            select = pdim_group > pdim_entities ? any : all
        end
        return indices(m, pdim_entities, entities_in(pdim_group, indices(g), select=select))
    end
end


# -------------------------------------------------------------------------------------------------
# Entities
# -------------------------------------------------------------------------------------------------

nentities(m::Mesh, dim::Int) = Topologies.nentities(m.topology, dim, true)

"""
    entity(m, pdim, i)
    entity(e, pdim, i)

Entity `i` of parametric dimension `pdim` of mesh `m`. For a mesh entity `e`, the `i`-th entity of this dimension connected to `e`. The functions [`node`](@ref), [`edge`](@ref), [`face`](@ref) and [`solid`](@ref) are more convenient if the dimension is known.
"""
entity(m::Mesh, pdim::Int, idx::Int) = MeshEntity(m, pdim, idx, geometrytype(m, pdim))
entities(m::Mesh, pdim::Integer) = entities(m, pdim, indices(m, pdim))
entities(m::Mesh, pdim::Integer, indices::IntegerVec) = MeshEntityList{pdim}(m, indices)
entities(m::Mesh, pdim::Integer, predicate) = entities(m, pdim, indices(m, pdim, predicate))
entities(m::Mesh, pdim::Integer, groupname::Symbol; kwargs...) =
    entities(m, pdim, indices(m, pdim, groupname; kwargs...))
entities(m::Mesh, groupname::Symbol) = entities(group(m, groupname))


# -------------------------------------------------------------------------------------------------
# Elements for convenience
# -------------------------------------------------------------------------------------------------

"""
    nelements(m)

Number of elements of mesh `m`, that is, of entities of dimension `pdim(m)`.
"""
nelements(m::Mesh{DT}) where {DT} = nentities(m, DT)

"""
    element(m, i)

Element `i` of mesh `m`.
"""
element(m::Mesh{DT}, index::Int) where {DT} = entity(m, DT, index)

"""
    elements(m)

All elements of mesh `m`, that is, all entities of dimension `pdim(m)`.
"""
elements(m::Mesh{DT}) where {DT} = entities(m, DT)


# -------------------------------------------------------------------------------------------------
# Show
# -------------------------------------------------------------------------------------------------

function Base.show(io::IO, m::Mesh{DT,DG}) where {DT,DG}
    n = 100
    s1 = repeat("=", n)
    s2 = repeat("-", n)
    println(io, s1)
    println(io, "Mesh{", DT, ", ", DG, "}")
    println(io, s1)
    print(io, m.topology)
    println(io, s2)
    print(io, m.geometry)
    println(io, s2)
    print(io, m.groups)
    println(io, s1)
end


