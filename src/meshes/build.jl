# -------------------------------------------------------------------------------------------------
# Add nodes
# -------------------------------------------------------------------------------------------------

_lastnodeid(m::Mesh) = nnodes(m) == 0 ? 0 : MMJMesh.Topologies.entities(m.topology, 0)[end]

"""
    addnodes!(m, xs, ys)
    addnodes!(m, xs, ys, zs)
    addnodes!(m, ps)
    addnodes!(m, p1, p2, n)
    addnodes!(m, curve, n)

Add several nodes to mesh `m` and return the vector of their indices. The nodes are given by

- coordinate vectors `xs`, `ys` and `zs`

- a vector of points `ps`. If its length equals `gdim(m)`, the entries are taken as coordinate vectors, not as points

- `n` equally spaced points on the line segment from `p1` to `p2`, end points included

- `n` points on the parametric curve `curve`, equally spaced in the parameter

# Examples

```julia
m = Mesh(1, 2)
addnodes!(m, [0, 0], [4, 0], 5)    # [1, 2, 3, 4, 5]
```
"""
addnodes!(m::Mesh, xs::RealVec, ys::RealVec) = addnodes!(m, [xs, ys])
addnodes!(m::Mesh, xs::RealVec, ys::RealVec, zs::RealVec) = addnodes!(m, [xs, ys, zs])
addnodes!(m::Mesh, p1::RealVec, p2::RealVec, n::Int) = addnodes!(m, linesegment(p1, p2), n)

"""
    addnode!(m, x, y)
    addnode!(m, x, y, z)
    addnode!(m, p)

Add a node to mesh `m`, given by its coordinates or by the coordinate vector `p`. Returns the index of the new node.
"""
addnode!(m::Mesh, c1, c2) = addnode!(m, [c1, c2])
addnode!(m::Mesh, c1, c2, c3) = addnode!(m, [c1, c2, c3])

function addnode!(m::Mesh, p::RealVec)
    @assert length(p) == gdim(m)
    push!(m.geometry, Vector(p))
    push!(m.topology.entities[0], _lastnodeid(m) + 1)
    return nnodes(m)
end

function addnodes!(m::Mesh, ps::RealVecVec)
    if length(ps) == gdim(m)
        @assert all(length(ps[1]) .== length.(ps))
        return [addnode!(m, getindex.(ps, i)) for i ∈ 1:length(ps[1])]
    end
    if length(ps[1]) == gdim(m)
        return [addnode!(m, xx) for xx ∈ ps]
    end
end

function addnodes!(m::Mesh{DT,DG}, x::ParametricCurve{DG}, n::Int) where {DT,DG}
    @assert n >= 2
    @assert isfinite(domain(x))
    return [addnode!(m, x(t)) for t = range(domain(x), n)]
end



# -------------------------------------------------------------------------------------------------
# Add elements
# -------------------------------------------------------------------------------------------------

function _addgroup!(m::Mesh, group::Symbol, indexes::IntegerVec)
    g = Group{MeshEntity{pdim(m)}}(indexes)
    if group ∉ names(m.groups)
        m.groups[group] = g
    else
        m.groups[group] = m.groups[group] ∪ g
    end
    return indexes
end

_addgroup!(::Mesh, ::Nothing) = indexes -> indexes
_addgroup!(m::Mesh, group::Symbol) = indexes -> _addgroup!(m, group, indexes)

"""
    addelement!(m, n1, n2, ...; group=nothing)
    addelement!(m, nodes; group=nothing)

Add an element connecting the nodes with the given indices to mesh `m`. If `group` is specified, the element is added to the group of this name, which is created if necessary. Returns the range of new element indices, which has length one.
"""
addelement!(m::Mesh, nodes::Integer...; group::Union{Symbol,Nothing}=nothing) =
    addelement!(m, collect(nodes), group=group)

addelement!(m::Mesh, nodes::IntegerVec; group::Union{Symbol,Nothing}=nothing) =
    addlinks!(m.topology, pdim(m), 0, [nodes]) |> _addgroup!(m, group)

"""
    addelements!(m, nodes1, nodes2, ...; n=-1, group=nothing)

Add several elements to mesh `m`. Element `i` connects the nodes `nodes1[i]`, `nodes2[i]`, and so on. The number of elements is the length of the shortest vector or `n` if specified. If `group` is specified, the elements are added to the group of this name, which is created if necessary. Returns the range of new element indices.

# Examples

```julia
m = Mesh(1, 2)
ns = addnodes!(m, [0, 0], [4, 0], 5)
addelements!(m, ns, ns .+ 1, n=4, group=:beam)    # 1:4
```
"""
function addelements!(m::Mesh, nodes::IntegerVec...; n=-1, group::Union{Symbol,Nothing}=nothing)
    ne = round(Int, n)
    nn = [collect(n) for n = zip(nodes...)]

    ne != -1 && (nn = nn[1:ne])

    return addlinks!(m.topology, pdim(m), 0, nn) |> _addgroup!(m, group)
end
