# -------------------------------------------------------------------------------------------------
# Data
# -------------------------------------------------------------------------------------------------

"""
    Data

`Data` makes it possible to associate data with mesh entities. This can happen on three levels:

1. `setdata!(m, :foo, 99)` sets property `:foo` to `99` for all mesh entities

1. `setdata!(group(m, :bar), :foo, 99)` sets property `:foo` for all mesh entities in group `:bar` to `99`

1. `setdata!(node(m, 1), :foo, 99)` sets property `:foo` for node 1 to `99`, `setdata!(nodes(m, [1, 2]), :foo, 99)` for nodes 1 and 2

If a property is specified on two or more levels, the most specific level is selected.

On the mesh level, a vector `v` is stored as a [`Dataset`](@ref) if its length equals (checked in this order)

1. `nnodes(m)`: one value per node

1. `nelements(m)`: one value per element

1. a multiple `nc * nnodes(m)`: `nc` values per node

All other data is returned as is.
"""
mutable struct Data
    mesh
    meshdata::Dict{Symbol,Any}
    groupdata::Dict{Pair{Symbol,Symbol},Any}
    entitydata::Dict{Tuple{Symbol,Int,Int},Any}

    function Data()
        data = new()
        data.meshdata = Dict{Symbol,Any}()
        data.groupdata = Dict{Pair{Symbol,Symbol},Any}()
        data.entitydata = Dict{Tuple{Symbol,Int,Int},Any}()
        return data
    end
end


"""
    Dataset(pdim, v::AbstractVector, nc=1)

Values associated with the mesh entities of parametric dimension `pdim`, for instance nodal values (`pdim = 0`) or element values (`pdim = pdim(m)`). Each entity carries `nc` values, e.g. the displacements `u1`, `u2` of a node. The vector `v` is ordered entity by entity, `v = (u11, u12, u21, u22, ...)` with `uij` value `j` of entity `i`. Hence, a solution vector with `nc` degrees of freedom per node can be passed as is.

The values are copied and stored as a vector of length `ne` for `nc = 1` and as an `nc × ne` matrix with one column per entity otherwise, `ne` being the number of entities. A `Dataset` behaves like this array, so `data(m, :u)[1, 3]` is value 1 of entity 3.

Accessed through `data(e, id)` on a mesh entity `e`, a dataset is restricted to `e`:

- For `nc = 1` and `e` of dimension `pdim`, the value of `e` is returned as a scalar.

- Otherwise, the values of the entities of dimension `pdim` linked to `e` are returned as a vector ordered entity by entity. For nodal values with `nc = 2`, a node gets `(u1, u2)` and an element `(u11, u12, u21, u22, ...)` for its nodes in local order.

On the mesh level, `setdata!` creates a `Dataset` from a plain vector if its length matches the mesh, see [`Data`](@ref).

# Examples

```julia
m = Mesh(:quadtri)
setdata!(m, :u, Dataset(0, 1:12, 2))
data(node(m, 3), :u)       # [5, 6]
data(element(m, 2), :u)    # Nodes 2, 3, 6: [3, 4, 5, 6, 11, 12]
```
"""
struct Dataset{T,N} <: AbstractArray{T,N}
    pdim::Int
    values::Array{T,N}

    function Dataset(pdim::Int, v::AbstractVector, nc::Int=1)
        values = collect(nc == 1 ? v : reshape(v, nc, :))
        return new{eltype(values),ndims(values)}(pdim, values)
    end
end

Base.size(ds::Dataset) = size(ds.values)
Base.IndexStyle(::Type{<:Dataset}) = IndexLinear()
Base.getindex(ds::Dataset, i::Int) = ds.values[i]
