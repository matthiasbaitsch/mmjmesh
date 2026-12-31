
function setdata!(m::Mesh, id::Symbol, value)
    m.data.meshdata[id] = _todataset(m, value)
    nothing
end

_todataset(::Mesh, value) = value
_todataset(::Mesh, ds::Dataset{T,1}) where {T} = ds

function _todataset(m::Mesh, v::AbstractVector)
    nn = nnodes(m)
    length(v) == nn && return Dataset(0, v)
    length(v) == nelements(m) && return Dataset(pdim(m), v)
    length(v) > nn && length(v) % nn == 0 && return Dataset(0, v, length(v) ÷ nn)
    return v
end

function setdata!(g::Group, id::Symbol, value)
    g.mesh.data.groupdata[Pair(id, name(g))] = value
    nothing
end

function setdata!(e::MeshEntity, id::Symbol, value)
    e.mesh.data.entitydata[(id, pdim(e), index(e))] = value
    nothing
end

setdata!(es::AbstractVector{<:MeshEntity}, id::Symbol, value) = foreach(e -> setdata!(e, id, value), es)

data(m::Mesh, id::Symbol) = m.data.meshdata[id]

data(g::Group, id::Symbol) = g.mesh.data.groupdata[Pair(id, name(g))]

hasdata(m::Mesh, id::Symbol) = haskey(m.data.meshdata, id)
hasdata(g::Group, id::Symbol) = haskey(g.mesh.data.groupdata, Pair(id, name(g)))
hasdata(e::MeshEntity, id::Symbol) = !isnothing(data(e, id))


_retrieve_entitydata(::MeshEntity, v) = v

_retrieve_entitydata(e::MeshEntity, ds::Dataset{T,1}) where {T} =
    pdim(e) == ds.pdim ? ds.values[index(e)] : ds.values[indices(e, ds.pdim)]

_retrieve_entitydata(e::MeshEntity, ds::Dataset{T,2}) where {T} =
    vec(ds.values[:, indices(e, ds.pdim)])


function data(e::MeshEntity, id::Symbol)
    d = e.mesh.data

    # Entity
    key = (id, pdim(e), index(e))
    haskey(d.entitydata, key) && return _retrieve_entitydata(e, d.entitydata[key])

    # Group
    for gn in groupnames(e)
        key = Pair(id, gn)
        haskey(d.groupdata, key) && return _retrieve_entitydata(e, d.groupdata[key])
    end

    # Mesh
    haskey(d.meshdata, id) && return _retrieve_entitydata(e, d.meshdata[id])

    nothing
end