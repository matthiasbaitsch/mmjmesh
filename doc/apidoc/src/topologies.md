```@meta
CurrentModule = MMJMesh.Topologies
CollapsedDocStrings = true
```

# Topologies

The topology of a mesh knows which entities are connected to each other. It is used by the module [`Meshes`](meshes.md), working with it directly is rarely necessary.

## Topology

```@docs
Topology
Topology(::Int, ::Int)
addlinks!
links
nlinks
nentities
entity
isanonymous
Base.show(::IO, ::Topology)
```

## Connectivity lists

```@docs
ConnectivityList
ConnectivityList()
inverse
maxlinkssize
Base.push!(::ConnectivityList, ::Vector{Int})
Base.length(::ConnectivityList)
Base.length(::ConnectivityList, ::Int)
Base.getindex(::ConnectivityList, ::Int)
Base.getindex(::ConnectivityList, ::Int, ::Int)
Base.adjoint(::ConnectivityList)
```
