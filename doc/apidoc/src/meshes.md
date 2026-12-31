```@meta
CurrentModule = MMJMesh.Meshes
CollapsedDocStrings = true
```

# Meshes

A [`Mesh`](@ref) consists of a [topology](topologies.md), a [geometry](geometries.md), groups and data. It is made up of mesh entities: nodes, edges, faces and solids. The entities of the highest dimension in a mesh are also called elements.

## Generate meshes

The methods for intervals and rectangles are available after `using MMJMesh.Utilities`, the ones for Gmsh after `using MMJMesh.Gmsh`.

```@docs
Mesh
Mesh(::Symbol)
MMJMesh.Utilities.Meshtype
Mesh(::String)
```

## Build meshes incrementally

```@docs
addnode!
addnodes!
addelement!
addelements!
```

## Mesh entities

```@docs
MeshEntity
Node
Edge
Face
Solid
index
geometry
geometrytype
area
```

The functions [`id`](@ref), [`pdim`](@ref), [`gdim`](@ref), [`coordinates`](@ref) and [`center`](@ref) are available for mesh entities as well.

## Access entities

### Single entities

```@docs
node
edge
face
solid
element
entity
```

### Several entities

```@docs
nodes
edges
faces
solids
elements
entities
```

### Numbers of entities

```@docs
nnodes
nedges
nfaces
nsolids
nelements
```

### Indices

```@docs
nodeindex
nodeindices
edgeindices
faceindices
solidindices
indices
```

### Predicates

Predicates select entities by their position or by their connections.

```@docs
on
entities_in
```

## Groups

```@docs
group
definegroup!
name
groupname
groupnames
ngroups
hasgroups
groupids
edim
```

### Types and predefined groups

```@docs
Group
GroupCollection
names
addrecipe!
clearcache!
```

## Data

```@docs
setdata!
data
hasdata
Data
Dataset
```
