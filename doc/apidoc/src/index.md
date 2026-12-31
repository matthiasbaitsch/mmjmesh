# MMJMesh.jl

MMJMesh is a mesh library for the implementation of finite element methods and postprocessing tools. This is the reference of its functions and types. For an introduction with many examples, see the [user guide](https://matthiasbaitsch.github.io/mmjmesh/guide).

## Modules

The library is divided into modules which have to be loaded individually, `using MMJMesh` provides the [common functions](common.md) only.

| Module | Content |
|:-------|:--------|
| [`MMJMesh`](common.md) | Functions shared by all modules, type aliases |
| [`MMJMesh.Meshes`](meshes.md) | Meshes, mesh entities, groups and data |
| [`MMJMesh.Utilities`](meshes.md#Generate-meshes) | Generate meshes on intervals and rectangles |
| [`MMJMesh.Gmsh`](gmsh.md) | Read meshes from Gmsh |
| [`MMJMesh.Topologies`](topologies.md) | Connections between mesh entities |
| [`MMJMesh.Geometries`](geometries.md) | Points, lines, boxes and other geometric objects |
| [`MMJMesh.Mathematics`](mathematics.md) | Functions, function spaces and finite elements |
| [`MMJMesh.Plots`](plots.md) | Plot meshes and functions with Makie |
| [`MMJMesh.MMJBase`](mmjbase.md) | Helpers used by the other modules |

Functions and types which are not exported are collected on the page [Internals](internals.md). They can change without notice.

## Example

```@example
using MMJMesh
using MMJMesh.Meshes
using MMJMesh.Utilities

m = Mesh(4.0, 2.0, 4, meshtype=TRIANGLE)
setdata!(m, :thickness, 0.2)
setdata!(element(m, 1), :thickness, 0.4)

println("Nodes:                ", nnodes(m))
println("Elements:             ", nelements(m))
println("Nodes at the bottom:  ", nodeindices(m, :b1))
println("Nodes of element 1:   ", nodeindices(element(m, 1)))
println("Total area:           ", sum(area.(elements(m))))
println("Thickness, element 1: ", data(element(m, 1), :thickness))
println("Thickness, element 2: ", data(element(m, 2), :thickness))
```

## Index

```@index
Pages = ["common.md", "meshes.md", "gmsh.md", "topologies.md", "geometries.md", "mathematics.md", "plots.md", "mmjbase.md"]
```
