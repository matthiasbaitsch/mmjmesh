```@meta
CollapsedDocStrings = true
```

# Internals

Functions and types which are not exported. They are documented for the development of MMJMesh and can change without notice.

```@autodocs
Modules = [
    MMJMesh.MMJBase, MMJMesh.Mathematics, MMJMesh.Geometries, MMJMesh.Meshes,
    MMJMesh.Plots, MMJMesh.Plots.Symbols
]
Public = false
Filter = o -> o ∉ (MMJMesh.Meshes.Data, MMJMesh.Meshes.entities_in)
```
