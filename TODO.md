# TODO

- `Mesh` with a Gmsh string: leave no files, e.g. run Gmsh in a temporary folder, so a `Save` in the geometry does not write into the current folder
- Support Gmsh 5 (Gmsh.jl 0.4) and remove the `Gmsh = "0.3"` compat bound: Gmsh 5 writes MSH format 4.2, which adds `numEmbedded entityDim entityTag ...` to curves, surfaces and volumes in `$Entities`; `readmesh.jl` only reads 4.1 and should check the version in `$MeshFormat`
