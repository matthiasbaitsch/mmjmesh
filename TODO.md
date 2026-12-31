# TODO

- `Mesh` with a Gmsh string: leave no files, e.g. run Gmsh in a temporary folder, so a `Save` in the geometry does not write into the current folder
- Support Gmsh 5 (Gmsh.jl 0.4) and remove the `Gmsh = "0.3"` compat bound: Gmsh 5 writes MSH format 4.2, which adds `numEmbedded entityDim entityTag ...` to curves, surfaces and volumes in `$Entities`; `readmesh.jl` only reads 4.1 and should check the version in `$MeshFormat`
- Rethink the API documentation, it is a mixture of a written text and a generated reference and hard to get into. Clarify who uses it, whether readers search by task or by type, and how it relates to the guide. Ideas: summary tables with one line per function generated from the docstrings as in Javadoc, pages by type, links from the guide to the functions, subheadings for the three ways to construct a `Mesh`
- Write the missing docstrings, mainly in `Mathematics` (49 exported names) and `MMJBase` (12)
