push!(LOAD_PATH,"../src/")

using Pkg
Pkg.instantiate()

using MMJMesh
using Documenter
using DocumenterMermaid

makedocs(
    sitename = "MMJMesh",
    format = Documenter.HTML(prettyurls = false, edit_link = "main"),
    build = "../build/apidoc",
    modules = [MMJMesh],
    checkdocs = :exports,
    pages = [
        "Home" => "index.md",
        "Common functions" => "common.md",
        "Meshes" => "meshes.md",
        "Gmsh" => "gmsh.md",
        "Topologies" => "topologies.md",
        "Geometries" => "geometries.md",
        "Mathematics" => "mathematics.md",
        "Plots" => "plots.md",
        "Base utilities" => "mmjbase.md",
        "Internals" => "internals.md"
    ]
)
