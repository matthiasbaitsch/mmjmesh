module Gmsh

# Modules needed by this module
import Gmsh as GmshLib
using Lerche
using Tables
using LinearAlgebra
using PrettyTables

using MMJMesh
using MMJMesh.Meshes
using MMJMesh.MMJBase
using MMJMesh.Topologies

export meshpath


# -------------------------------------------------------------------------------------------------
# Interface
# -------------------------------------------------------------------------------------------------

"""
    Mesh(filepath::String; verbosity=0)
    Mesh(geo::String; verbosity=0)

Read a mesh from a Gmsh mesh file (extension `.msh`) or generate it from a Gmsh input file (extension `.geo`). Any other string is taken as Gmsh input itself. The parameter `verbosity` is passed to Gmsh as `General.Verbosity`.

Physical groups become groups of the mesh. For a physical curve `c`, the nodes on the curve are available as group `c0` in addition.
"""
function MMJMesh.Meshes.Mesh(filepath::String; verbosity=0)
    if endswith(filepath, ".msh")
        return _readmsh(filepath)
    elseif endswith(filepath, ".geo")
        return _readgeo(filepath; verbosity=verbosity)
    else
        return _readgeostring(filepath; verbosity=verbosity)
    end
end

"""
    meshpath(filename::String)

Returns path to the specified mesh in `data/gmsh` folder.
"""
meshpath(filename::String) = joinpath(@__DIR__, "../../data/gmsh", filename)


# -------------------------------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------------------------------

# Parts
include("objecttable.jl")
include("arrayscanner.jl")
include("gmshmesh.jl")
include("readmesh.jl")


function _readmsh(filepath)
    gm = readmesh(filepath)
    D = dimension(gm)
    m = Mesh(coordinates(gm), D)

    ng(name) = Symbol(string(name) * "0")

    # Collect empty groups
    groupnamesbytag = Dict{Int,Symbol}()
    for g ∈ gm.physicalnames.names
        name = Symbol(g.name)
        definegroup!(name, m, g.dimension, Int[])
        groupnamesbytag[g.tag] = name
        if g.dimension == 1
            definegroup!(ng(name), m, 0, Int[])
        end
    end

    # Collect entities
    for eb ∈ gm.elementblocks.blocks
        d0 = eb.entitydim

        if d0 > 0
            # Links
            indices = addlinks!(m.topology, d0, 0, eb.tags, ConnectivityList(eb.nodetags))

            # Groups
            for tag ∈ gm.entities[d0][eb.entityTag].physicaltags
                name = groupnamesbytag[tag]
                m.groups[name] = m.groups[name] ∪ Group{MeshEntity{d0}}(indices)

                if d0 == 1
                    nn = ng(name)
                    m.groups[nn] = m.groups[nn] ∪ Group{MeshEntity{0}}(reshape(eb.nodetags, :))
                end
            end
        end
    end

    # Make sure that all links are created
    for d1 ∈ 1:D-1
        links(m.topology, D, d1)
    end

    return m
end


function _readgeo(filepath; verbosity)
    try
        f = tempname() * ".msh"
        GmshLib.gmsh.initialize()
        GmshLib.gmsh.option.setNumber("General.Verbosity", verbosity)
        GmshLib.gmsh.open(filepath)
        GmshLib.gmsh.write(f)
        GmshLib.gmsh.finalize()
        m = _readmsh(f)
        rm(f)
        return m
    catch e
        GmshLib.gmsh.finalize()
        throw(e)
    end
end


function _readgeostring(s; verbosity)
    f = tempname() * ".geo"
    io = open(f, "a")
    println(io, s)
    close(io)
    m = _readgeo(f, verbosity=verbosity)
    rm(f)
    return m
end

end