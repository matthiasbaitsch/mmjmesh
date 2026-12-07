module Meshes

# Modules needed by this module
using LinearAlgebra

using MMJMesh
using MMJMesh.MMJBase
using MMJMesh.Topologies
using MMJMesh.Geometries
using MMJMesh.Mathematics

import MMJMesh: coordinate, coordinates

# Parts
include("data.jl")
include("groups.jl")
include("meshes.jl")
include("meshentities.jl")
include("meshentitylists.jl")
include("meshentitygroups.jl")
include("data-implementation.jl")
include("common.jl")
include("build.jl")
include("predicates.jl")

# Exports

## groups.jl
export Group, GroupCollection, addrecipe!, clearcache!, name, names

## mesh.jl
export Mesh
export indices, nelements, element, elements, entity, entities

## meshentities.jl
export MeshEntity, Node, Edge, Face, Solid, index, geometry, geometrytype, area

## common.jl
export nnodes, nedges, nfaces, nsolids
export node, edge, face, solid
export nodes, edges, faces, solids
export nodeindex, nodeindices, edgeindices, faceindices, solidindices

## entitygroups.jl
export definegroup!, group, groupids, edim
export ngroups, groupnames, hasgroups
export groupname, groupnames

## data.jl
export Dataset

## data-implementation.jl
export setdata!, hasdata, data

## build.jl
export addnode!, addnodes!, addelement!, addelements!

## predicates.jl
export on

end