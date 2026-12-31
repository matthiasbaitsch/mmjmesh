```@meta
CurrentModule = MMJMesh.Geometries
CollapsedDocStrings = true
```

# Geometries

## Geometric objects

```@docs
Point
HLine
VLine
Segment
Box
```

## Functions

```@docs
center
measure
boundingbox
diagonal
sides
in_with_tol
parametrization
parameterof
```

## Abstract and interpolated objects

```@docs
GeometricObject
GeometricObjectP
GeometricObjectI
```

## Geometry of a mesh

```@docs
Geometry
Base.length(::Geometry, ::Int)
Base.getindex(::Geometry, ::Int, ::Int)
```
