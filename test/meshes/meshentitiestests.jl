@testitem "MeshEntity" begin

    using Test

    using MMJMesh
    using MMJMesh.Meshes
    using MMJMesh.Utilities
    using MMJMesh.Geometries

    using MMJMesh.Meshes: geometrytype


    # Set up
    m = Mesh(:quadtri)


    # -------------------------------------------------------------------------------------------------
    # Dimensions of types
    # -------------------------------------------------------------------------------------------------

    @test pdim(Node) == 0
    @test pdim(Edge) == 1
    @test pdim(Face) == 2
    @test pdim(Solid) == 3

    @test gdim(Node{1}) == 1
    @test gdim(Edge{2}) == 2
    @test gdim(Face{3}) == 3
    @test gdim(Solid{3}) == 3

    @test nnodes(Node) == 1
    @test nnodes(Edge{2,3}) == 3
    @test nnodes(Face{3,4}) == 4


    # -------------------------------------------------------------------------------------------------
    # Node
    # -------------------------------------------------------------------------------------------------

    n5 = node(m, 5)
    @test pdim(n5) == 0
    @test gdim(n5) == 2
    @test nedges(n5) == 3
    @test coordinates(n5) == [0.9, 1.0]
    @test coordinates(n5, 1) == 0.9
    @test coordinates(n5, 2) == 1.0
    @test coordinates(n5, :) == coordinates(n5)
    @test nnodes(n5) == 1
    @test nodeindices(n5) == [5]
    @test nodes(n5) |> indices == [5]
    @test node(n5, 1) == n5


    # -------------------------------------------------------------------------------------------------
    # Edge
    # -------------------------------------------------------------------------------------------------

    e2 = edge(m, 2)
    @test pdim(e2) == 1
    @test gdim(e2) == 2
    @test nnodes(e2) == 2
    @test length(e2) == hypot(0.1, 0.9)

    g = geometry(e2)
    p = parametrization(g)
    @test p(-1) == coordinates(e2, 1)
    @test p(1) == coordinates(e2, 2)


    # -------------------------------------------------------------------------------------------------
    # Face
    # -------------------------------------------------------------------------------------------------

    f1 = face(m, 1)
    @test pdim(f1) == 2
    @test gdim(f1) == 2
    @test nnodes(f1) == 4
    @test nodes(f1) |> indices == [1, 2, 5, 4]
    @test edges(f1) |> indices == [1, 2, 3, 4]
    @test nodeindices(f1) == [1, 2, 5, 4]
    @test edgeindices(f1) == [1, 2, 3, 4]
    @test faces(f1) |> indices == [1]
    @test faceindices(f1) == [1]
    @test nfaces(f1) == 1
    @test coordinates(f1) == [0.0 1.0 0.9 0.1; 0.0 0.1 1.0 0.9]
    @test coordinates(f1, 1) == [0.0; 0.0]
    @test coordinates(f1, 2) == [1.0; 0.1]
    @test coordinates(f1, 4) == [0.1; 0.9]

    f3 = face(m, 3)
    @test nnodes(f3) == 3
    @test nodes(f3) |> indices == [2, 6, 5]
    @test nodeindices(f3) == [2, 6, 5]
    @test coordinates(f3) == [1.0 1.9 0.9; 0.1 0.9 1.0]
    @test coordinates(f3, 1) == [1.0, 0.1]
    @test coordinates(f3, 2) == [1.9, 0.9]
    @test coordinates(f3, 3) == [0.9, 1.0]


    # -------------------------------------------------------------------------------------------------
    # Geometry
    # -------------------------------------------------------------------------------------------------

    m = Mesh(4.0, 2.0, 4, 1)
    n = node(m, 1)
    f = face(m, 3)
    phi = parametrization(geometry(f))

    @test geometry(n) isa Point
    @test geometrytype(f) == Box
    @test geometry(f) isa Box

    @test phi(-1, -1) == coordinates(f, 1)
    @test phi(1, -1) == coordinates(f, 2)
    @test phi(1, 1) == coordinates(f, 3)
    @test phi(-1, 1) == coordinates(f, 4)

    # Center
    @test center(n) == coordinates(n)
    @test center(edge(m, 1)) == [0.5, 0.0]
    @test center(f) == [2.5, 1.0]
    @test center(geometry(n)) == center(n)
    @test center(geometry(f)) == center(f)
    @test center(f) ≈ phi(0, 0)


    # -------------------------------------------------------------------------------------------------
    # Access to parts
    # -------------------------------------------------------------------------------------------------

    m = Mesh(1.0, 1.0, 3)

    e = element(m, 1)
    @test node(e, 1) === node(m, 1)
    @test node(e, 2) === node(m, 2)
    @test node(e, 3) === node(m, 6)
    @test node(e, 4) === node(m, 5)
    @test edge(e, 1) == edge(m, 1)

    e = element(m, 9)
    @test node(e, 1) === node(m, 11)
    @test edge(e, 3) === edge(m, 24)


    # -------------------------------------------------------------------------------------------------
    # Access multiple coordinates
    # -------------------------------------------------------------------------------------------------

    m = Mesh(4.0, 2.0, 4, 1)
    @test coordinates(m, [3, 9]) == stack([coordinates(m, 3), coordinates(m, 9)])
    @test coordinates(face(m, 2), [1, 3]) == coordinates(m, [2, 8])

    # Same selectors for mesh and mesh entity
    f = face(m, 2)
    @test coordinates(f, :) == coordinates(f)
    @test coordinates(f, 3, 1) == coordinates(m, 8, 1)
    @test coordinates(f, [1, 3], 2) == coordinates(m, [2, 8], 2)
    @test coordinates(f, :, 1) == coordinates(m, nodeindices(f), 1)
    definegroup!(:g, m, 0, [1, 3, 8])
    @test coordinates(f, :g) == coordinates(m, [3, 8])
    @test coordinates(f, :g, 1) == coordinates(m, [3, 8], 1)
    @test coordinates(node(m, 3), :, 1) == coordinates(m, [3], 1)
    @test coordinates(m, :, :) == coordinates(m)
    @test coordinates(m, 8, :) == coordinates(m, 8)
    @test coordinates(f, :, :) == coordinates(f)
    @test coordinates(f, [1, 3], :) == coordinates(f, [1, 3])

    # Single coordinate
    @test coordinates(f, 3, 1) == coordinates(node(f, 3), 1)
    @test coordinates(m, 8, 2) == coordinates(node(m, 8), 2)

    # Invalid selectors
    @test_throws BoundsError coordinates(m, nnodes(m) + 1)
    @test_throws BoundsError coordinates(f, 5)
    @test_throws BoundsError coordinates(node(m, 8), 3)


    # -------------------------------------------------------------------------------------------------
    # Access multiple entities
    # -------------------------------------------------------------------------------------------------

    m = Mesh(4.0, 2.0, 4)
    ee = entities(m, 1, [3, 8, 11])
    @test length(ee) == 3
    @test typeof(ee) == MMJMesh.Meshes.MeshEntityList{1}
    @test ee == edges(m)[[3, 8, 11]]


    # -------------------------------------------------------------------------------------------------
    # Group based selection
    # -------------------------------------------------------------------------------------------------

    m = Mesh(4.0, 2.0, 4)
    @test nodes(m, :b1) |> indices == 1:5
    @test edges(m, :b1) |> indices == [1, 5, 8, 11]
    @test edges(m, :b1; select=any) |> indices == [1, 2, 4, 5, 6, 8, 9, 11, 12]
    @test faces(m, :b1) |> indices == []
    @test faces(m, :b1; select=any) |> indices == 1:4


    # -------------------------------------------------------------------------------------------------
    # Access indices of entity subsets
    # -------------------------------------------------------------------------------------------------

    m = Mesh(4.0, 2.0, 4)
    @test edges(m, [2, 3, 4, 9]) |> nodes |> indices == [1, 2, 4, 6, 7, 9]
    @test edges(m, [2, 3, 4, 9]) |> faces |> indices == [1, 2, 3, 4, 5]
    @test edges(m, [2, 3, 4, 9]) |> nodeindices == [1, 2, 4, 6, 7, 9]
    @test edges(m, [2, 3, 4, 9]) |> faceindices == [1, 2, 3, 4, 5]


    # -------------------------------------------------------------------------------------------------
    # Access all entities
    # -------------------------------------------------------------------------------------------------

    m = Mesh(4.0, 2.0, 4)
    f = face(m, 3)
    @test sum(index(e) for e = entities(f)) == sum(nodeindices(f)) + sum(edgeindices(f)) + 3


    # -------------------------------------------------------------------------------------------------
    # Area of faces represented by a box
    # -------------------------------------------------------------------------------------------------

    @test geometrytype(f) == Box
    @test area(f) ≈ 1
    @test sum(area.(faces(m))) ≈ 8

end
