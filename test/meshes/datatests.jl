@testitem "Data" begin

    using Test
    using MMJMesh.Meshes

    # -------------------------------------------------------------------------------------------------
    # Basic functionality
    # -------------------------------------------------------------------------------------------------

    # Test mesh
    m = Mesh(:quadtri)
    definegroup!(:bar, m, 2, [2])

    # Assign data
    setdata!(m, :foo, 1)
    setdata!(group(m, :bar), :foo, 2)
    setdata!(group(m, :elements), :foo, 3)
    setdata!(node(m, 1), :foo, 4)
    setdata!(element(m, 1), :foo, 5)

    # Test data(...)
    @test data(m, :foo) == 1
    @test data(group(m, :bar), :foo) == 2
    @test data(group(m, :elements), :foo) == 3
    @test data(node(m, 1), :foo) == 4
    @test data(element(m, 1), :foo) == 5
    @test data(element(m, 2), :foo) == 2
    @test data(element(m, 3), :foo) == 3
    @test data(edge(m, 1), :foo) == 1
    @test data(edge(m, 1), :baz) === nothing

    # Test hasdata(...)
    @test hasdata(edge(m, 1), :foo)
    @test !hasdata(edge(m, 1), :baz)
    @test hasdata(m, :foo)
    @test !hasdata(m, :baz)
    @test hasdata(group(m, :bar), :foo)
    @test !hasdata(group(m, :bar), :baz)

    # Test reassign data
    setdata!(m, :foo, 2)
    setdata!(group(m, :bar), :foo, 3)
    setdata!(group(m, :elements), :foo, 4)
    setdata!(node(m, 1), :foo, 5)
    setdata!(element(m, 1), :foo, 6)
    @test data(m, :foo) == 2
    @test data(group(m, :bar), :foo) == 3
    @test data(group(m, :elements), :foo) == 4
    @test data(node(m, 1), :foo) == 5
    @test data(element(m, 1), :foo) == 6
    @test data(element(m, 2), :foo) == 3
    @test data(element(m, 3), :foo) == 4
    @test data(edge(m, 1), :foo) == 2
    @test data(edge(m, 1), :baz) === nothing

    ## XXX

    # -------------------------------------------------------------------------------------------------
    # Test array data
    # -------------------------------------------------------------------------------------------------

    # Test mesh
    m = Mesh(:quadtri)

    # Assign data
    setdata!(m, :foo, 99)
    setdata!(m, :bar, [4, 1, 8])

    # Test data(...)
    @test data(element(m, 1), :foo) == 99
    @test data(element(m, 1), :bar) == 4
    @test data(element(m, 2), :bar) == 1
    @test data(element(m, 3), :bar) == 8

    # -------------------------------------------------------------------------------------------------
    # Test datasets
    # -------------------------------------------------------------------------------------------------

    # Test mesh, 6 nodes and 3 elements
    m = Mesh(:quadtri)

    # One value per node
    setdata!(m, :a, 10 * (1:6))
    @test data(m, :a) isa Dataset
    @test data(node(m, 3), :a) == 30
    @test data(element(m, 2), :a) == [20, 30, 60]

    # Two values per node, values are copied
    uHat = collect(1:12)
    setdata!(m, :u, uHat)
    uHat[1] = 99
    @test size(data(m, :u)) == (2, 6)
    @test data(m, :u)[1, 3] == 5
    @test data(node(m, 1), :u) == [1, 2]
    @test data(node(m, 3), :u) == [5, 6]
    @test data(element(m, 2), :u) == [3, 4, 5, 6, 11, 12]

    # Explicit dataset, two values per element
    setdata!(m, :w, Dataset(2, 1:6, 2))
    @test data(element(m, 2), :w) == [3, 4]

    # Returned as is: matrices, vectors of other length, vectors on groups
    setdata!(m, :K, [1 2; 3 4])
    setdata!(m, :c, [1, 2])
    setdata!(group(m, :elements), :g, [4, 1, 8])
    @test data(element(m, 1), :K) == [1 2; 3 4]
    @test data(element(m, 1), :c) == [1, 2]
    @test data(element(m, 1), :g) == [4, 1, 8]

end
