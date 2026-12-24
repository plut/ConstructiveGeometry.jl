using Test, LinearAlgebra, StaticArrays, FixedPointNumbers

isdefined(@__MODULE__, :BasicGeometry) || include("../src/BasicGeometry.jl")
#  @testset "FiniteVector & FiniteVectorArray" begin
#  	G = BasicGeometry
#  	v = G.FiniteVector{3, Float64}((1, 2, 3))
#  	@test v isa G.FiniteSVector{3, Float64}
#  	@test v == SA[1.0, 2.0, 3.0]
#  	@test_throws G.PredicateError G.FiniteVector{2}((NaN, 1.0))
#  	@test_throws G.PredicateError G.FiniteVector{2}((Inf, 0.0))
#  	@test_throws DimensionMismatch G.FiniteVector{3}([1.0, 2.0])
#  
#  	# Idempotent & narrowing conversions
#  	@test G.FiniteVector(v) === v
#  	@test G.FiniteVector{3}(v) === v
#  	@test_throws G.PredicateError G.FiniteVector{2, Float32}(G.FiniteVector{2, Float64}((1e300, 0.0)))
#  
#  	# Canonicalize, min, max
#  	vc = G.canonicalize(G.FiniteVector{2, Float64}((-0.0, 0.0)))
#  	@test !signbit(vc[1]) && !signbit(vc[2])
#  	a = G.FiniteVector{3, Float64}((1.0, 5.0, 2.0))
#  	b = G.FiniteVector{3, Float64}((3.0, 2.0, 4.0))
#  	@test min(a, b) === G.FiniteVector{3, Float64}((1.0, 2.0, 2.0))
#  	@test max(a, b) === G.FiniteVector{3, Float64}((3.0, 5.0, 4.0))
#  
#  	# FiniteVectorArray zero-copy reinterpret & validation
#  	raw = [SA[1.0, 2.0], SA[3.0, 4.0]]
#  	fva = G.FiniteVectorArray{2}(raw)
#  	@test length(fva) == 2
#  	@test fva[1] == SA[1.0, 2.0]
#  	@test_throws G.PredicateError G.FiniteVectorArray{2}([SA[1.0, Inf]])
#  end
@testset "PowerOfTwo & wide arithmetic" begin
	G = BasicGeometry
	W = BasicGeometry.WideOps
	p = G.PowerOfTwo(3)
	@test Int(p) == 8
	@test Float64(p) == 8.0
	@test p * 5 == 40
	@test p * 1.5 == 12.0
	@test (p << Val(2)) * p == G.PowerOfTwo(8)

	@test W.wide_mul(Int32(100_000), Int32(100_000)) === Int64(10_000_000_000)
	@test W.wide_det2((Int64(1) << 40, 0), (0, Int64(1) << 40)) === Int128(1) << 80
end
@testset "orient2, area, and 2D predicates" begin
	G = BasicGeometry
	k = Int64(1) << 54
	@test G.orient2((k, k), (k + 1, k), (k, k + 1)) > 0
	@test G.orient2((0., 0.), (1., 1.), (1., nextfloat(1.))) == eps()
	@test G.orient2((0., 0.), (4., 1.), (0., 5.)) == 20.0
	for x in (-1e-200, 1e-200)
		@test G.orient2((0., 0.), (x, 0.), (0., 1e-200)) ==
			copysign(nextfloat(0.), x)
	end
	@test G.det2(Float64, SA[0, 0], SA[50000, 0], SA[0, 50000]) == 2.5e9

	# twice_signed_area
	sq = [SA[0.0, 0.0], SA[2.0, 0.0], SA[2.0, 3.0], SA[0.0, 3.0]]
	@test G.twice_signed_area(sq) == 12.0
	@test G.twice_signed_area(sq, 4:-1:1) == -12.0
	@test G.twice_signed_area(sq, [1, 2, 3]) == 6.0
	@test G.twice_signed_area(sq, [1, 2]) == 0.0

	# line_intersection & segments_intersect
	@test G.line_intersection(SA[0., 0.], SA[1., 0.], SA[2., 1.], SA[2., 2.]) == SA[2., 0.]
	@test_throws ArgumentError G.line_intersection(SA[0., 0.], SA[1., 0.], SA[0., 1.], SA[1., 1.])

	@test G.segments_intersect(SA[0., 0.], SA[2., 2.], SA[0., 2.], SA[2., 0.])
	@test G.segments_intersect(SA[0., 0.], SA[2., 0.], SA[1., 0.], SA[3., 0.]) # collinear overlap
	@test !G.segments_intersect(SA[0., 0.], SA[1., 0.], SA[2., 0.], SA[3., 0.]) # collinear disjoint
	@test !G.segments_intersect(SA[0., 0.], SA[2., 0.], SA[1., 1.], SA[1., 2.])

	# point_in_segment & is_polygon_cusp
	@test G.point_in_segment(SA[0., 0.], SA[1., 1.], SA[2., 2.])
	@test !G.point_in_segment(SA[0., 0.], SA[3., 3.], SA[2., 2.])
	@test G.point_in_segment(SA[0., 0.], SA[3., 3.], SA[2., 2.]; inside = false)
	@test G.is_polygon_cusp(SA[0., 0.], SA[2., 0.], SA[1., 0.])
	@test !G.is_polygon_cusp(SA[0., 0.], SA[1., 0.], SA[2., 0.])
end
@testset "projectors & plane_normal" begin
	G = BasicGeometry
	@test G.max_axis(SA[0.1, -5.0, 2.0]) == -2
	@test G.min_axis(SA[3.0, 0.2, 5.0]) == 2
	@test_throws ArgumentError G.max_axis(SA[0.0, 0.0, 0.0])

	v = SVector{3, Float64}((10.0, 20.0, 30.0))
	@test G.project2d(3, v) === SVector{2,Float64}((10.0, 20.0))
	@test G.project2d(-3, v) === SVector{2,Float64}((20.0, 10.0))
end
@testset "ArrayVec" begin
	using .BasicGeometry.ArrayVecs
    v = @inferred ArrayVec{6,Int}()
    @test isempty(v)
    @test length(v) == 0
    @test capacity(v) == 6

    # push!, indexing, setindex!, pop!
    push!(v, 4)
    push!(v, 2)
    push!(v, 4)
    push!(v, 1)
    @test v == [4, 2, 4, 1]
    v[1] = 5
    @test pop!(v) == 1
    @test v == [5, 2, 4]

    # In-place sort! and unique! (exercising resize! and copy)
    vc = @inferred copy(v)
    @test vc isa ArrayVec{6,Int}
    push!(vc, 2)
    sort!(vc)
    unique!(vc)
    @test vc == [2, 4, 5]
    @test v == [5, 2, 4] # original untouched

    # Iterator constructor & type inference
    v2 = @inferred ArrayVec{6}((10, 20, 30))
    @test v2 isa ArrayVec{6,Int}
    @test v2 == [10, 20, 30]

    # Bounds & capacity errors
    @test_throws BoundsError v2[4]
    @test_throws BoundsError pop!(empty!(v2))
    @test_throws BoundsError ArrayVec{3}(1:4)
    @test_throws BoundsError resize!(v2, 7)
end
