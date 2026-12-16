using Test, ConstructiveGeometry, StaticArrays
import FixedPointNumbers
@testset "loop containment belongs to Shapes" begin
	S = ConstructiveGeometry.Shapes
	loops = [[(r,r),(-r,r),(-r,-r),(r,-r)] for r in (10.,1.,5.)]
	@test S.loop_hierarchy(loops) == (parent=[0,3,1], depth=[0,2,1])
	@test S.point_in_loop((0.,0.), loops[1]) == 1
	@test S.point_in_loop((10.,0.), loops[1]) == 0
	@test S.point_in_loop((11.,0.), loops[1]) == -1
	@test S.signed_area(loops[1]) == 400.
	@test S.signed_area(reverse(loops[1])) == -400.

	loop = SVector{2,Float64}.(loops[1])
	@test S.point_in_polygon(SA[0., 0.], loop) === :inside
	@test S.point_in_polygon(SA[10., 0.], loop) === :on
	@test S.point_in_polygon(SA[11., 0.], loop) === :outside
	for path in (loop, reverse(loop))
		seed = S.interior_point(path)
		@test S.point_in_polygon(seed, path) === :inside
		@test S.point_in_polygon(path; orientation=false) == seed
	end
end

@testset "twice signed polygon area" begin
	S = ConstructiveGeometry.Shapes
	for T in (Int32, Int64, Float32, Float64)
		loop = SVector{2,T}[(0,0), (1,0), (0,1)]
		doubled = @inferred S.twice_signed_area(loop)
		@test doubled == 1
		@test (@inferred S.twice_signed_area(reverse(loop))) == -1
		empty_area = @inferred S.twice_signed_area(empty(loop))
		@test empty_area isa typeof(doubled) && iszero(empty_area)
		@test (@inferred S.signed_area(loop)) === 0.5
	end
	tiny = [(0.,0.), (nextfloat(0.),0.), (0.,1.)]
	@test S.twice_signed_area(tiny) === nextfloat(0.)
	@test iszero(S.signed_area(tiny))
	for T in (Int32, Int64)
		a,b = typemin(T),typemax(T)
		loop = SVector{2,T}[(a,a), (b,a), (b,b), (a,b)]
		@test (@inferred S.twice_signed_area(loop)) == 2*(big(b)-a)^2
	end
	# These nested triangles have twice-areas differing by one at order 2^54.
	n = Int64(1) << 54
	outer = [(Int64(0),Int64(0)), (n,Int64(0)), (Int64(0),Int64(1))]
	inner = [outer[1],(n-1,Int64(0)),outer[3]]
	@test S.twice_signed_area(outer) - S.twice_signed_area(inner) == 1
	# The hierarchy's sample vertex must lie strictly inside the parent.
	outer_square = [(0,0),(n,0),(n,n),(0,n)]
	inner_square = [(1,1),(n-1,1),(n-1,n-1),(1,n-1)]
	@test S.loop_hierarchy([inner_square,outer_square]) == (parent=[2,0],depth=[1,0])
	F = FixedPointNumbers.Fixed{Int64,16}
	o = Int64(1) << 58
	q(x,y) = SA[reinterpret(F,o+x), reinterpret(F,o+y)]
	loop = [q(0,0),q(1,0),q(0,1)]
	@test (@inferred S.twice_signed_area(loop)) == 1//(Int64(1)<<32)
	@test (@inferred S.signed_area(loop)) === ldexp(1.0,-33)
	z = @inferred S.twice_signed_area(empty(loop))
	@test z isa Rational{BigInt} && iszero(z)
	Fraw = FixedPointNumbers.Fixed{Int8,7}
	hi = typemax(Fraw)
	fractional = [SA[zero(hi),zero(hi)],SA[hi,zero(hi)],SA[zero(hi),hi]]
	@test (@inferred S.twice_signed_area(fractional)) == (127//128)^2
end
