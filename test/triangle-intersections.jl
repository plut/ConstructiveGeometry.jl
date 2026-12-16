using Test, StaticArrays, LinearAlgebra
isdefined(@__MODULE__, :TriangleIntersections) ||
	include(joinpath(@__DIR__, "..", "src", "TriangleIntersections.jl"))
using .TriangleIntersections: @match_signs
const TI = TriangleIntersections
const TC = TI.Constants

function rotate_signs((x, y, z))
	a, b, c = 1, 2, 3
	@match_signs (x, y, z) (a, b, c) begin
		"+++" => (turn, flip, (x, y, z), (a, b, c), (1, 1, 1))
		"+--" => (turn, flip, (x, y, z), (a, b, c), (1, -1, -1))
		"0--" => (turn, flip, (x, y, z), (a, b, c), (0, -1, -1))
		"0+-" => (turn, flip, (x, y, z), (a, b, c), (0, 1, -1))
		"+00" => (turn, flip, (x, y, z), (a, b, c), (1, 0, 0))
		"000" => (turn, flip, (x, y, z), (a, b, c), (0, 0, 0))
	end
end

@testset "Triangle intersections" begin
	@testset "Sign rotations also rotate vertex labels" begin
		for signs in Iterators.product(-1:1, -1:1, -1:1)
			k, flip, values, labels, pattern = rotate_signs(signs)
			@test labels == ntuple(i -> mod1(i + k, 3), 3)
			@test values == map(i -> signs[i], labels)
			@test values == (flip ? .-pattern : pattern)
		end
	end

	@testset "Feature labels and short edges" begin
		a, b, c = SA[0., 0., 0.], SA[4., 0., 0.], SA[0., 4., 0.]
		@test TI.degeneracy((a, b, c)) == TC.invalid
		@test TI.degeneracy((a, b, (a+b)/2)) == TC.vertex3
		@test TI.degeneracy((a, a, b)) == TC.edge12
		@test TI.same_edge(TC.vertex1, TC.edge12)
		@test !TI.same_edge(TC.vertex3, TC.edge12)
		for i in 1:3
			@test TI.index(TC.vertices[i], TI.isvertex) == i
			@test TI.index(TC.Position(1 << (i-1)), TI.isedge) == i
		end
	end

	@testset "Changing triangle order and winding preserves the cut" begin
		a = (SA[0., 0., 0.], SA[4., 0., 0.], SA[0., 4., 0.])
		b = (SA[1., 1., -1.], SA[1., 1., 1.], SA[1., 4., 0.])
		c = (SA[1., 1., 0.], SA[2., 1., 0.], SA[1., 2., 0.])
		d = (SA[0., 0., 0.], SA[-1., 0., 1.], SA[0., -1., 1.])
		e = (a[1], a[2], SA[0., 0., 2.])
		f = (SA[1., 0., -1.], SA[1., 2., 1.], SA[1., 4., -1.])
		cut = [SA[1., 1., 0.], SA[1., 3., 0.]]
		for (t, expected) in ((b, cut), (c, sort(collect(c))),
				(d, [a[1]]), (e, [a[1], a[2]]), (f, cut))
			for i in 1:3, j in 1:3, x in (a, reverse(a)), y in (t, reverse(t))
				u = ntuple(k -> x[mod1(k+i, 3)], 3)
				v = ntuple(k -> y[mod1(k+j, 3)], 3)
				for (p, q) in ((u, v), (v, u))
					result = @inferred TI.inter(p, q)
					@test sort(first.(result)) ≈ expected
					for (point, labels) in result, (tri, l) in zip((p, q), labels)
						if point in tri
							@test TI.isvertex(l)
							@test tri[TI.index(l, TI.isvertex)] == point
						elseif TI.isedge(l)
							i = TI.index(l, TI.isedge)
							r, s = tri[mod1(i+1, 3)], tri[mod1(i+2, 3)]
							@test iszero(cross(point - r, s - r))
						end
					end
				end
			end
		end
	end
end

@testset "Coplanar polygon storage" begin
	a = (SA[-2., -1., 0.], SA[2., -1., 0.], SA[0., 2., 0.])
	b = map(-, a)
	r = TI.inter(a, b)
	@test length(r) == TI.allocsize(r) == 6
	@test all(x -> all(TI.isedge, last(x)), r)
	@test_throws BoundsError r[7]
	@test_throws BoundsError push!(r, r[1])
	@test isempty(empty!(r))
	@test_throws BoundsError r[1]
end

include("triangles-oracle.jl")

@testset "Distance tolerance" begin
	for s in (1e-4, 1., 1e4)
		a = (SA[0., 0., 0.], SA[s, 0., 0.], SA[0., s, 0.])
		ε = s * 1e-3
		shift(z) = map(p -> p + SA[0., 0., z], a)
		@test length(TI.inter(a, shift(ε/2), ε)) == 3
		@test isempty(TI.inter(a, shift(2ε), ε))
		@test TI.coplanar(a, shift(ε/2), ε)
		@test !TI.coplanar(a, shift(2ε), ε)
		u = map(SVector{3,Float32}, a)
		@test TI.tolerance(u, u, ε) isa Float32
		@test eltype(first(TI.inter(u, u, ε))[1]) == Float32
	end
end

@testset "Interval endpoints on a shallow crossing" begin
	# On the x-axis A spans [-1/2, 1/2] and B spans [-3/8, 3/8].
	# Their tilted edges pass close together away from this axis.
	for T in (Float32, Float64)
		ε, h = T(1/1024), T(1/256)
		a = (SA{T}[-1, -1, 0], SA{T}[1, -1, 0], SA{T}[0, 1, 0])
		b = (SA{T}[0, -1, -h], SA{T}[3/4, 1, h], SA{T}[-3/4, 1, h])
		c = map(p -> SA{T}[1 + p[1], -p[2], -p[3]], b)
		for (u, v, i) in ((a, b, 1), (b, a, 2))
			hit = TI.inter(u, v, ε)
			@test sort([p[1] for (p, _) in hit]) == T[-3/8, 3/8]
			@test all(x -> x[2][i] == TC.interior, hit)
		end
		# C starts at 5/8, leaving a gap of 128ε.
		@test isempty(TI.inter(a, c, ε))
		@test isempty(TI.inter(c, a, ε))
	end
end

@testset "Overlapping edge tolerances" begin
	# The centroid is within one unit of all three supporting lines.
	# A segment, a polygon and a point can each meet the triangle there.
	b = (SA[0., 0., 0.], SA[3., 0., 0.], SA[0., 3., 0.])
	p, h = SA[1., 1., 0.], SA[0., 0., 4.]
	for q in (b, circshift(b, 1), circshift(b, 2)),
			a in ((p, b[2], p+h), (p, b[2], b[3]), (p, b[2]+h, b[3]+h))
		hit = TI.inter(a, q, 1.)
		@test (p, (TC.vertex1, TC.interior)) in hit
	end
end

@testset "A point near both sides of a thin triangle" begin
	# Both long edges pass within ε of p. Their common vertex is a
	# whole unit away, so snapping the contact to that vertex is wrong.
	a = (SA[0., 0., 0.], SA[8., 0., 0.], SA[8., 1/8, 0.])
	p = SA[1., 1/128, 0.]
	b = (p, SA[1., 0., 1.], SA[2., 0., 1.])
	for t in (a, circshift(a, 1), circshift(a, 2)), ε in (1/64, 1/1024)
		@test only(TI.inter(b, t, ε)) == (p, (TC.vertex1, TC.interior))
	end
end

@testset "Coplanarity across a change of dominant axis" begin
	a = (SA[.084, .264, .652], SA[.591, .839, -.430], SA[.808, .785, -.593])
	b = (SA[.659, .237, .104], SA[.078, .437, .485], SA[.807, .281, -.088])
	@test @inferred TI.coplanar(a, b, .001)
	@test length(TI.inter(a, b, .001)) == 4
end

@testset "Coordinatewise distances at diagonal features" begin
	for T in (Float32, Float64)
		ε = T(1/64)
		o = zero(SVector{3, T})
		p = SVector{3, T}(1, 0, 0)
		d = SVector{3, T}(1, 1, 1)
		# Each coordinate fits in ε even though the Euclidean length exceeds ε.
		@test TI.samepoint(o, ε*d, ε)
		@test TI.degeneracy((o, ε*d, p), ε) == TC.edge12
		@test TI.degeneracy((o, ε*d, 2ε*d), ε) == TC.interior

		# The normal is (1, 1, 1). Moving by ε in each coordinate
		# changes x + y + z by 3ε.
		a = (p, SVector{3, T}(0, 1, 0), SVector{3, T}(0, 0, 1))
		for (gap, near) in ((3ε/4, true), (5ε/4, false))
			b = map(x -> x + gap*d, a)
			@test TI.coplanar(a, b, ε) == near
			@test !isempty(TI.inter(a, b, ε)) == near

			# Along (t, t, 0) the cuts end at 1/2 and start at 1/2 + gap.
			u = (SVector{3, T}(0, -2, 0), SVector{3, T}(2, 0, 0),
				SVector{3, T}(-1, 1, 0))
			v = (SVector{3, T}(1+gap, 1+gap, -1), SVector{3, T}(gap, gap, 1),
				SVector{3, T}(2+gap, 2+gap, 1))
			@test length(TI.inter(u, v, ε)) == Int(near)
			@test length(TI.inter(v, u, ε)) == Int(near)
		end
	end
end

using FixedPointNumbers: Fixed
@testset "Fixed input, floating construction" begin
	for T in (Fixed{Int64,10}, Fixed{Int64,16})
		a = (T[0, 0, 0], T[3, 0, 0], T[0, 3, 0])
		b = (T[1, 0, -1], T[1, 0, 1], T[1, 3, 0])
		u, v = map(SVector{3,T}, a), map(SVector{3,T}, b)
		@test TI.degeneracy(u) == TC.invalid
		# The area here is a quarter of one grid step. Rounding the
		# comparison threshold to the input grid would make it zero.
		ε = eps(T)
		short = (zero(first(u)), SVector{3,T}(1/4, 0, 0),
			SVector{3,T}(1/8, ε, 0))
		@test TI.degeneracy(short) == TC.invalid
		@test TI.degeneracy(short, ε) == TC.vertex3
		@test TI.coplanar(u, u)
		cut = @inferred TI.inter(u, v)
		@test eltype(first(cut)[1]) == Float64
		@test sort(first.(cut)) == [SA[1., 0., 0.], SA[1., 2., 0.]]
	end
end
