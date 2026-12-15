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
		@test_throws ArgumentError TI.inter(a, a, -ε)
		@test_throws ArgumentError TI.inter(a, a, NaN)
	end
end
