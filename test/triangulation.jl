using Test, LinearAlgebra, StaticArrays
isdefined(@__MODULE__, :BasicGeometry) || include("../src/BasicGeometry.jl")
isdefined(@__MODULE__, :Triangulation) || include("../src/Triangulation.jl")
@testset "Triangulation: convex & planar faces" begin
	G = BasicGeometry
	V = BasicGeometry.Verification
	T = Triangulation
	P = Projectors
	p = [SA[8., 1., 2.], SA[8., 3., 2.], SA[8., 3., 4.],
		SA[8., 1., 4.], SA[8., 2., 3.], SA[8., 2., 2.]]
	@test abs(first(V.unwrap(G.plane_normal(p)))) ≈ 1
	labels = Int32[12, 21, 33, 41, 52, 65]
	for s in (SA[-1,0,0], SA[1,0,0])
		tris = T.triangulate_convex_face(p; direction = s)
		@test length(tris) == 5
		@test Set(Iterators.flatten(tris)) == Set(1:6)
		@test all(s[1] * cross(p[j] - p[i], p[k] - p[i])[1] > 0 for (i, j, k) in tris)
		@test T.triangulate_convex_face(p; direction = s, label = labels) ==
			[ntuple(k -> labels[t[k]], 3) for t in tris]
	end
	@test isempty(T.triangulate_convex_face([SA[0, 0, 0], SA[1, 1, 1], SA[2, 2, 2]]))
	@test_throws V.PredicateError T.triangulate_convex_face([(Inf, 0, 0)])

	# Non-convex L-shaped 3D face triangulation
	l_face = [SA[0., 0., 5.], SA[2., 0., 5.], SA[2., 1., 5.],
		SA[1., 1., 5.], SA[1., 2., 5.], SA[0., 2., 5.]]
	for fn in (T.triangulate_face_axis, T.triangulate_face_orth)
		ftris = fn(l_face)
		@test length(ftris) == 4
		@test all(cross(l_face[j] - l_face[i], l_face[k] - l_face[i])[3] > 0 for (i, j, k) in ftris)
	end
end
@testset "check_loop, point_in_loop & interior_point" begin
	T = Triangulation
	sq = [SA[0.0, 0.0], SA[2.0, 0.0], SA[2.0, 2.0], SA[0.0, 2.0]]
	@test isnothing(T.check_loop(sq))

	# Degeneracies, cusps, and self-intersections (small & large > 16)
	@test_throws ArgumentError T.check_loop([SA[0.0, 0.0], SA[1.0, 0.0]])
	@test_throws ArgumentError T.check_loop([SA[0.0, 0.0], SA[1.0, 0.0], SA[2.0, 0.0]])
	@test_throws ArgumentError T.check_loop([SA[0.0, 0.0], SA[0.0, 0.0], SA[1.0, 1.0]])
	@test_throws ArgumentError T.check_loop([SA[0.0, 0.0], SA[2.0, 0.0], SA[1.0, 0.0], SA[0.0, 1.0]])
	@test_throws ArgumentError T.check_loop([SA[0.0, 0.0], SA[2.0, 2.0], SA[0.0, 2.0], SA[2.0, 0.0]])

	# Large self-intersecting loop (> 16 vertices -> BoxTree branch)
	n = 20
	circle = [SA[cos(2π * i / n), sin(2π * i / n)] for i in 1:n]
	@test isnothing(T.check_loop(circle))
	crossed = copy(circle)
	crossed[1], crossed[10] = crossed[10], crossed[1]
	@test_throws ArgumentError T.check_loop(crossed)

	# point_in_loop
	@test T.point_in_loop(SA[1.0, 1.0], sq) == 1
	@test T.point_in_loop(SA[1.0, 0.0], sq) == 0
	@test T.point_in_loop(SA[3.0, 1.0], sq) == -1

	# interior_point on concave U-shaped loop (both CCW and CW)
	u_loop = [SA[0.0, 0.0], SA[3.0, 0.0], SA[3.0, 3.0], SA[2.0, 3.0],
	          SA[2.0, 1.0], SA[1.0, 1.0], SA[1.0, 3.0], SA[0.0, 3.0]]
	@test T.point_in_loop(T.interior_point(u_loop), u_loop) == 1
	@test T.point_in_loop(T.interior_point(reverse(u_loop)), u_loop) == 1
end
@testset "triangulate & triangulate_loop with holes" begin
	T = Triangulation
	outer = [SA[0.0, 0.0], SA[4.0, 0.0], SA[4.0, 4.0], SA[0.0, 4.0]]
	hole = [SA[1.0, 1.0], SA[1.0, 3.0], SA[3.0, 3.0], SA[3.0, 1.0]]

	buf = NTuple{3, Int32}[]
	tris = T.triangulate_loop(outer, nothing, (hole,); appendto = buf)
	@test tris === buf
	@test length(tris) == 8
	@test all(BasicGeometry.orient2(vcat(outer, hole)[a], vcat(outer, hole)[b], vcat(outer, hole)[c]) > 0 for (a, b, c) in tris)

	rev_tris = T.triangulate_loop(outer; reverse = true)
	@test all(BasicGeometry.orient2(outer[a], outer[b], outer[c]) < 0 for (a, b, c) in rev_tris)
end
@testset "3D face triangulation (fast, orth & convex)" begin
	T = Triangulation
	p = [SA[8., 1., 2.], SA[8., 3., 2.], SA[8., 3., 4.],
		SA[8., 1., 4.], SA[8., 2., 3.], SA[8., 2., 2.]]
	labels = Int32[12, 21, 33, 41, 52, 65]
	for s in (SA[-1,0,0], SA[1,0,0])
		tris = T.triangulate_convex_face(p; direction = s)
		@test length(tris) == 5
		@test Set(Iterators.flatten(tris)) == Set(1:6)
		@test all(s[1] * cross(p[j] - p[i], p[k] - p[i])[1] > 0 for (i, j, k) in tris)
		@test T.triangulate_convex_face(p; direction = s, label = labels) ==
			[ntuple(k -> labels[t[k]], 3) for t in tris]
	end
	@test isempty(T.triangulate_convex_face([SA[0, 0, 0], SA[1, 1, 1], SA[2, 2, 2]]))
	@test_throws BasicGeometry.Verification.PredicateError T.triangulate_convex_face([(Inf, 0, 0)])

	# Non-convex L-shaped 3D face (fast vs orth)
	l_face = [SA[0., 0., 5.], SA[2., 0., 5.], SA[2., 1., 5.],
		SA[1., 1., 5.], SA[1., 2., 5.], SA[0., 2., 5.]]
	for fn in (T.triangulate_face_axis, T.triangulate_face_orth)
		ftris = fn(l_face)
		@test length(ftris) == 4
		@test all(cross(l_face[j] - l_face[i], l_face[k] - l_face[i])[3] > 0 for (i, j, k) in ftris)
	end
end
