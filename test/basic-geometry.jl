using Test, LinearAlgebra, StaticArrays

isdefined(@__MODULE__, :BasicGeometry) || include("../src/BasicGeometry.jl")
@testset "hull index widths and determinant arithmetic" begin
	G = BasicGeometry
	p = [SA[-0., 0.], SA[1., 0.], SA[0., 1.], SA[0., 0.]]
	for T in (Int32, UInt32, Int64)
		h = G.convex_hull_list(p, T)
		@test h isa Vector{T} && h == [1, 2, 3]
	end
	@test_throws InexactError G.convex_hull_list(fill(first(p), 256), UInt8)
	@test_throws DimensionMismatch G.convex_hull_list([(1, 2, 3)])
	k = Int64(1) << 54
	@test G.orient2((k, k), (k+1, k), (k, k+1)) > 0
	@test G.orient2((0., 0.), (1., 1.), (1., nextfloat(1.))) == eps()
	@test G.orient2((0., 0.), (4., 1.), (0., 5.)) == 20.0
	for x in (-1e-200, 1e-200)
		@test G.orient2((0., 0.), (x, 0.), (0., 1e-200)) ==
			copysign(nextfloat(0.), x)
	end
	@test G.det2(Float64, SA[0, 0], SA[50000, 0], SA[0, 50000]) == 2.5e9

	@test G.line_intersection(SA[0.,0.], SA[1.,0.],
		SA[2.,1.], SA[2.,2.]) == SA[2.,0.]
	@test_throws ArgumentError G.line_intersection(SA[0.,0.], SA[1.,0.],
		SA[0.,1.], SA[1.,1.])
end

@testset "unordered convex face retains projected sites" begin
	G = BasicGeometry
	p = [SA[8., 1., 2.], SA[8., 3., 2.], SA[8., 3., 4.],
		SA[8., 1., 4.], SA[8., 2., 3.], SA[8., 2., 2.]]
	@test abs(first(G.plane_normal(p))) ≈ 1
	labels = Int32[12, 21, 33, 41, 52, 65]
	for s in (-1, 1)
		tris = G.triangulate_face(p; direction=(s, 0, 0))
		@test length(tris) == 5
		@test Set(Iterators.flatten(tris)) == Set(1:6)
		@test all(s*cross(p[j]-p[i], p[k]-p[i])[1] > 0 for (i,j,k) in tris)
		@test G.triangulate_face(p; direction=(s, 0, 0), map=labels) ==
			[ntuple(k -> labels[t[k]], 3) for t in tris]
	end
	@test isempty(G.triangulate_face([SA[0,0,0], SA[1,1,1], SA[2,2,2]]))
	@test_throws ArgumentError G.triangulate_face([(Inf, 0, 0)])
end
