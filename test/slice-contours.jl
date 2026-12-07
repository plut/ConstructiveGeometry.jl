using Test, StaticArrays, LinearAlgebra

@testset "Contours of a plane slice" begin
	# Different mesh edges can have the same Float64 intersection with the plane.
	p = [SA[0.,0.], SA[1.,0.], SA[1.,0.], SA[1.,1.], SA[0.,1.], SA[0.,0.]]
	segments = [(1,2), (2,3), (3,4), (4,5), (5,6), (1,6)]
	@test G.Shapes.paths(G.Shapes.glue_segments(p,segments)) == [p[[1,2,4,5]]]

	shape = G.fullmesh(G.slice() * setdiff(G.sphere(20), G.sphere(18))).main.poly
	loops = G.Shapes.paths(shape)
	@test length(loops) == 2
	@test all(p -> all(i -> p[i] != p[mod1(i+1,length(p))],eachindex(p)), loops)
	v = G.Shapes.vertices(shape)
	faces = G.Shapes.triangulate(shape)
	area = sum(abs(cross(v[b]-v[a],v[c]-v[a])) for (a,b,c) in faces)/2
	@test area ≈ π*(20^2-18^2) rtol=0.02
end
