using Test, StaticArrays, LinearAlgebra

@testset "Face triangulation through the geometry entry points" begin
	# An L-shaped face in a translated, tilted plane, with nonlocal vertex IDs.
	loop = [SA[0.,0.], SA[3.,0.], SA[3.,1.], SA[1.,1.], SA[1.,3.], SA[0.,3.]]
	points = vcat([SA[0.,0.,0.]], [SA[10+x,20+y,30+x+y] for (x,y) in loop])
	ids = collect(2:7)
	for ring in (ids, reverse(ids))
		mesh = G.surface(points, [ring])
		faces = G.faces(mesh)
		@test length(faces) == 4
		@test Set(Iterators.flatten(faces)) == Set(ids)
		signed = [cross(points[b]-points[a],points[c]-points[a])[3]/2 for (a,b,c) in faces]
		@test (ring == ids ? sum(signed) : -sum(signed)) ≈ 5
		@test all(x -> ring == ids ? x > 0 : x < 0, signed)
	end
	@test_throws ArgumentError G.surface(points, [[2,3,7,4]])
	@test_throws ArgumentError G.surface(points, [[2,3,2,7]])

	# Convex hull facets are unordered, and the cube has no triangular facets.
	cube = [SA[x,y,z] for x in (0.,1.) for y in (0.,1.) for z in (0.,1.)]
	h = G.ConvexHull.convex_hull(cube)
	@test length(h.faces) == 12
	@test all(dot(cross(h.points[b]-h.points[a],h.points[c]-h.points[a]),
		h.points[a]-SA[.5,.5,.5]) > 0 for (a,b,c) in h.faces)

	# An extruded Voronoi cell supplies its XY boundary and caller-owned labels.
	xy = [SA[x,y,x+2y] for (x,y) in loop]
	labels = Int32[12,15,28,30,44,48]
	tris = collect(G.Voronoi.triangulate_loop(xy,labels))
	@test length(tris) == 4
	@test Set(Iterators.flatten(tris)) == Set(labels)
	wide = Int64(typemax(Int32)) .+ labels
	@test Set(Iterators.flatten(G.Voronoi.triangulate_loop(xy,wide))) == Set(wide)
	coords = Dict(zip(labels,loop))
	@test sum((cross(coords[b]-coords[a],coords[c]-coords[a])/2 for (a,b,c) in tris);init=0.) ≈ 5
end

@testset "Polygon holes, islands and source indices" begin
	s = G.Shapes
	square(x,y,h) = [SA[x,y], SA[x+h,y], SA[x+h,y+h], SA[x,y+h]]
	outer, hole, island, separate = square(0.,0.,8.), square(1.,1.,4.),
		square(2.,2.,1.), square(10.,0.,2.)
	p = s.PolygonXor([hole,separate,island,outer])
	@test s.identify_polygons(p) == [-3,1,2,3]
	tri = s.triangulate(p)
	v = s.vertices(p)
	@test sum(cross(v[b]-v[a],v[c]-v[a])/2 for (a,b,c) in tri) ≈ 53
	@test Set(Iterators.flatten(tri)) == Set(eachindex(v))
	@test isempty(s.triangulate(s.PolygonXor{Float64}(Vector{SVector{2,Float64}}[])))
	@test s.point_in_polygon(SA[0.,0.],outer) === :on
	@test s.point_in_polygon(SA[1.,1.],outer) === :inside
	@test s.point_in_polygon(SA[9.,0.],outer) === :outside
	# The second point lies on the supporting line of a distant edge.
	concave = [SA[0.,0.], SA[1.,0.], SA[1.,1.], SA[2.,1.],
		SA[2.,0.], SA[3.,0.], SA[3.,3.], SA[0.,3.]]
	@test s.point_in_polygon(s.interior_point(concave),concave) === :inside
	@test s.point_in_polygon(concave) == s.interior_point(concave)
end
