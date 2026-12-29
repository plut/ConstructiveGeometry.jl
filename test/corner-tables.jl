using Test, StaticArrays
isdefined(Main, :CornerTables) || include(joinpath(@__DIR__, "..", "src", "CornerTables.jl"))
const CT = CornerTables

@testset "CornerTable construction (:vertex vs :edge) & cat" begin
	# 1. Closed manifold mesh: regular tetrahedron (4 vertices, 4 faces, 4 closed fans)
	pts_tet = [
		SA[0., 0., 0.],
		SA[1., 0., 0.],
		SA[0., 1., 0.],
		SA[0., 0., 1.],
	]
	faces_tet = [(1, 3, 2), (1, 2, 4), (2, 3, 4), (3, 1, 4)]

	t_tet = nothing
	for method in (:vertex, :edge)
		t = @inferred CT.CornerTable(pts_tet, faces_tet; method)
		t_tet = t
		@test CT.nvertices(t) == 4
		@test CT.nfaces(t) == 4
		@test CT.ncorners(t) == 12
		@test CT.nfans(t) == 4
		@test t.attr isa CT.NothingVector

		for c in map(CT.Corner{Int32}, 1:12)
			op = CT.opposite(t, c)
			@test CT.issimple(op)
			@test CT.opposite(t, op) == c
		end
		for k in map(CT.Fan{Int32}, 1:4)
			fc = CT.firstcorner(t, k)
			@test Integer(fc) > 0 # closed fan
			@test length(collect(CT.star(t, fc))) == 3
			@test CT.nextfan(t, k) == k
		end
	end

	# 2. Mesh with boundary: two triangles sharing 1 interior edge (4 vertices, 2 faces, 4 open fans)
	faces_quad = [(1, 2, 3), (1, 3, 4)]
	t_quad = nothing
	for method in (:vertex, :edge)
		t = CT.CornerTable(pts_tet, faces_quad; method)
		t_quad = t
		@test CT.nfaces(t) == 2
		@test CT.nfans(t) == 4
		@test CT.opposite(t, CT.Corner{Int32}(2)) == CT.Corner{Int32}(6)
		@test CT.opposite(t, CT.Corner{Int32}(6)) == CT.Corner{Int32}(2)
		for raw_c in (1, 3, 4, 5)
			@test iszero(CT.opposite(t, CT.Corner{Int32}(raw_c)))
		end
		for k in map(CT.Fan{Int32}, 1:4)
			@test Integer(CT.firstcorner(t, k)) < 0 # open fan
		end
		k1 = CT.anyfan(t, CT.Vertex{Int32}(1))
		@test length(collect(CT.star(t, abs(CT.firstcorner(t, k1))))) == 2
	end

	# 3. Non-manifold 3-way seam + pinch vertex (5 vertices, 3 faces sharing edge (1, 2))
	pts_nm = [
		SA[0., 0., 0.],
		SA[1., 0., 0.],
		SA[0., 1., 0.],
		SA[0., 0., 1.],
		SA[0., -1., 0.],
	]
	faces_nm = [(1, 2, 3), (1, 2, 4), (1, 2, 5)]
	for method in (:vertex, :edge)
		t = CT.CornerTable(pts_nm, faces_nm; method)
		@test CT.nfaces(t) == 3
		c3, c6, c9 = CT.Corner{Int32}(3), CT.Corner{Int32}(6), CT.Corner{Int32}(9)
		@test all(CT.ismultiple(CT.opposite(t, c)) for c in (c3, c6, c9))
		cycle = [c3, -CT.opposite(t, c3), -CT.opposite(t, -CT.opposite(t, c3))]
		@test sort(Integer.(cycle)) == [3, 6, 9]
		@test -CT.opposite(t, cycle[3]) == c3
		k_start = CT.anyfan(t, CT.Vertex{Int32}(1))
		k2 = CT.nextfan(t, k_start)
		k3 = CT.nextfan(t, k2)
		@test k2 != k_start && k3 != k_start && k3 != k2
		@test CT.nextfan(t, k3) == k_start
	end

	# 4. Disjoint concatenation (`cat`) with provenance tracking
	t_cat = @inferred cat(t_tet, t_quad)
	@test CT.nvertices(t_cat) == 8
	@test CT.nfaces(t_cat) == 6
	@test CT.ncorners(t_cat) == 18
	@test CT.nfans(t_cat) == 8
	@test CT.source.(t_cat.attr) == Int32[1, 1, 1, 1, 2, 2]
	@test CT.sourceface.(t_cat.attr) == Int32[1, 2, 3, 4, 1, 2]
	# Verify shifted open fans & opposites in second mesh (corners 13..18, fans 5..8, vertices 5..8)
	@test CT.opposite(t_cat, CT.Corner{Int32}(14)) == CT.Corner{Int32}(18)
	@test CT.opposite(t_cat, CT.Corner{Int32}(18)) == CT.Corner{Int32}(14)
	for k in map(CT.Fan{Int32}, 5:8)
		@test Integer(CT.firstcorner(t_cat, k)) < -12
		@test Integer(CT.vertex(t_cat, k)) ∈ 5:8
	end
	k5 = CT.anyfan(t_cat, CT.Vertex{Int32}(5))
	@test length(collect(CT.star(t_cat, abs(CT.firstcorner(t_cat, k5))))) == 2
end
@testset "merge_vertices! (sewing, pinch vertex, and face collapse)" begin
	pts = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[0., 1., 0.],
		SA[1., 0., 0.], SA[0., 1., 0.], SA[1., 1., 0.],
	]
	# 1. Two disjoint triangles sewn along shared diagonal (2, 3) == (4, 5)
	t1 = CT.CornerTable(pts[1:3], [(1, 2, 3)])
	t2 = CT.CornerTable(pts[4:6], [(2, 1, 3)]) # vertices (4, 5, 6) in cat -> edge (5, 4) opposite (2, 3)
	t_cat = cat(t1, t2)

	# No-op merge returns `(t_cat, nothing)`
	t_same, vmap_none = CT.merge_vertices!(t_cat, Tuple{Int,Int}[])
	@test t_same === t_cat
	@test isnothing(vmap_none)

	# Merge (2, 4) and (3, 5): 6 vertices -> 4 vertices, 2 faces sewn into a manifold quad
	t_sewn, vmap = CT.merge_vertices!(t_cat, [(2, 4), (3, 5)])
	@test vmap == Int32[1, 2, 3, 2, 3, 4]
	@test CT.nvertices(t_sewn) == 4
	@test CT.nfaces(t_sewn) == 2
	@test CT.nfans(t_sewn) == 4
	@test t_sewn.site == [SA[0., 0., 0.], SA[1., 0., 0.], SA[0., 1., 0.], SA[1., 1., 0.]]
	@test CT.source.(t_sewn.attr) == Int32[1, 2]
	# Interior diagonal corners (c1 opposite (2,3) in f1, c6 opposite (3,2) in f2) are now simple twins!
	@test CT.opposite(t_sewn, CT.Corner{Int32}(1)) == CT.Corner{Int32}(6)
	@test CT.opposite(t_sewn, CT.Corner{Int32}(6)) == CT.Corner{Int32}(1)

	# 2. Pinch vertex: two triangles sharing only 1 vertex (1 == 4) -> 1 vertex with 2 open fans
	t_pinch, vmap_p = CT.merge_vertices!(cat(t1, t2), [(1, 4)])
	@test vmap_p == Int32[1, 2, 3, 1, 4, 5]
	@test CT.nvertices(t_pinch) == 5
	@test CT.nfans(t_pinch) == 6
	k_a = CT.anyfan(t_pinch, CT.Vertex{Int32}(1))
	k_b = CT.nextfan(t_pinch, k_a)
	@test k_a != k_b
	@test CT.nextfan(t_pinch, k_b) == k_a

	# 3. Degenerate face collapse: merging two vertices of a face drops that face & updates attr
	t_col, vmap_c = CT.merge_vertices!(cat(t1, t2), [(1, 2)])
	@test vmap_c == Int32[1, 1, 2, 3, 4, 5]
	@test CT.nvertices(t_col) == 5
	@test CT.nfaces(t_col) == 1
	@test CT.source.(t_col.attr) == Int32[2]
	@test CT.sourceface.(t_col.attr) == Int32[1]
end
@testset "replace_faces! & FaceSource32" begin
	pts = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[0., 1., 0.],
		SA[1., 1., 0.], SA[0.25, 0.25, 0.],
	]
	# Start with 2 triangles forming a quad, tagged via `cat` with FaceSource32
	t1 = CT.CornerTable(pts[1:3], [(1, 2, 3)])
	t2 = CT.CornerTable([pts[2], pts[4], pts[3]], [(1, 2, 3)])
	t_cat = cat(t1, t2)
	t, _ = CT.merge_vertices!(t_cat, [(2, 4), (3, 6)]) # 4 vertices, 2 faces (f1, f2)
	@test t.attr == [CT.facesource(Int32(1), Int32(1)), CT.facesource(Int32(2), Int32(1))]

	# Append interior vertex 5 and split face 1 into 3 subtriangles
	push!(t.site, pts[5]); push!(t.anyfan, CT.Fan(Int32(0)))
	subfaces = [(1, 2, 5), (2, 3, 5), (3, 1, 5)]
	subattrs = fill(t.attr[1], 3)
	t_split = CT.replace_faces!(t, [CT.Face(Int32(1)), CT.Face(Int32(1))], subfaces, subattrs)

	@test CT.nvertices(t_split) == 5
	@test CT.nfaces(t_split) == 4 # 1 kept (old f2) + 3 new
	@test CT.nfans(t_split) == 5
	@test t_split.attr == [
		CT.facesource(Int32(2), Int32(1)),
		CT.facesource(Int32(1), Int32(1)),
		CT.facesource(Int32(1), Int32(1)),
		CT.facesource(Int32(1), Int32(1)),
	]
	# Interior vertex 5 has a closed star of 3 faces
	k5 = CT.anyfan(t_split, CT.Vertex(Int32(5)))
	fc5 = CT.firstcorner(t_split, k5)
	@test Integer(fc5) > 0
	@test length(collect(CT.star(t_split, fc5))) == 3
end
@testset "unlink_corner! and move_face!" begin
	# 3 triangles sharing edge (1, 2) (multiple edge of degree 3) + 1 simple edge (2, 3)
	pts = [
		SA[0., 0., 0.],
		SA[1., 0., 0.],
		SA[0., 1., 0.],
		SA[0., 0., 1.],
		SA[0., -1., 0.],
		SA[1., 1., 0.],
	]
	faces = [
		(1, 2, 3), # f1: corners 1, 2, 3 (c3 opposite (1,2))
		(1, 2, 4), # f2: corners 4, 5, 6 (c6 opposite (1,2))
		(1, 2, 5), # f3: corners 7, 8, 9 (c9 opposite (1,2))
		(2, 6, 3), # f4: corners 10, 11, 12 (c11 opposite (3,2) == c1 in f1)
	]
	attrs = [10, 20, 30, 40]
	t = CT.CornerTable(pts, faces, attrs)

	# 1. Unlink f1's corners (c1, c2, c3):
	#    - simple edge c1 <-> c11 becomes boundary on c11
	#    - 3-way multiple edge (c3, c6, c9) collapses to simple edge c6 <-> c9
	for s in Int32(1):Int32(3)
		CT.unlink_corner!(t, CT.Corner(CT.Face(Int32(1)), CT.Side(s)))
	end
	@test CT.isboundary(CT.opposite(t, CT.Corner(Int32(11))))
	@test CT.opposite(t, CT.Corner(Int32(6))) == CT.Corner(Int32(9))
	@test CT.opposite(t, CT.Corner(Int32(9))) == CT.Corner(Int32(6))

	# 2. Move f4 into f1's slot, then truncate faces to 3
	CT.move_face!(t, CT.Face(Int32(4)) => CT.Face(Int32(1)))
	CT.nfaces!(t, 3)
	resize!(t.attr, 3)
	@test t.attr == [40, 20, 30]
	# Verify relocated corners 1..3 of f1 (= old f4) have valid fans & vertices (2, 6, 3)
	@test Integer.(CT.apex.(Ref(t), CT.Corner.(Int32.(1:3)))) == [2, 6, 3]
	# Verify simple edge c6 <-> c9 in f2/f3 survived intact
	@test CT.opposite(t, CT.Corner(Int32(6))) == CT.Corner(Int32(9))
	@test CT.opposite(t, CT.Corner(Int32(9))) == CT.Corner(Int32(6))
end
