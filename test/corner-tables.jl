using Test, StaticArrays
isdefined(Main, :CornerTables) || include(joinpath(@__DIR__, "..", "src", "CornerTables.jl"))
const CT = CornerTables

"""Helper verifying global topological invariants of a `CornerTable`."""
function check_invariants(t::CT.CornerTable{J}) where{J}
	nv, nc, nf, nk = CT.nvertices(t), CT.ncorners(t), CT.nfaces(t), CT.nfans(t)
	@test nc == 3 * nf
	@test length(t.anyfan) == nv
	@test length(t.opposite) == nc
	@test length(t.fan) == nc
	@test length(t.nextfan) == nk
	@test length(t.firstcorner) == nk
	@test length(t.vertex) == nk
	@test length(t.attr) == nf
	for a in t.attr
		@test 1 <= Integer(a) <= length(t.attributes)
	end

	# 1. Every corner belongs to a valid fan `1:nk`, and `opposite` symmetry holds
	for c_raw in one(J):nc
		c = CT.Corner(c_raw)
		k = CT.fan(t, c)
		@test one(J) <= Integer(k) <= nk
		op = CT.opposite(t, c)
		if CT.issimple(op)
			@test CT.opposite(t, op) == c
		elseif CT.ismultiple(op)
			# Walking negative cycle must return to `c` in >= 3 steps
			cur = -op
			steps = 1
			while cur != c
				@test steps <= nf
				nxt = CT.opposite(t, cur)
				@test CT.ismultiple(nxt)
				cur = -nxt
				steps += 1
			end
			@test steps >= 3
		end
	end

	# 2. Every fan's star matches `fan[c] == k` and `vertex[k]` is consistent
	visited_corners = falses(nc)
	visited_fans = falses(nk)
	for v_raw in one(J):nv
		v = CT.Vertex(v_raw)
		for k in CT.fans(t, v)
			ki = Integer(k)
			@test !visited_fans[ki]
			visited_fans[ki] = true
			@test CT.vertex(t, k) == v
			fc = CT.firstcorner(t, k)
			@test CT.issimple(CT.opposite(t, CT.prev(abs(fc)))) == (Integer(fc) > 0)
			for c in CT.star(t, k)
				ci = Integer(c)
				@test !visited_corners[ci]
				visited_corners[ci] = true
				@test CT.fan(t, c) == k
			end
		end
	end
	@test all(visited_corners)
	@test all(visited_fans)
end

@inline face_attrs(t::CT.CornerTable) =
	[t.attributes[Integer(a)] for a in t.attr]

@testset "CornerTable construction (:vertex vs :edge) & cat" begin
	# 1. Closed manifold mesh: regular tetrahedron (single shared attribute)
	pts_tet = [
		SA[0., 0., 0.],
		SA[1., 0., 0.],
		SA[0., 1., 0.],
		SA[0., 0., 1.],
	]
	faces_tet = [(1, 3, 2), (1, 2, 4), (2, 3, 4), (3, 1, 4)]

	t_tet = nothing
	for method in (:vertex, :edge)
		t = @inferred CT.CornerTable(pts_tet, faces_tet, :tet; method)
		t_tet = t
		check_invariants(t)
		@test CT.nvertices(t) == 4
		@test CT.nfaces(t) == 4
		@test CT.nfans(t) == 4
		@test t.attributes == [:tet]
		@test face_attrs(t) == fill(:tet, 4)
	end

	# 2. Mesh with boundary: two triangles sharing 1 interior edge (indirect attrs)
	faces_quad = [(1, 2, 3), (1, 3, 4)]
	t_quad = nothing
	for method in (:vertex, :edge)
		t = CT.CornerTable(pts_tet, faces_quad, [1, 2], [:tri1, :tri2]; method)
		t_quad = t
		check_invariants(t)
		@test CT.nfaces(t) == 2
		@test CT.nfans(t) == 4
		@test face_attrs(t) == [:tri1, :tri2]
		@test CT.opposite(t, CT.Corner{Int32}(2)) == CT.Corner{Int32}(6)
		@test CT.opposite(t, CT.Corner{Int32}(6)) == CT.Corner{Int32}(2)
		for raw_c in (1, 3, 4, 5)
			@test iszero(CT.opposite(t, CT.Corner{Int32}(raw_c)))
		end
	end

	# 3. Non-manifold 3-way seam + pinch vertex
	pts_nm = [
		SA[0., 0., 0.],
		SA[1., 0., 0.],
		SA[0., 1., 0.],
		SA[0., 0., 1.],
		SA[0., -1., 0.],
	]
	faces_nm = [(1, 2, 3), (1, 2, 4), (1, 2, 5)]
	for method in (:vertex, :edge)
		t = CT.CornerTable(pts_nm, faces_nm, :seam; method)
		check_invariants(t)
		@test CT.nfaces(t) == 3
		@test length(collect(CT.fans(t, CT.Vertex{Int32}(1)))) == 3
	end

	# 4. Disjoint concatenation (`cat`) with ConsecutiveRanges provenance
	t_cat, attr_ranges = @inferred cat(t_tet, t_quad)
	check_invariants(t_cat)
	@test CT.nvertices(t_cat) == 8
	@test CT.nfaces(t_cat) == 6
	@test CT.nfans(t_cat) == 8
	@test t_cat.attributes == [:tet, :tri1, :tri2]
	@test attr_ranges == [1:1, 2:3]
	@test [CT.which_contains(attr_ranges, a) for a in t_cat.attr] ==
		Int32[1, 1, 1, 1, 2, 2]
end

@testset "unlink_corner! and move_face!" begin
	pts = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[0., 1., 0.],
		SA[0., 0., 1.], SA[0., -1., 0.], SA[1., 1., 0.],
	]
	faces = [(1, 2, 3), (1, 2, 4), (1, 2, 5), (2, 6, 3)]
	t = CT.CornerTable(pts, faces, 1:4, [10, 20, 30, 40])

	for raw_c in Int32(1):Int32(3)
		CT.unlink_corner!(t, CT.Corner(raw_c))
	end
	@test CT.isboundary(CT.opposite(t, CT.Corner(Int32(11))))
	@test CT.opposite(t, CT.Corner(Int32(6))) == CT.Corner(Int32(9))
	@test CT.opposite(t, CT.Corner(Int32(9))) == CT.Corner(Int32(6))

	CT.move_face!(t, CT.Face(Int32(4)) => CT.Face(Int32(1)))
	CT.shrink_nfaces!(t, 3)
	@test face_attrs(t) == [40, 20, 30]
	@test Integer.(CT.apex.(Ref(t), CT.Corner.(Int32.(1:3)))) == [2, 6, 3]
end

@testset "replace_faces!" begin
	# 1. Closed octahedron (6 vertices, 8 faces): subdivide face 1 around new vertex 7
	pts_oct = [
		SA[1., 0., 0.], SA[-1., 0., 0.],
		SA[0., 1., 0.], SA[0., -1., 0.],
		SA[0., 0., 1.], SA[0., 0., -1.],
		SA[0.3, 0.3, 0.3], # vertex 7 (isolated initially)
	]
	faces_oct = [
		(1, 3, 5), (3, 2, 5), (2, 4, 5), (4, 1, 5),
		(3, 1, 6), (2, 3, 6), (4, 2, 6), (1, 4, 6),
	]
	t = CT.CornerTable(pts_oct, faces_oct, 1:8, collect(1:8))
	check_invariants(t)

	# Split f1 = (1, 3, 5) into 3 triangles around vertex 7 (duplicate Face(1) in del_faces!)
	CT.replace_faces!(t, [CT.Face(Int32(1)), CT.Face(Int32(1))],
		[(1, 3, 7), (3, 5, 7), (5, 1, 7)], CT.Attr{Int32}.([1, 1, 1]))
	check_invariants(t)
	@test CT.nfaces(t) == 10
	@test CT.nfans(t) == 7
	@test sort(face_attrs(t)) == [1, 1, 1, 2, 3, 4, 5, 6, 7, 8]
	k7 = CT.anyfan(t, CT.Vertex(Int32(7)))
	@test length(collect(CT.star(t, k7))) == 3

	# 2. Boundary & multi-face replacement: replace 2 adjacent faces on a grid with 4 faces
	pts_grid = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[2., 0., 0.],
		SA[0., 1., 0.], SA[1., 1., 0.], SA[2., 1., 0.],
		SA[1., 0.5, 0.], # midpoint of shared edge (2, 5)
	]
	faces_grid = [(1, 2, 5), (1, 5, 4), (2, 3, 6), (2, 6, 5)]
	t_grid = CT.CornerTable(pts_grid, faces_grid, 1:4, [10, 20, 30, 40])
	# Replace f1=(1,2,5) and f4=(2,6,5) across edge (2,5) by 4 subtriangles around vertex 7
	CT.replace_faces!(t_grid, [CT.Face(Int32(1)), CT.Face(Int32(4))],
		[(1, 2, 7), (1, 7, 5), (2, 6, 7), (6, 5, 7)], 1)
	check_invariants(t_grid)
	@test CT.nfaces(t_grid) == 6
	@test CT.nfans(t_grid) == 7
	@test sort(face_attrs(t_grid)) == [1, 1, 1, 1, 20, 30]

	# 3. Non-manifold 3-way edge: replace one sheet and verify 3-way cycle stays valid
	pts_nm = [
		SA[0., 0., 0.], SA[1., 0., 0.],
		SA[0., 1., 0.], SA[0., 0., 1.], SA[0., -1., 0.],
		SA[0.5, 0.5, 0.],
	]
	t_nm = CT.CornerTable(pts_nm, [(1, 2, 3), (1, 2, 4), (1, 2, 5)], 1)
	CT.replace_faces!(t_nm, [CT.Face(Int32(1))], [(1, 6, 3), (6, 2, 3)],
		[CT.Attr(Int32(1)), CT.Attr(Int32(1))])
	check_invariants(t_nm)
	@test CT.nfaces(t_nm) == 4
end

@testset "merge_vertices!" begin
	# 1. No-op merges (empty or diagonal pairs)
	pts_quad = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[1., 1., 0.], SA[0., 1., 0.],
	]
	t_noop = CT.CornerTable(pts_quad, [(1, 2, 3), (1, 3, 4)], [1, 2], [10, 20])
	@test CT.merge_vertices!(t_noop, Tuple{Int,Int}[]) === nothing
	@test CT.merge_vertices!(t_noop, [(2, 2), (4, 4)]) === nothing
	check_invariants(t_noop)

	# 2. Welding two disjoint triangles along a shared edge (1, 3) <-> (4, 5)
	t1 = CT.CornerTable([SA[0., 0., 0.], SA[1., 0., 0.], SA[0., 1., 0.]], [(1, 2, 3)], 1)
	t2 = CT.CornerTable([SA[0., 0., 0.], SA[0., 1., 0.], SA[-1., 0., 0.]], [(1, 2, 3)], 2)
	t_weld, _ = cat(t1, t2) # vertices: 1..3 from t1, 4..6 from t2
	res_weld = CT.merge_vertices!(t_weld, [(1, 4), (3, 5)])
	check_invariants(t_weld)
	@test CT.nvertices(t_weld) == 4
	@test CT.nfaces(t_weld) == 2
	@test CT.nfans(t_weld) == 4
	names_w, target_w = res_weld
	@test Integer.(names_w) == [1, 3, 4, 5]
	@test Integer.(target_w) == [1, 3, 1, 3]
	# Interior edge between the two welded faces is now simple (not boundary)
	@test any(CT.issimple, t_weld.opposite)

	# 3. Pinch vertex creation: merge opposite vertices 2 and 4 of two triangles
	#    (1, 2, 3) and (4, 5, 6) -> vertex 2 gets two separate fans!
	pts_pinch = [
		SA[-1., 0., 0.], SA[0., 0., 0.], SA[0., 1., 0.],
		SA[0., 0., 0.], SA[1., 0., 0.], SA[0., -1., 0.],
	]
	t_pinch = CT.CornerTable(pts_pinch, [(1, 2, 3), (4, 5, 6)], [1, 2], [100, 200])
	res_pinch = CT.merge_vertices!(t_pinch, [(4, 2)])
	check_invariants(t_pinch)
	@test CT.nvertices(t_pinch) == 5
	@test CT.nfaces(t_pinch) == 2
	@test CT.nfans(t_pinch) == 6
	@test length(collect(CT.fans(t_pinch, CT.Vertex(Int32(2))))) == 2
	@test sort(face_attrs(t_pinch)) == [100, 200]

	# 4. Edge collapse + tail-vertex relocation:
	#    Strip of 4 triangles on 6 vertices; merge edge (1, 2) -> collapses f1=(1,2,3),
	#    deletes vertex 2, and shifts tail vertex 6 into slot 2!
	pts_strip = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[0.5, 1., 0.],
		SA[1.5, 1., 0.], SA[2., 0., 0.], SA[2.5, 1., 0.],
	]
	faces_strip = [(1, 2, 3), (2, 4, 3), (2, 5, 4), (5, 6, 4)]
	t_strip = CT.CornerTable(copy(pts_strip), faces_strip, 1:4, [10, 20, 30, 40])
	res_strip = CT.merge_vertices!(t_strip, [(2, 1)])
	check_invariants(t_strip)
	@test CT.nvertices(t_strip) == 5
	@test CT.nfaces(t_strip) == 3
	@test sort(face_attrs(t_strip)) == [20, 30, 40] # face 1 collapsed & dropped
	names_s, target_s = res_strip
	@test Integer.(names_s) == [1, 2]
	@test Integer.(target_s) == [1, 1]
	# Former vertex 6 (site [2.5, 1.0, 0.0]) now lives at vertex 2
	@test CT.site(t_strip, CT.Vertex(Int32(2))) == SA[2.5, 1., 0.]

	# 5. Single shared attribute merge
	t_shared = CT.CornerTable(copy(pts_strip), faces_strip, 7)
	CT.merge_vertices!(t_shared, [(1, 2), (5, 6)])
	check_invariants(t_shared)
	@test CT.nvertices(t_shared) == 4
	@test CT.nfaces(t_shared) == 2
	@test face_attrs(t_shared) == [7, 7]
end
