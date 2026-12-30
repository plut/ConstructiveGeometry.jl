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

@testset "CornerTable construction (:vertex vs :edge) & cat" begin
	# 1. Closed manifold mesh: regular tetrahedron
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
		check_invariants(t)
		@test CT.nvertices(t) == 4
		@test CT.nfaces(t) == 4
		@test CT.nfans(t) == 4
		@test t.attr isa CT.NothingVector
	end

	# 2. Mesh with boundary: two triangles sharing 1 interior edge
	faces_quad = [(1, 2, 3), (1, 3, 4)]
	t_quad = nothing
	for method in (:vertex, :edge)
		t = CT.CornerTable(pts_tet, faces_quad; method)
		t_quad = t
		check_invariants(t)
		@test CT.nfaces(t) == 2
		@test CT.nfans(t) == 4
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
		t = CT.CornerTable(pts_nm, faces_nm; method)
		check_invariants(t)
		@test CT.nfaces(t) == 3
		@test length(collect(CT.fans(t, CT.Vertex{Int32}(1)))) == 3
	end

	# 4. Disjoint concatenation (`cat`) with FaceSource32 provenance
	t_cat = @inferred cat(t_tet, t_quad)
	check_invariants(t_cat)
	@test CT.nvertices(t_cat) == 8
	@test CT.nfaces(t_cat) == 6
	@test CT.nfans(t_cat) == 8
	@test CT.source.(t_cat.attr) == Int32[1, 1, 1, 1, 2, 2]
	@test CT.sourceface.(t_cat.attr) == Int32[1, 2, 3, 4, 1, 2]
end

@testset "unlink_corner! and move_face!" begin
	pts = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[0., 1., 0.],
		SA[0., 0., 1.], SA[0., -1., 0.], SA[1., 1., 0.],
	]
	faces = [(1, 2, 3), (1, 2, 4), (1, 2, 5), (2, 6, 3)]
	t = CT.CornerTable(pts, faces, [10, 20, 30, 40])

	for s in Int32(1):Int32(3)
		CT.unlink_corner!(t, CT.Corner(CT.Face(Int32(1)), CT.Side(s)))
	end
	@test CT.isboundary(CT.opposite(t, CT.Corner(Int32(11))))
	@test CT.opposite(t, CT.Corner(Int32(6))) == CT.Corner(Int32(9))
	@test CT.opposite(t, CT.Corner(Int32(9))) == CT.Corner(Int32(6))

	CT.move_face!(t, CT.Face(Int32(4)) => CT.Face(Int32(1)))
	CT.shrink_nfaces!(t, 3)
	@test t.attr == [40, 20, 30]
	@test Integer.(CT.apex.(Ref(t), CT.Corner.(Int32.(1:3)))) == [2, 6, 3]
end

@testset "Output-sensitive replace_faces!" begin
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
	attrs_oct = collect(1:8)
	t = CT.CornerTable(pts_oct, faces_oct, attrs_oct)
	check_invariants(t)

	# Split f1 = (1, 3, 5) into 3 triangles around vertex 7 (duplicate Face(1) in del_faces!)
	CT.replace_faces!(t, [CT.Face(Int32(1)), CT.Face(Int32(1))],
		[(1, 3, 7), (3, 5, 7), (5, 1, 7)], [101, 102, 103])
	check_invariants(t)
	@test CT.nfaces(t) == 10
	@test CT.nfans(t) == 7
	@test sort(t.attr) == [2, 3, 4, 5, 6, 7, 8, 101, 102, 103]
	k7 = CT.anyfan(t, CT.Vertex(Int32(7)))
	@test length(collect(CT.star(t, k7))) == 3

	# 2. Boundary & multi-face replacement: replace 2 adjacent faces on a grid with 4 faces
	pts_grid = [
		SA[0., 0., 0.], SA[1., 0., 0.], SA[2., 0., 0.],
		SA[0., 1., 0.], SA[1., 1., 0.], SA[2., 1., 0.],
		SA[1., 0.5, 0.], # midpoint of shared edge (2, 5)
	]
	faces_grid = [(1, 2, 5), (1, 5, 4), (2, 3, 6), (2, 6, 5)]
	t_grid = CT.CornerTable(pts_grid, faces_grid, [10, 20, 30, 40])
	# Replace f1=(1,2,5) and f4=(2,6,5) across edge (2,5) by 4 subtriangles around vertex 7
	CT.replace_faces!(t_grid, [CT.Face(Int32(1)), CT.Face(Int32(4))],
		[(1, 2, 7), (1, 7, 5), (2, 6, 7), (6, 5, 7)], [11, 12, 41, 42])
	check_invariants(t_grid)
	@test CT.nfaces(t_grid) == 6
	@test CT.nfans(t_grid) == 7
	@test sort(t_grid.attr) == [11, 12, 20, 30, 41, 42]

	# 3. Non-manifold 3-way edge: replace one sheet and verify 3-way cycle stays valid
	pts_nm = [
		SA[0., 0., 0.], SA[1., 0., 0.],
		SA[0., 1., 0.], SA[0., 0., 1.], SA[0., -1., 0.],
		SA[0.5, 0.5, 0.],
	]
	t_nm = CT.CornerTable(pts_nm, [(1, 2, 3), (1, 2, 4), (1, 2, 5)])
	CT.replace_faces!(t_nm, [CT.Face(Int32(1))], [(1, 6, 3), (6, 2, 3)])
	check_invariants(t_nm)
	@test CT.nfaces(t_nm) == 4
end

