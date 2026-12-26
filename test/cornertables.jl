using Test, StaticArrays
isdefined(Main, :CornerTables) || include(joinpath(@__DIR__, "..", "src", "CornerTables.jl"))
const CT = CornerTables

@testset "CornerTable construction (:vertex vs :edge)" begin
	# 1. Closed manifold mesh: regular tetrahedron (4 vertices, 4 faces, 4 closed fans)
	pts_tet = [
		SA[0., 0., 0.],
		SA[1., 0., 0.],
		SA[0., 1., 0.],
		SA[0., 0., 1.],
	]
	faces_tet = [(1, 3, 2), (1, 2, 4), (2, 3, 4), (3, 1, 4)]

	for method in (:vertex, :edge)
		t = @inferred CT.CornerTable(pts_tet, faces_tet; method)
		@test CT.nvertices(t) == 4
		@test CT.nfaces(t) == 4
		@test CT.ncorners(t) == 12
		@test CT.nfans(t) == 4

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
	for method in (:vertex, :edge)
		t = CT.CornerTable(pts_tet, faces_quad; method)
		@test CT.nfaces(t) == 2
		@test CT.nfans(t) == 4
		# Interior edge corners: c2 (opposite 1->3 in f1) and c6 (opposite 3->1 in f2)
		@test CT.opposite(t, CT.Corner{Int32}(2)) == CT.Corner{Int32}(6)
		@test CT.opposite(t, CT.Corner{Int32}(6)) == CT.Corner{Int32}(2)
		# Boundary corners have opposite == 0
		for raw_c in (1, 3, 4, 5)
			@test iszero(CT.opposite(t, CT.Corner{Int32}(raw_c)))
		end
		for k in map(CT.Fan{Int32}, 1:4)
			@test Integer(CT.firstcorner(t, k)) < 0 # open fan
		end
		# Vertex 1 has 2 corners in its open fan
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
		# Shared edge (1, 2) is opposite corners c3, c6, c9 -> circular negative cycle
		c3, c6, c9 = CT.Corner{Int32}(3), CT.Corner{Int32}(6), CT.Corner{Int32}(9)
		@test all(CT.ismultiple(CT.opposite(t, c)) for c in (c3, c6, c9))
		cycle = [c3, -CT.opposite(t, c3), -CT.opposite(t, -CT.opposite(t, c3))]
		@test sort(Integer.(cycle)) == [3, 6, 9]
		@test -CT.opposite(t, cycle[3]) == c3
		# Vertex 1 has 3 separate open fans (one per sheet meeting at singular edge)
		k_start = CT.anyfan(t, CT.Vertex{Int32}(1))
		k2 = CT.nextfan(t, k_start)
		k3 = CT.nextfan(t, k2)
		@test k2 != k_start && k3 != k_start && k3 != k2
		@test CT.nextfan(t, k3) == k_start
	end
end

