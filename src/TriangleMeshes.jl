isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :Projectors) || include("Projectors.jl")
isdefined(@__MODULE__, :NamedIndices) || include("NamedIndices.jl")
isdefined(@__MODULE__, :Triangulation) || include("Triangulation.jl")
isdefined(@__MODULE__, :SnapRounding) || include("SnapRounding.jl")
isdefined(@__MODULE__, :SpatialSorting) || include("SpatialSorting.jl")
isdefined(@__MODULE__, :TriangleIntersections) || include("TriangleIntersections.jl")
isdefined(@__MODULE__, :CornerTables) || include("CornerTables.jl")
module TriangleMeshes
using StaticArrays
using FixedPointNumbers
using ..Projectors: AxisProjector
using ..SpatialSorting: SpatialSorting, Box
using ..SnapRounding: SnapRounding, default_eps
using ..CornerTables: CornerTables, CornerTable, Face, Vertex, Corner,
	apex, site, face_sites, eachface, nvertices, alloc_vertices!,
	ConsecutiveRanges
using ..EquivalenceStructures: EquivalenceStructures,
	equivalence_structure
using ..TriangleIntersections: TriangleIntersections, Constants
using ..TriangleIntersections.Constants: Position, isvertex

#««1 Corefinement
#««2 Self-intersection data structure
"""    SelfIntersection{J,P}

Stores the intersecting face pairs, geometric points of intersection,
and combinatorial information linking those:

 - `points`: `P` newly introduced intersection points.
 - `faces`: `F` pairs of intersecting faces.
 - `face_ranges`: partition of `1:N` into `F` consecutive ranges.
 - `vertices`: `N` vertex indices; >0 for pre-existing, <0 for newly introduced.
 - `positions`: `N` pairs of `(pos1, pos2)`.
"""
struct SelfIntersection{J,P}
	points::Vector{P} # only new points!
	faces::Vector{NTuple{2,Face{J}}}
	face_ranges::ConsecutiveRanges{J}
	vertices::Vector{Vertex{J}}
	positions::Vector{NTuple{2,Position}}
	@inline SelfIntersection{J,P}() where{J,P} = new{J,P}(P[],
		NTuple{2,Face{J}}[], ConsecutiveRanges{J}(), Vertex{J}[],
		NTuple{2,Position}[])
end
@inline boundingbox(p::SVector{3,T}, ε = default_eps(T)) where{T<:Real} =
	SpatialSorting.Box(p, p .+ ε)
@inline function boundingbox((p1, p2, p3)::NTuple{3,SVector{3,T}},
		ε = default_eps(T)) where{T<:Real}
	pmin, pmax = min.(p1, p2, p3), max.(p1, p2, p3)
	return SpatialSorting.Box(pmin, pmax .+ ε)
end
@inline face_boundingboxes(t::CornerTable{J,SVector{3,T}},
		ε = default_eps(T)) where{J,T<:Real} =
	(boundingbox(face_sites(t, f), ε) for f in eachface(t))

@inline function may_ignore(it::TriangleIntersections.IntersectionData)
	isempty(it) && return true
	length(it) ≥ 2 && return false # now length(it) == 1
	# ignore if it is a single vertex-touch: (pt, (isvertex, isvertex))
	return @inbounds(isvertex(it[1][2][1]) && isvertex(it[1][2][2]))
end

#««2 Building (and deduplicating) self-intersection
@inline function push_intersection!(si::SelfIntersection{J,P},
		mesh::CornerTable{J}, f1::J, f2::J, ε = default_eps(eltype(P))) where{J,P}

	tri1, tri2 = face_sites(mesh, Face(f1)), face_sites(mesh, Face(f2))
	ti = TriangleIntersections.inter(tri1, tri2, ε)
	may_ignore(ti) && return si

	for (p, (label1, label2)) in ti
		if isvertex(label1)
			s1 = TriangleIntersections.Constants.index(isvertex, label1)
			c1 = Corner(J(3*(f1 - 1) + s1))
			push!(si.vertices, apex(mesh, c1))
		elseif isvertex(label2)
			s2 = TriangleIntersections.Constants.index(isvertex, label2)
			c2 = Corner(J(3*(f2 - 1) + s2))
			push!(si.vertices, apex(mesh, c2))
		else # a genuine new point!
			push!(si.points, P(p))
			push!(si.vertices, Vertex(J(-length(si.points))))
		end
		push!(si.positions, (label1, label2))
	end
	push!(si.faces, (Face(f1), Face(f2)))
	push!(si.face_ranges, length(ti))
	return si
end

"""    deduplicate!(self_intersections, mesh, [ε])

Replaces points close to an original vertex of the mesh by that vertex."""
function deduplicate!(si::SelfIntersection{J,P}, mesh::CornerTable{J},
		ε = default_eps(eltype(P))) where{J,P}
	all_points = sizehint!(P[], length(si.points))
	# build a list of all points for finding duplicates.
	# Since the MinUnionFind chooses the least index as a representative,
	# we make sure to put all the pre-existing points first:
	vertex_idx = Vertex{J}[]
	for (i, v) in pairs(si.vertices)
		Integer(v) < 0 && continue
		push!(all_points, site(mesh, v))
		push!(vertex_idx, v) # all elements of this vector are < 0!
	end
	n_orig = length(all_points)
	# then the new points:
	# we also keep a way to find the point index from the list of new points
	new_point_idx = sizehint!(J[], length(si.vertices) - n_orig)
	for (i, v) in pairs(si.vertices)
		Integer(v) > 0 && continue
		push!(all_points, si.points[-Integer(v)])
		push!(new_point_idx, J(i))
	end
	eqv = equivalence_structure(SpatialSorting.duplicates(all_points, ε))
	for (i1, i2) ∈ EquivalenceStructures.substitutions(eqv)
		# this should not happen: vertices of `mesh` are supposed to already
		# be deduplicated
		i1 ≤ n_orig && continue
		j1 = new_point_idx[i1 - n_orig]
		if i2 ≤ n_orig
			si.vertices[j1] = vertex_idx[i2]
		else
			si.vertices[j1] = Vertex(-J(i2 - n_orig))
		end
		# FIXME: is it useful to compact `points` at this stage?
	end
end

"""    self_intersections(mesh, [ε])

Computes a `SelfIntersection` struct describing all the intersections
between faces of `mesh`."""
function self_intersections(mesh::CornerTable{J,P},
		ε = default_eps(eltype(P))) where{J,P}
	si = SelfIntersection{J,P}()
	for (i1, i2) in SpatialSorting.intersections(J, face_boundingboxes(mesh, ε))
		push_intersection!(si, mesh, i1, i2, ε)
	end
	deduplicate!(si, mesh, ε)
	return si
end
#««2 Applying self-intersection
"""    alloc_points!(mesh, self_intersect)

Converts all new points in `self_intersect` to points in the mesh."""
function alloc_points!(mesh::CornerTable{J,P},
		si::SelfIntersection{J,P}) where{J,P}
	nv = nvertices(mesh)
	new_points = sizehint!(P[], length(si.points))
	vertex_id = zeros(Vertex{J}, length(si.points))
	for (i, v) in pairs(si.vertices)
		Integer(v) > 0 && continue # already in the mesh
		k = -Integer(v)
		if iszero(Integer(vertex_id[k]))
			push!(new_points, si.points[k])
			vertex_id[k] = Vertex(J(nv + length(new_points)))
		end
		si.vertices[i] = vertex_id[k]
	end
	alloc_vertices!(mesh, new_points)
	return mesh
end
#»»1
end # module TriangleMeshes
