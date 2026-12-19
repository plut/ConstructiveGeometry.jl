isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :SpatialSorting) || include("SpatialSorting.jl")
module LibTriangle
using LinearAlgebra
using ..EquivalenceStructures
using ..BasicGeometry: min_axis, max_axis, orient2, project2d, plane_normal,
	FiniteVector, FiniteVectorArray, canonicalize,
	segments_intersect, point_in_segment
using ..SpatialSorting

using StaticArrays
using Triangulate: Triangulate

#««1 `check_loop`
"""    check_loop(loop)
Checks that `loop` is a simple loop of 2d points, or throws an `ArgumentError`.
"""
function check_loop(loop)
	points = FiniteVectorArray{2}(loop)
	n = length(points)
	# this check is made useless by the next one:
	n < 3 && throw(ArgumentError("a polygon needs at least three vertices"))
	all(p->iszero(orient2(points[1], points[2], p)), @view(points[3:end])) &&
		throw(ArgumentError("collinear polygon"))
	b, c = @inbounds points[end], points[end-1]
	for a in points
		a == b && throw(ArgumentError("zero-length edge"))
		point_in_segment(a, b, c; inside=false) &&
			throw(ArgumentError("polygon cusp"))
		b, c = a, b
	end
	if length(points) <= 16
		_check_loop_small(points)
	else
		_check_loop_large(points)
	end
end
function _check_loop_small(pts)
	n = length(pts)
	@inbounds begin
		p1, pn = pts[1], pts[n]
		for i in 1:(n - 2)
			a, b = pts[i], pts[i + 1]
			for j in (i + 2):(n - 1)
				segments_intersect(a, b, pts[j], pts[j + 1]) &&
					throw(ArgumentError("polygon boundary intersects itself"))
			end
			if i > one(i)
				segments_intersect(a, b, pn, p1) &&
					throw(ArgumentError("polygon boundary intersects itself"))
			end
		end
	end
	return nothing
end
function _check_loop_large(pts)
	# O(n log n), but allocating, algorithm for larger point lists
	n = length(pts)
	prev = @inbounds last(pts)
	boxes = [let a = prev; prev = b; Box(a, b) end for b in pts]
	for (i, j) in SpatialSorting.intersections(boxes)
		# since `intersections` returns only pairs with `i < j`, we can skip
		# half the checks:
		i == j - one(j) && continue
		(i == one(i) && j == n) && continue
		i0 = isone(i) ? oftype(i, n) : i - one(i)
		j0 = isone(j) ? oftype(j, n) : j - one(j)
		@inbounds segments_intersect(pts[i0], pts[i], pts[j0], pts[j]) &&
			throw(ArgumentError("polygon boundary intersects itself"))
	end
	return nothing
end
#««1 LibTriangle wrapper
#««2 Conversion to/from LibTriangle
# constrained_triangulation
# basic_triangulation
# The Triangulate.triangulate call takes the following parameters:
#    pointlist         Matrix{Float64}
#  p segmentlist       Matrix{Int32}   combinatorial segment endpoints
#    holelist          Matrix{Float64} points in holes
"conversion to a Matrix{Float64}, size 2xN, of coordinates"
_tri_pointlist(vertices) = Float64[v[i] for i in 1:2,
	v in (FiniteVector{2}(x) for x in vertices)]
@inline function _tri_pointlist(vertices::Matrix{Float64})
	@assert size(vertices, 1) == 2
	return vertices
end

"conversion to a Matrix{Int32}, size 2xN, of edge endpoints"
_tri_segmentlist(edges) = Int32[e[i] for i in 1:2, e in edges]
@inline function _tri_segmentlist(edges::Matrix{Int32})
	@assert size(edges, 1) == 2
	return edges
end

"conversion to a Vector{Int32} of boundary markers"
_tri_segmentmarkerlist(boundary::Vector{Int32}) = boundary
_tri_segmentmarkerlist(boundary::AbstractVector{<:Integer}) = Int32.(boundary)

"conversion to a Matrix{Float64}, size 2xN, of hole coorsinates"
_tri_holelist(holes) = Float64[p[i] for i in 1:2, p in holes]
@inline function _tri_holelist(holes::Matrix{Float64})
	@assert size(holes, 1) == 2
	return holes
end

#««2 API call
"""    triangulate(vertices, labels; kw...)

Triangulates the given set of points, returning triples of labels.
Optional keywords: (FIXME precise this doc)
 - `reverse`: produce triangles oriented ↻
 - `boundary`: marker of which boundary, if any, is associated with each seg.
 - `edges`: fixed edges, producing a constrained triangulation.
 - `holes`: seeds inside all the holes.
 - `appendto`: instead of creating a new vector, appends triangles to this one.
The various lists (`vertices`, `labels`, `edges`, `holes`) may be
provided as iterators.
This is the lowest-level call to the `triangle` library."""
function triangulate(vertices, labels = nothing;
		edges = Matrix{Int32}(undef, 2, 0),
		boundary = Int32[], holes = Matrix{Float64}(undef,2, 0), reverse = false,
		appendto = nothing)
	pointlist = _tri_pointlist(vertices)
	segmentlist = _tri_segmentlist(edges)
	segmentmarkerlist = _tri_segmentmarkerlist(boundary)
	holelist = _tri_holelist(holes)
	flags = isempty(segmentlist) ? "Q" : "pQ"
	if isnothing(labels)
		labels = one(Int32):Int32(size(pointlist, 2))
	end
	if isnothing(appendto)
		appendto = NTuple{3,eltype(labels)}[]
	end

	io = Triangulate.TriangulateIO(;
		pointlist, segmentlist, segmentmarkerlist, holelist)
	(tri, _vor) = Triangulate.triangulate(flags, io)
	tri.pointlist == pointlist ||
		throw(ArgumentError("constraints changed the input vertex list"))
	raw_tris = reinterpret(reshape, NTuple{3,Int32}, tri.trianglelist)
	append!(appendto, (reverse ? (labels[b], labels[a], labels[c]) :
			(labels[a], labels[b], labels[c]) for (a, b, c) in raw_tris))
	return appendto
end
#««1 `triangulate_face_*`: 3d face projection and triangulation
"""    triangulate_loop(loop, labels)
Triangulates a closed loop, returning triangles in the same orientation.
"""
function triangulate_loop(loop, labels = UnitRange{Int32}(eachindex(loop)))
	reverse = twice_signed_area(loop) < 0
	n = length(loop)
	edges = Matrix{Int32}(undef, 2, n)
	for i in 2:n
		edges[1, i] = i
		edges[2, i] = i-1
	end
	edges[1, 1] = 1
	edges[2, 1] = n
	return triangulate(loop, labels; edges, reverse)
end
"""    triangulate_quad(pts, proj, labels)

Triangulates a convex quadrilateral, or returns `nothing` if nonconvex.

`proj` are the already-computed 2d projection of `points`."""
function triangulate_quad(pts, proj, labels)
	q1, q2, q3, q4 = proj
	d4 = orient2(q1, q2, q3)
	d1 = orient2(q2, q3, q4)
	d2 = orient2(q3, q4, q1)
	d3 = orient2(q4, q1, q2)
	if (d1 > 0 && d2 > 0 && d3 > 0 && d4 > 0) ||
		(d1 < 0 && d2 < 0 && d3 < 0 && d4 < 0)
		p1, p2, p3, p4 = pts
		l1, l2, l3, l4 = labels
		if sum(abs2, p3 - p1) < sum(abs2, p4 - p2) # (13) diagonal
			return [(l1, l2, l3), (l1, l3, l4)]
		else # (24) diagonal
			return [(l2, l3, l4), (l2, l4, l1)]
		end
	end
	return nothing # nonconvex
end
@inline function _project_fast(points)
	lo = hi = first(points)
	for p in Iterators.drop(points, 1)
		lo = min(lo, p)
		hi = max(hi, p)
	end
	# YES this can overflow. In theory. Frankly: I don't care.
	axis = min_axis(FiniteVector{3}(isfinite, hi - lo))
	return project2d.((axis,), points)
end
@inline function _project_orth(points)
	# compute the normal vector, and a corresponding direct orthogonal basis:
	w = plane_normal(points)
	k = argmin(abs, w); ek = SA[k==1, k==2, k==3]
	u = normalize(cross(w, ek))
	v = cross(w, u)
	origin = first(points)
	return [SA[dot(u, p - origin), dot(v, p - origin)] for p in points]
end
function _triangulate_face(face::AbstractVector, project;
		labels::AbstractVector = UnitRange{Int32}(eachindex(face)))
	points = FiniteVectorArray{3,Float64}(face)
	n = length(points)
	n < 3 && return NTuple{3,eltype(labels)}[]
	n == 3 && return [(labels[1], labels[2], labels[3])]

	loop = project(points)
	if n == 4
		tris = triangulate_quad(points, loop, labels)
		!isnothing(tris) && return tris
	end
	return triangulate_loop(loop, labels)
end
"""    triangulate_face_fast(face; labels)
Triangulates a 3d loop, using fast projection (coordinate-elimination).

See `triangulate_face_orth` for slower, but better quality."""
triangulate_face_fast(face; kw...) =
	_triangulate_face(face, _project_fast; kw...)
"""    triangulate_face_orth(face; labels)
Triangulates a 3d loop, using orthogonal projection
to the best-fit (L²) plane.

See `triangulate_face_fast` for the faster, lower-quality version."""
triangulate_face_orth(face; kw...) =
	_triangulate_face(face, _project_orth; kw...)

#««1 3d *convex* face triangulation. FIXME: where is it used?
"""    triangulate_convex_face(points; direction, label)
Triangulates the convex hull of an unordered set of 3d points.
Returns triples of labels of points, as provided by the `label` kw vector;
default is `Int32(point index)`.
"""
function triangulate_convex_face(pts; direction = nothing,
		label = eachindex(pts))
	points = FiniteVectorArray{3}(pts)	
	faces = NTuple{3, eltype(label)}[]
	length(points) < 3 && return faces
	sizehint!(faces, length(points) - 2)
	if isnothing(direction)
		all(==(first(points)), points) && return faces
		axis = max_axis(plane_normal(points))
	else
		axis = direction
	end

	# compute deduplicated 2d projections of the points:
	raw_proj = [canonicalize(project2d(axis, p)) for p in points]
	proj, class = EquivalenceStructures.uniquenames(raw_proj)
	ids = Vector{eltype(label)}(undef, length(proj))
	@inbounds for (i, c) in enumerate(class)
		ids[c] = label[i]
	end

	length(proj) < 3 && return faces
	all(q->iszero(orient2(proj[1], proj[2], q)), proj[3:end]) && return faces
	if length(proj) == 3
		t = orient2(proj[1], proj[2], proj[3]) > 0 ? (1,2,3) : (1,3,2)
		return push!(faces, ntuple(k->ids[t[k]], Val(3)))
	end
	# FIXME. (later) we will use nicer `Triangulate` wrappers!
	input = Triangulate.TriangulateIO()
	input.pointlist = Float64[q[j] for j in 1:2, q in proj]
	mesh, _ = Triangulate.triangulate("Q", input)
	for t in eachcol(mesh.trianglelist)
		push!(faces, ntuple(k->ids[t[k]], Val(3)))
	end
	return faces
end

#»»1
end # module LibTriangle
