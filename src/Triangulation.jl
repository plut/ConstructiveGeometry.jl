isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :SpatialSorting) || include("SpatialSorting.jl")
isdefined(@__MODULE__, :EquivalenceStructures) || include("EquivalenceStructures.jl")
module Triangulation
using LinearAlgebra
using ..EquivalenceStructures
using ..BasicGeometry: min_axis, max_axis, orient2, project2d, plane_normal,
	canonicalize, segments_intersect, point_in_segment, twice_signed_area,
	_throw_argerror, Verified, verify, all_are, isfinitept2, isfinitept3
using ..SpatialSorting: SpatialSorting, Box

using StaticArrays
using Triangulate: Triangulate

#««1 Loop functions: `check_loop`, `point_in_loop`, `interior_point`
"""    check_loop(loop)
Checks that `loop` is a simple loop of 2d points, or throws an `ArgumentError`.
"""
function check_loop(loop)
	points = verify(all_are(isfinitept2), loop)
	n = length(points)
	# this check is made useless by the next one:
	n < 3 && _throw_argerror("a polygon needs at least three vertices")
	all(p->iszero(orient2(points[1], points[2], p)), @view(points[3:end])) &&
		_throw_argerror("collinear polygon")
	b, c = @inbounds points[end], points[end-1]
	for a in points
		a == b && _throw_argerror("zero-length edge")
		point_in_segment(a, b, c; inside=false) && _throw_argerror("polygon cusp")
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
					_throw_argerror("polygon boundary intersects itself")
			end
			if i > one(i)
				segments_intersect(a, b, pn, p1) &&
					_throw_argerror("polygon boundary intersects itself")
			end
		end
	end
	return nothing
end
function _check_loop_large(pts)
	# O(n log n), but allocating, algorithm for larger point lists
	n = length(pts)
	prev = @inbounds last(pts)
	boxes = [let a = prev; prev = b; Box(min.(a, b), max.(a, b)) end
		for b in pts]
	for (i, j) in SpatialSorting.intersections(boxes)
		# since `intersections` returns only pairs with `i < j`, we can skip
		# half the checks:
		i == j - one(j) && continue
		(i == one(i) && j == n) && continue
		i0 = isone(i) ? oftype(i, n) : i - one(i)
		j0 = isone(j) ? oftype(j, n) : j - one(j)
		@inbounds segments_intersect(pts[i0], pts[i], pts[j0], pts[j]) &&
			_throw_argerror("polygon boundary intersects itself")
	end
	return nothing
end
"""    point_in_loop(point, loop)
Location of the `point` relative to the closed `loop`:
+1 if inside, 0 if on the loop, -1 if outside.
"""
function point_in_loop(point, loop)
	isempty(loop) && return -1
	inside = -1
	a = last(loop)
	for b in loop
		d = orient2(a, b, point)
		if iszero(d)
			point_in_segment(a, point, b; d) && return 0
		elseif (a[2] > point[2]) ≠ (b[2] > point[2])
			((d > 0) == (b[2] > a[2])) && (inside = -inside)
		end
		a = b
	end
	return inside
end
"""    interior_point(poly; orientation=orientation(poly))
Returns one point in the given `poly` (given as a list of points).
"""
function interior_point(loop)
	points = verify(all_are(isfinitept2), loop)
	n = length(points)
	@assert(n ≥ 3) # we won't store loops below this
	j = argmin(points)
	i = j == 1 ? n : j - 1
	k = j == n ? 1 : j + 1
	a, b, c = @inbounds points[i], points[j], points[k]
	d = orient2(a, b, c)
	iszero(d) && _throw_argerror("cusp on polygonal loop")
	if d < 0
		a, c = c, a
	end

	max_score, h = findmax(eachindex(points)) do h
		h ∈ (i, j, k) && return -1.0
		p = points[h]
		# we forced the triangle (abc) to be ↺:
		orient2(a, b, p) ≤ 0 && return -1.0
		orient2(b, c, p) ≤ 0 && return -1.0
		return orient2(c, a, p)
	end
	p = max_score < 0 ? a + ((b - a) + (c - a)) / 3 :
		b + (@inbounds points[h] - b) / 2
	point_in_loop(p, points) > 0 && return p
	_throw_argerror("no interior point found for polygon")
end
#««1 Triangulation wrapper
#««2 Conversion to/from Triangulation
# constrained_triangulation
# basic_triangulation
# The Triangulate.triangulate call takes the following parameters:
#    pointlist         Matrix{Float64}
#  p segmentlist       Matrix{Int32}   combinatorial segment endpoints
#    holelist          Matrix{Float64} points in holes
@inline function _itr_to_matrix(T, d, itr)
	flat = T[v[i] for v in itr for i in 1:d]
	return reshape(flat, d, :)
end
"conversion to a Matrix{Float64}, size 2xN, of coordinates"
@inline _tri_pointlist(vertices) =
	_itr_to_matrix(Float64, 2, (verify(isfinitept2, x) for x in vertices))
@inline function _tri_pointlist(vertices::Matrix{Float64})
	@assert size(vertices, 1) == 2
	return vertices
end

"conversion to a Matrix{Int32}, size 2xN, of edge endpoints"
@inline _tri_segmentlist(edges) = _itr_to_matrix(Int32, 2, edges)
@inline function _tri_segmentlist(edges::Matrix{Int32})
	@assert size(edges, 1) == 2
	return edges
end

"conversion to a Vector{Int32} of boundary markers"
_tri_segmentmarkerlist(boundary::Vector{Int32}) = boundary
_tri_segmentmarkerlist(boundary::AbstractVector{<:Integer}) = Int32.(boundary)

"conversion to a Matrix{Float64}, size 2xN, of hole coorsinates"
@inline _tri_holelist(holes) =
	_itr_to_matrix(Float64, 2, (verify(isfinitept2, x) for x in holes))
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
		_throw_argerror("constraints changed the input vertex list")
	raw_tris = reinterpret(reshape, NTuple{3,Int32}, tri.trianglelist)
	append!(appendto, (reverse ? (labels[b], labels[a], labels[c]) :
			(labels[a], labels[b], labels[c]) for (a, b, c) in raw_tris))
	return appendto
end
#««1 `triangulate_face_*`: 3d face projection and triangulation
"""    triangulate_loop(outer, labels=nothing, holes=(); appendto=nothing)
Triangulates a hole-y surface. Accepts iterators.
"""
function triangulate_loop(outer, labels=nothing, holes = ();
		appendto=nothing, reverse::Bool=false)
	check_loop(outer)
	if isnothing(labels)
		labels = UnitRange{Int32}((1:length(outer)+sum(length, holes; init = 0)))
	end
	hole_seeds = map(holes) do h
		check_loop(h)
		return interior_point(h)
	end
	all_rings = Iterators.flatten(((outer,), holes))
	# compute the ranges of all rings, using logic similar to `loops`:
	ring_ranges = Iterators.accumulate(all_rings; init=1:0) do prev, ring
		stop = last(prev)
		return (stop + 1):(stop + length(ring))
	end
	# use this to compute all the edges:
	edges = Iterators.flatten(
		((i, i == last(r) ? first(r) : i + 1) for i in r)
		for r in ring_ranges)
	return triangulate(Iterators.flatten(all_rings), labels;
		edges, holes = hole_seeds, appendto, reverse)
end
#  """    triangulate_loop(loop, labels)
#  Triangulates a closed loop, returning triangles in the same orientation.
#  """
#  function triangulate_loop(loop, labels = UnitRange{Int32}(eachindex(loop)))
#  	reverse = twice_signed_area(loop) < 0
#  	n = length(loop)
#  	edges = Matrix{Int32}(undef, 2, n)
#  	for i in 2:n
#  		edges[1, i] = i
#  		edges[2, i] = i-1
#  	end
#  	edges[1, 1] = 1
#  	edges[2, 1] = n
#  	return triangulate(loop, labels; edges, reverse)
#  end
"""    triangulate_quad(pts, proj, labels)

Triangulates a convex quadrilateral, or returns `nothing` if nonconvex.

`proj` are the already-computed 2d projection of `points`."""
function triangulate_quad(pts, proj, labels)
	q1, q2, q3, q4 = verify(all_are(isfinitept2), proj)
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
	verify(all_are(isfinitept3), points)
	lo = hi = first(points)
	for p in Iterators.drop(points, 1)
		lo = min(lo, p)
		hi = max(hi, p)
	end
	# YES this can overflow. In theory. Frankly: I don't care.
	axis = min_axis(Verified(isfinitept3, hi - lo))
	return Verified(all_are(isfinitept2),
		[project2d(axis, Verified(isfinitept2, p)) for p in points])
end
@inline function _project_orth(points)
	# compute the normal vector, and a corresponding direct orthogonal basis:
	w = verify(isfinitept3, plane_normal(points))
	k = argmax(abs, w); ek = SA[k==1, k==2, k==3]
	u = normalize(cross(w, ek))
	v = cross(w, u)
	origin = first(points)
	return Verified(all_are(isfinitept2),
		[SA[dot(u, p - origin), dot(v, p - origin)] for p in points])
end
function _triangulate_face(face::AbstractVector, project;
		labels::AbstractVector = UnitRange{Int32}(eachindex(face)))
	points = verify(all_are(isfinitept3), face)
	n = length(points)
	n < 3 && return NTuple{3,eltype(labels)}[]
	n == 3 && return [(labels[1], labels[2], labels[3])]

	loop = project(points)
	if n == 4
		tris = triangulate_quad(points, loop, labels)
		!isnothing(tris) && return tris
	end
	return triangulate_loop(loop, labels, ();
		reverse = twice_signed_area(loop) < 0)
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
	points = verify(all_are(isfinitept3), pts)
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
	return triangulate(proj, ids)
end

#»»1
end # module Triangulation
