isdefined(@__MODULE__, :NamedIndices) || include("NamedIndices.jl")
isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :SpatialSorting) || include("SpatialSorting.jl")
isdefined(@__MODULE__, :LibTriangle) || include("LibTriangle.jl")
"""    Shapes

A module encapsulating types and methods for bidimensional shapes.

Exported types: `PolygonXor`

Useful functions:
"""
module Shapes
using ..BasicGeometry: orient2, point_in_segment,
	FiniteVector, FiniteVectorArray, twice_signed_area
using ..SpatialSorting
using ..ConvexHull: convex_hull_list
using ..LibTriangle

using LinearAlgebra
using StaticArrays
using FixedPointNumbers
using FastClosures
using DataStructures # SortedSet
import Clipper

#««1 Basic types
norm²(x) = x[1]*x[1]+x[2]*x[2]
distance²(x,y) = norm²(x-y)
# @inline det(u::StaticVector{2}, v::StaticVector{2}) =
# 	@inbounds u[1]*v[2]-u[2]*v[1]
# @inline det(p::StaticVector{2}, q::StaticVector{2}, r::StaticVector{2}) =
# 	det(q-p, r-p)


#««1 `Clipper` interface
#««2 Types and constants
Path{D,T} = Vector{FiniteSVector{D,T}}
# default number of bits for Clipper types
# this *must* be a 64-bit type:
const _CLIPPER_FIXED = Fixed{Int64,16}
const _CLIPPER_ONE = FixedPointNumbers.rawone(_CLIPPER_FIXED)
# constants
const _CLIPPER_ENUM = (#««
	clip=(
		union       =Clipper.ClipTypeUnion,
		intersection=Clipper.ClipTypeIntersection,
		difference  =Clipper.ClipTypeDifference,
		xor         =Clipper.ClipTypeXor,
	),
	# the enum order in `Clipper.jl` is wrong, we fix it here:
	ends=(
		fill  = Clipper.EndTypePolygon,
		loop  = Clipper.EndTypeJoined,
		butt  = Clipper.EndTypeButt,
		square= Clipper.EndTypeSquare,
		round = Clipper.EndTypeRound,
	),
	join=(
		square=Clipper.JoinTypeSquare,
		round =Clipper.JoinTypeRound,
		miter =Clipper.JoinTypeMiter,
	),
	fill=(
		nonzero=Clipper.FillRuleNonZero,
		evenodd=Clipper.FillRuleEvenOdd,
		positive=Clipper.FillRulePositive,
	),
)#»»
#««2 conversions

@inline toc(x::Real) = reinterpret(convert(_CLIPPER_FIXED, x))
@inline toc(x::StaticVector{2,<:Real}) = Clipper.Point64(toc.(x)...)
@inline toc(x) = toc.(x) # recursively...

@inline fromc(x::Int64) = Float64(reinterpret(_CLIPPER_FIXED,x))
@inline fromc(x::Clipper.Point64) = SA[fromc(x.x), fromc(x.y)]
@inline fromc(x::StaticVector) = SA[fromc.(x)...]
@inline fromc(x) = fromc.(x)

# this is a special case; the `delta` parameter wants a Float64,
# and we *might* use a different type for `delta` than for coordinates:
# @inline to_clipper_float(T::Type{<:Real}, x, n=1)::Float64 = x*_CLIPPER_ONE^n

# numbers...
#««2 Wrappers for Clipper calls
# We wrap all Clipper objects in a NamedTuple with the original type
# struct Marked{T,X}
# 	data::X
# 	@inline Marked{T}(x::X) where{T,X} = new{T,X}(x)
# end

# @inline ClipperClip(T::Type) = (T, Clipper.Clip())
# @inline ClipperClip(T::Type) = Marked{T}(Clipper.Clip())
# @inline ClipperOffset(T::Type, miterLimit::Real, roundPrecision::Real) =
# 	Marked{T}(Clipper.ClipperOffset(Float64(miterLimit),
# 		to_clipper_float(T, roundPrecision)))

# @inline add_path!(Type{<:Real}, c, path, args...) =
# 	Clipper.add_path!(c, to_clipper(T, path), args...)
# @inline add_paths!(T::Type{<:Real}, c, paths, args...) =
# 	Clipper.add_paths!(c, to_clipper(T, paths), args...)

# @inline execute(T::Type{<:Real}, c::Clipper.Clip, args...) =
# 	from_clipper(T, Clipper.execute(c, args...)[2])
# @inline execute(T::Type{<:Real}, c::Clipper.ClipperOffset, delta::Real) =
# 	from_clipper(T, Clipper.execute(c, to_clipper_float(T, delta)))

#««2 Clipper calls on `Path` values
@inline function clip(op::Symbol,
		v1::AbstractVector{Path{2,T}},
		v2::AbstractVector{Path{2,T}};
		fill = :nonzero)::Vector{Path{2,T}} where {T}
	c = Clipper.Clipper64(; preserve_collinear=false)
	Clipper.add_subject!(c, toc(v1)) # closed=true
	Clipper.add_clip!(c, toc(v2))

	f = _CLIPPER_ENUM.fill[fill]
	return fromc(Clipper.execute(c, _CLIPPER_ENUM.clip[op], f)[1])
end
@inline function offset(v::AbstractVector{<:Path{2}}, r::Real;
		join = :round,
		ends = :fill,
		miter_limit = 2.,
		precision = 0.2
		)::Vector{Path{2,Float64}}
	c = Clipper.ClipperOffset(miter_limit = Float64(miter_limit),
		arc_tolerance = Float64(precision*_CLIPPER_ONE))
	Clipper.add_path!(c, toc(v),
		_CLIPPER_ENUM.join[join], _CLIPPER_ENUM.ends[ends])
	return fromc(Clipper.execute(c, r*_CLIPPER_ONE))
end
@inline function offset(v::AbstractVector{<:Path{2}}, r::AbstractVector{<:Real};
		join = :round,
		ends = :fill,
		miter_limit = 2.,
		precision = 0.2
		)::Vector{Vector{Path{2,Float64}}}
	# “Simultaneously” computes offset for several offset values.
	# Used by path_extrude().
	c = Clipper.ClipperOffset(; miter_limit = Float64(miter_limit),
		arc_tolerance = Float64(precision*_CLIPPER_ONE))
	Clipper.add_path!(c, toc(v),
		_CLIPPER_ENUM.join[join], _CLIPPER_ENUM.ends[ends])
	return [ fromc(Clipper.execute(c, ρ*_CLIPPER_ONE)) for ρ in r]
end
@inline simplify(p::AbstractVector{<:Path{2}}; fill=:nonzero) =
	fromc(Clipper.union_self(toc(p), _CLIPPER_ENUM.fill[fill]))
"""
    orientation(p::Path{2})

Returns `true` iff p is a direct loop (i.e. if area >= 0).
"""
@inline orientation(p::Path{2}) = Clipper.is_positive(toc(p))
@inline area(p::Path{2}) = Clipper.area(toc(p)) / _CLIPPER_ONE^2

"""
    point_in_polygon(pt, poly::Path{2})

Returns `:inside`, `:on`, or `:outside`.

Polygon is assumed not self-intersecting.
"""
@inline point_in_polygon(point::StaticVector{2}, path) =
	Clipper.point_in_polygon(toc(point), toc(path))

#««1 PolygonXor
#««2 Typedefs
"index into `vertices(p)`"
@NamedIndex Vertex v
"index into `paths(p)`"
@NamedIndex Loop l

"""    PolygonXor{T}(polygon...); PolygonXor{T}([points], [points]...)

Exclusive union of several polygons.
(This may be used to represent either the disjoint union of several polygons,
or a polygon with holes, etc.)."""
struct PolygonXor{T}
	paths::Vector{Vector{FiniteSVector{2,T}}}
# 	@inline PolygonXor{T}(paths::AbstractVector{<:AbstractVector{<:StaticVector{2,<:Real}}}) where{T<:Real} =
# 		new{T}(Vector{SVector{2,T}}.(paths))
	@inline PolygonXor{T}(paths::AbstractVector) where{T} = new{T}(paths)
	@inline PolygonXor(paths::AbstractVector) =
		PolygonXor{eltype(eltype(eltype(paths)))}(paths)
end
@inline PolygonXor{T}(paths::AbstractVector{<:StaticVector{2,<:Real}}...
	) where{T} = PolygonXor{T}([paths...])

@inline coordtype(::Type{PolygonXor{T}}) where{T} = T
@inline coordtype(s::PolygonXor) = coordtype(typeof(s))
@inline paths(p::PolygonXor) = p.paths
@inline simplify(p::P; fill=:nonzero) where{P<:PolygonXor} =
	P(simplify(paths(p); fill))

"""    vertices(p::PolygonXor)
An iterator over all vertices appearing in `p`."""
vertices(p::PolygonXor) = Iterators.flatten(paths(p))
"""    loops(::PolygonXor)

Iterator yielding the index ranges (`start:stop`) of each loop
inside the whole set of vertices `vertices(p)`.
Perimeters are oriented ↺ and holes ↻."""
loops(p::PolygonXor) = Iterators.accumulate(paths(p);
		init=Vertex(1):Vertex(0)) do prev, path
	stop = last(prev)
	return (stop + Vertex(1)):(stop + Vertex(length(path)))
end

#««2 Loop hierarchy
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
"""    loop_hierarchy(paths)

Given simple pairwise non-intersecting loops, return the tree structure
formed by those loops, as a list of (loop) -> (next enclosing loop).

The algorithm here is O(n²); this could be lowered by O(n log n) by first
sorting the loops by area, but this would be efficient only in the case
of deeply nested loops, which is quite unlikely.
"""
loop_hierarchy(paths) = loop_hierarchy(Int, paths)
function loop_hierarchy(::Type{J}, paths,
		areas = map(abs∘twice_signed_area, paths)) where{J<:Integer}
	n = J(length(paths))
	parent = zeros(Loop{J}, n)
	boxes = SpatialSorting.bounding_box.(paths) # FIXME: use SpatialSorting
	T = eltype(areas)
	for i in one(J):n
		isempty(paths[i]) && continue
		best = typemax(T)
		for j in one(J):n
			(areas[i] < areas[j] < best) || continue
			(boxes[i] ⊆ boxes[j]) || continue
			position = 0
			for p in paths[i]
				position = point_in_loop(p, paths[j])
				!iszero(position) && break # we find a connected loop
			end
			if position > 0 # loop `i` is inside loop `j`
				parent[i] = Loop(j)
				best = areas[j]
			end
		end
	end
	return parent
end
"""    loop_depths(parent)

Given a loop hierarchy `parent` list, returns the matching vector
of loop depths."""
function loop_depths(parent)
	J = eltype(parent)
	n = J(length(parent))
	depth = zeros(J, n)
	for i in one(J):n
		j = parent[i]
		while !iszero(j)
			depth[i]+= one(J)
			j = parent[j]
		end
	end
	return depth
end

"""    identify_polygons(s::PolygonXor)

Given a `PolygonXor` defined as the exclusive union of polygons and holes,
returns a vector mapping individual polygons of `s` to:
 - positive indices 1, 2, 3... for the exterior polygons of `s`;
 - negative indices for the holes, indicating in which perimeter polygon is the corresponding hole."""
function identify_polygons(s::PolygonXor)
	parent = loop_hierarchy(paths(s))
	depth = loop_depths(parent)
	index = zeros(Int, length(parent))
	c = 0 # number of connected components
	for i in eachindex(index)
		if iseven(depth[i])
			index[i] = (c += 1)
		end
	end
	for i in eachindex(index)
		if isodd(depth[i])
			index[i] = -index[parent[i]]
		end
	end
	return index
end

#««2 Triangulation and reconstruction from triangles
"""    interior_point(poly; orientation=orientation(poly))
Returns one point in the given `poly` (given as a list of points).
"""
function interior_point(loop)
	points = FiniteVectorArray{2,Float64}(loop)
	n = length(points)
	@assert(n ≥ 3) # we won't store loops below this
	j = argmin(points)
	i = j == 1 ? n : j - 1
	k = j == n ? 1 : j + 1
	a, b, c = @inbounds points[i], points[j], points[k]
	d = orient2(a, b, c)
	iszero(d) && throw(ArgumentError("cusp on polygonal loop"))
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
	point_in_loop(p, points) > 0 && return FiniteVector{2,Float64}(isfinite, p)
	throw(ArgumentError("no interior point found for polygon"))
end
function triangulate_with_holes(outer, holes, labels=nothing; appendto=nothing)
	LibTriangle.check_loop(outer)
	if isnothing(labels)
		labels = Vertex(1):Vertex(length(outer) + sum(length, holes; init = 0))
	end
	hole_seeds = map(holes) do h
		LibTriangle.check_loop(h)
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
	return LibTriangle.triangulate(Iterators.flatten(all_rings), labels;
		edges, holes = hole_seeds, appendto)
end
function triangulate(m::PolygonXor; appendto = NTuple{3,Vertex}[])
	loop_map = identify_polygons(m)
	ring_ranges = collect(loops(m))
	# triangulate each loop separately:
	for (ring_id, component_id) in pairs(loop_map)
		component_id ≤ 0 && continue # this is a hole
		outer = paths(m)[ring_id]
		isempty(outer) && continue
		hole_ids = findall(==(-component_id), loop_map)
		holes = @view paths(m)[hole_ids]
		labels = reduce(vcat, (ring_ranges[ring_id],
			(@view ring_ranges[hole_ids])...))
		triangulate_with_holes(outer, holes, labels; appendto)
	end
	return appendto
end
# reconstruction from triangles
# this is used by 3d->2d projection:
function PolygonXor{T}(points::AbstractVector{<:SVector{2}},
	faces::AbstractVector{<:Tuple{<:Integer,<:Integer,<:Integer}}) where{T}
	v=[PolygonXor{T}([points[f[1]], points[f[2]], points[f[3]]]) for f in faces ]
	return clip(:union, v...)
end

# this is used by 3d->2d slicing:
function glue_segments(points::AbstractVector, segments)
	n = maximum(x[2] for x in segments)
	# compute the set of all edges
	edges = [ SortedSet{eltype(eltype(segments))}() for _ in 1:n ]
	for (a, b) in segments
		push!(edges[a], b)
		push!(edges[b], a)
	end
	# decomposes the graph as a set of loops
	loops = Vector{eltype(points)}[]
	for (a0, e) in pairs(edges)
		isempty(e) && continue
		a = a0; l = [a]
		while !isempty(e)
			b = first(e)
			delete!(edges[a], b)
			delete!(edges[b], a)
			(b == a0) && (length(l) > 1) && break
			push!(l, b)
			e = edges[b]
			a = b
		end
		push!(loops, points[l])
	end
	return PolygonXor{eltype(eltype(points))}(loops)
end

#««1 Higher-level functions
#««2 clip, offset

@inline clip(op, p::P, q::P) where{P<:PolygonXor} =
	P(clip(op, paths(p), paths(q), fill=:nonzero))
@inline clip(op, s::P...) where{P<:PolygonXor} = reduce((p,q)->clip(op, p,q), s)

@inline offset(s::PolygonXor{T}, r; kwargs...) where{T} =
	PolygonXor{T}(offset(paths(s), r; kwargs...))

@inline area(shape::PolygonXor) = sum(area.(paths(shape)))
@inline convex_hull(shape::PolygonXor{T}...) where{T} =
	PolygonXor{T}(convex_hull([vertices.(shape)...;]))

#««2 Stroke path
# # """
# #     draw(path, width; kwargs...)
# # 
# #     ends=:round|:square|:butt|:closed
# #     join=:round|:miter|:square
# # """
# # function draw(path::Path{2,T}, width::Real;
# # 		ends::Symbol = :round, join::Symbol = :round,
# # 		miter_limit::Float64 = 2.0, precision::Real = 0.2) where{T}
# # 	CT = clipper_type(T)
# # 	RT = clipper_rettype(T)
# # 	c = ClipperOffset(miter_limit, clipper_float(CT, precision))
# # 	println("join=$join, round=$round")
# # 	Clipper.add_path!(c, clipper_path(path),
# # 		JoinType(Val(join)), EndType(Val(ends)))
# # 	println("$(clipper_type(T)) $(CT(1.)); prec=$(Float64(CT(precision)))")
# # 	ret = clipper_unpath.(RT, Clipper.execute(c, clipper_float(CT, width)/2))
# # 	return PolyUnion(ret)
# # end
# # 
#««2 Minkowski sum
"""
    segment_xray(p, a, b)

Returns intersection abscissa for segments (p, p+(∞,0)) and (a,b),
or `nothing`.
"""
function segment_xray(p,a,b)#««
	(a[2] > b[2]) && ((a,b) = (b,a)) # guarantees yb ≥ ya
	(x,y) = p; (xa,ya) = a; (xb,yb) = b
	(ya > y) && return nothing
	(yb < y) && return nothing # now ya ≤ y ≤ yb
	if ya == yb # both are == y
		(u,v) = minmax(xa,xb)
		return (v < x) ? nothing : max(u,x)
	end
	# ya < y < yb
	xc =  (xa*(yb-y)+xb*(y-ya))/(yb-ya)
	return (xc ≥ x) ? xc : nothing
end#»»
"""
    polygon_xray(point, loop)

Returns the segment in `loop` intersecting the ray originating
from `point` in the ``(+∞,0)`` direction. The segment is returned as
a pair (destination point, x).
"""
function polygon_xray(point, loop)#««
	x = nothing; k = nothing
	b = last(loop)
	for (i, a) in pairs(loop)
		v = segment_xray(point, a, b)
		v == nothing && @goto next
		x == nothing && @goto found
		x < v && @goto next
		@label found
		x = v; k = i
		@label next
		b = a
	end
	return (k, x)
end#»»

"""
    connect_holes(s::PolygonXor)

Returns a representation of `s` as a disjoint union of pseudo-simple loops
(the holes of each polygon being joined to its perimeter via a short “cut”).
"""
function connect_holes(s::PolygonXor)
	poly_id = identify_polygons(s); n = length(poly_id)
	loops = [ [i] for (i,a) in pairs(poly_id) if a > 0 ]
	for (i, a) in pairs(poly_id); a < 0 && push!(loops[-a], i); end
	# loops[i] is (perimeter, hole1, hole2, ...)
	
	newpaths = [ copy(paths(s)[first(l)]) for l in loops ]
	for ((_, holes...), newpath) in zip(loops, newpaths)
		xmax = [ findmax(paths(s)[h]) for h in holes ]
		for i in sort(eachindex(holes); by=i->xmax[i][1], rev=true)
			h = holes[i]; hole = paths(s)[h]
			(p, j) = xmax[i] # j = index, p = xmax point
			(k, x) = polygon_xray(p, newpath)
			q = (x, p[2])
			(q ≠ newpath[k]) && insert!(newpath, k, q)
			# the hole path starts at point #j, so j:end followed by start:j
			splice!(newpath, k+1:k, [hole[j:end];hole[1:j];[q]])
		end
# 		println("# newpath ($(length(newpath))):")
# 		for p in newpath; println("$(p[1]+.2rand())\t$(p[2]+.2rand())"); end
	end
	# this is *not* a PolygonXor, because of all the degeneracies
	# rather, it must be converted back to that format with a Clipper call
	return newpaths
end

function minkowski_sum(m1::PolygonXor, m2::PolygonXor)#««
	m1c = connect_holes(m1) # vector of Paths
	m2c = connect_holes(m2) # idem
	result = nothing
	for p1 in m1c, p2 in m2c
		# vector of paths
		s = fromc(Clipper.minkowski_sum(toc(p1), toc(p2)))
		s = PolygonXor(simplify(s; fill=:nonzero))
		result = (result == nothing) ? s : clip(:union, result, s);

		# fill holes:
		a1 = first(p1); a2 = first(p2)
		result = clip(:union, result,
			PolygonXor([b1+a2 for b1 in p1]),
			PolygonXor([b2+a1 for b2 in p2]))
	end
	return result
end#»»

#««1 Intersections (2d)

struct HalfPlane{T<:Real}
	# equation a*x+b = 0
	a::SVector{2,T}
	b::T
end
@inline (h::HalfPlane)(v::AbstractVector) = dot(h.a, v) + h.b

function Base.intersect(halfplane::HalfPlane,
		path::AbstractVector{<:StaticVector{2}})
	newpath = similar(path, 0)
	n = length(path)
	s = halfplane.(path) # vector of signs
	for i in 1:n
		j = i+1; (j > n) && (j = 1)
		(si, sj) = (s[i], s[j])
		si >= 0 && push!(newpath, path[i])
		if si*sj < 0
			newpoint = (s[j]*path[i]-s[i]*path[j])/(s[j]-s[i])
			(isempty(newpath) || last(newpath) ≠ newpoint) && push!(newpath, newpoint)
		end
	end
	return newpath
end

@inline function bound(s::PolygonXor)
	r = maximum(norm(v, Inf) for v in vertices(s))
	return r + one(r)
end

@inline function bounding_square(s::PolygonXor)
	r = bound(s)
	return [SA[r,r], SA[-r,r], SA[-r,-r], SA[r,-r]]
end

@inline function Base.intersect(halfplane::HalfPlane, s::PolygonXor)
	c = intersect(halfplane, bounding_square(s))
	return clip(:intersection, PolygonXor{coordtype(s)}(c), s)
end

# Path extrusion««1
# triangulate_between: triangulate between two parallel paths««2
"""
		triangulate_between(poly1, poly2, start1, start2)

Given two polygons `poly1` and `poly2`, both of them represented as a
vector of paths, and produced as offsets from a common path,
find a triangulation for the region between the two polygons.

This functions returns a pair `(triangulation, edge)`, where:

 - the triangulation is a vector of triples of integers,
where each point is represented by its index. Indices in `poly1` start at
value `start1`, and in `poly2` at `start2`.

 - the edge is a pair `(lastidx1, lastidx2)` corresponding to the last
	 points visited on each polygon. (this will be useful for closing the
	 extrusion).

"""
function triangulate_between(poly1, poly2, start1=1, start2=1)
	Big = typemax(eltype(eltype(eltype(poly1))))
	triangles = NTuple{3,Int}[]
	# head is the marker of current leading edge
	# headpoint[i] is the point marked to by head[i]
	# headidx is the new index for this marked point
	# status[i][j] is the number of last used point in j-th path of i-th poly
	head = [(1,1), (1,1)]
	headpoint = [poly1[1][1], poly2[1][1]]
	headidx = [start1, start2]
	status = zeros.(Int,length.((poly1, poly2)))
	# so far we used exactly one point on each side:
	status[1][1] = status[2][1] = 1

	# we need a way to convert (poly, path, index) to integer index««
	function first_indices(start::Int, l::Vector{Int})::Vector{Int}
		f = zeros.(Int, length(l))
		f[1] = start
		for i in 1:length(l)-1
			@inbounds f[i+1] = f[i] + l[i]
		end
		f
	end
	# firstindex[poly][path] is the first index for this path
	# firstindex[1][1] = start1
	# firstindex[1][2] = start1 + len(poly1[1]) etc.
	firstindex = (first_indices(start1, length.(poly1)),
								first_indices(start2, length.(poly2)))
	newindex(poly::Int, path::Int, index::Int)::Int =
		firstindex[poly][path] + index - 1
#»»
	# computing diagonal distances to find the smallest one:««
	distance(pt, path, i) =
		i > length(path) ? Big : distance²(pt, path[i])

	closest(pt, poly, status) =
		findmin([distance(pt, poly[i], status[i]+1) for i in eachindex(poly)])
#»»

	while true
		d1, i1 = closest(headpoint[2], poly1, status[1])
		d2, i2 = closest(headpoint[1], poly2, status[2])
		# if no more points are left, we return:
		(d1 == d2 == Big) && break

		if d1 < d2 # we append a point from poly1
			# add the triangle: head1, head2, newpoint
			s = status[1][i1] += 1
			newidx = newindex(1, i1, s)
			push!(triangles, (headidx[1], headidx[2], newidx))
			# update head1 to point to new point
			headidx[1] = newidx
			head[1] = (i1, s)
			headpoint[1] = poly1[i1][s]
		else
			# add the triangle: head1, head2, newpoint
			s = status[2][i2] += 1
			newidx = newindex(2, i2, s)
			push!(triangles, (headidx[1], headidx[2], newidx))
			# update head1 to point to new point
			headidx[2] = newidx
			head[2] = (i2, s)
			headpoint[2] = poly2[i2][s]
		end
	end
	(triangles, (headidx[1], headidx[2]))
end#»»
# path_extrude««
"""
		path_extrude(path, poly, options...)

Extrudes the given polygon (a path of points forming a simple loop)
along the given path. Both arguments are provided as a
`Vector{SVector{2}}`.

Returns a (points, triangulation) pair.
"""
function path_extrude(path::Path{2}, poly::Path{2};
		join=:round, closed=true, miter_limit=2.0, precision=0.2)
	# in kwargs: ends = closed ? :fill : :butt
	N = length(poly)
	# offset_path is a vector of vector of paths
	@assert closed == true "Open-path extrusion is currently not implemented by ClipperLib"
	offset_path = offset([path], [pt[1] for pt in poly ];
		join, miter_limit, ends=closed ? :fill : :single)
	new_points = SVector{3,eltype(eltype(eltype(offset_path)))}[]
	first_face = Int[]; last_ff = 1
	for (a, paths) in zip(poly, offset_path)
		push!(first_face, last_ff)
		for p in paths
			pxyz = [SA[b[1], b[2], a[2]] for b in p]
			new_points = [new_points; pxyz]
			last_ff+= length(p)
		end
	end
	# new_points is a flat list of all 3d points produced
# 	new_points = [[
# 		[ SA[[pt[1], pt[2], poly[i][2]]] for pt in [p...;] ]
# 		for (i, p) in pairs(offset_path)
# 	]...;]

	# first index for each path
# 	first_face = cumsum([1; # initial
# 		map(p->sum(length.(p)), offset_path)])
# # 	println("first_face=$first_face")

	triangles = map(1:N) do i
		i1 = mod1(i+1, N)
		triangulate_between(offset_path[i], offset_path[i1],
			first_face[i], first_face[i1])
		# XXX keep the last edge for closing the poly
	end
	# this completes the set of triangles for the tube:
	tube_triangles = vcat([ t[1] for t in triangles ]...)
	last_face = [ t[2][1] for t in triangles ]
# 	println("last_face=$last_face")
	# here we decide if it is closed or open
	# if open, triangulate the two facets
	# if closed, join them together
	if closed
		more_triangles = vcat(map(1:N) do i
			j = (i%N)+1
			[ SA[first_face[i], last_face[i], first_face[j]],
				SA[first_face[j], last_face[i], last_face[j]] ]
		end...)
# 		println("more_triangles=$more_triangles")
		tube_triangles = [ tube_triangles; more_triangles ]
	else
	# TODO: triangulate the surface
	# or, for now, close with two non-triangular facets...
		more_triangles = [ reverse(first_face), last_face ]
# 		println("more_triangles=$more_triangles")
	end
	return (new_points, reverse.(tube_triangles))
end#»»
# Exports««1

# export Path
# export PolygonXor
#»»1
end

