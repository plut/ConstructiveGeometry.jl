"""
    Shapes

A module encapsulating types and methods for bidimensional shapes.

Exported types: `PolygonXor`

Useful functions:
"""
module Shapes

using LinearAlgebra
using StaticArrays
using FixedPointNumbers
using FastClosures
include("LibTriangle.jl"); using .LibTriangle
using DataStructures # SortedSet
import Clipper


norm²(x) = x[1]*x[1]+x[2]*x[2]
distance²(x,y) = norm²(x-y)
Path{D,T} = Vector{SVector{D,T}}
# @inline det(u::StaticVector{2}, v::StaticVector{2}) =
# 	@inbounds u[1]*v[2]-u[2]*v[1]
# @inline det(p::StaticVector{2}, q::StaticVector{2}, r::StaticVector{2}) =
# 	det(q-p, r-p)

# Clipper types and constants««1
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
# conversions««2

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
# Wrappers for Clipper calls««1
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

# Clipper calls on Path values««1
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

# # convex hull of 2d points (monotone chain)««1
# # this is the version using MiniQhull: #««
# # convex_hull(points::AbstractVector{<:AnyVec(2)}) =
# #		# Delaunay triangulation:
# #		let T = MiniQhull.delaunay([p[i] for i in 1:2, p in points]),
# #				N = length(points),
# #				M = zeros(Bool, N, N) # ⚠ memory O(N²)
# #		# mark all edges:
# #		for (a,b,c) in eachcol(T)
# #			b1 = points[b] - points[a]
# #			c1 = points[c] - points[a]
# #			d = b1[1]*c1[2] - b1[2]*c1[1] # determinant === orientation of triangle
# #			if d < 0
# #				M[a,b] = M[b,c] = M[c,a] = true
# #			else
# #				M[b,a] = M[c,b] = M[a,c] = true
# #			end
# #		end
# #		# list of remaining edges (retrograde oriented)
# #		L= sort([(i,j) for i in 1:N, j in 1:N if M[i,j] && ! M[j,i]], by=v->v[1])
# #		next(i) = L[searchsorted(L, i, by=y->y[1])][1][2]
# #		R = zeros(Int, length(L))
# #		R[1:2] .= L[1] # initialize with first edge
# #		for i in 3:length(R)
# #			R[i] = next(R[i-1])
# #		end
# #		# returns in retrograde ordering (OpenSCAD convention):
# #		points[R]
# # end#»»
# """
#     convex_hull_list(points)
# 
# Returns the convex hull of the points, as a list of indexes (in direct
# order, starting at a reproducible index in the list of points).
# """
# function convex_hull_list(points::AbstractVector{<:StaticVector{2}})
# 	list = Int[]
# 	length(points) ≤ 2 && return points
# 	p = sortperm(points) # lex by x then y
# 	k = 1
# 	pdet = @closure (i,j,k) -> begin
# 		qi = points[i]; qj = points[j]; qk = points[k]
# 		vij = qj-qi; vik = qk-qi
# 		return vij[2]*vik[1]-vij[1]*vik[2]
# 	end
# 	for i in p # lower hull
# 		while length(list) ≥ 2 && pdet(list[end-1], list[end], i) ≥ 0
# 			pop!(list)
# 		end
# 		push!(list, i)
# 	end
# 	t = length(list)
# 	for i in reverse(p) # upper hull
# 		while length(list) ≥ t+1 && pdet(list[end-1], list[end], i) ≥ 0
# 			pop!(list)
# 		end
# 		push!(list, i)
# 	end
# 	pop!(list) # remove loop
# 	return list
# end
# """
#     convex_hull([vector of 2d points])
# 
# Returns the convex hull (as a vector of 2d points, ordered in direct
# order).
# """
# @inline convex_hull(points::AbstractVector{<:StaticVector{2}}) =
# 	points[convex_hull_list(points)]
# Draw path««1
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
# PolygonXor««1
"""
    PolygonXor{T}(polygon...)
    PolygonXor{T}([points], [points]...)

Exclusive union of several polygons.
(This may be used to represent either the disjoint union of several polygons,
or a polygon with holes, etc.)
"""
struct PolygonXor{T}
	paths::Vector{Vector{SVector{2,T}}}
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
@inline vertices(p::PolygonXor) = reduce(vcat, paths(p))
@inline simplify(p::P; fill=:nonzero) where{P<:PolygonXor} =
	P(simplify(paths(p); fill))

"""
    loops(::PolygonXor)

Returns the lists of indexes for each loop.
Perimeters are oriented ↺ and holes ↻.
"""
function loops(p::PolygonXor)
	firstindex = zeros(Int, length(p.paths))
	firstindex[1] = 0
	for i in 1:length(p.paths)-1
		firstindex[i+1] = firstindex[i] + length(p.paths[i])
	end
	return [firstindex[i]+1 : firstindex[i] + length(p.paths[i])
		for i in eachindex(p.paths)]
end

"""
    identify_polygons(s::PolygonXor)

Given a `PolygonXor` defined as the exclusive union of polygons and holes,
returns a vector mapping individual polygons of `s` to:
 - positive indices 1, 2, 3... for the exterior polygons of `s`;
 - negative indices for the holes, indicating in which perimeter polygon is the corresponding hole.
"""
function identify_polygons(s::PolygonXor)
	n = length(paths(s))
	m = [ point_in_polygon(first(p), q) for p in paths(s), q in paths(s) ]
	index = zeros(Int, n)
	hole = zeros(Int, n)
	c = 0 # number of connected components
	for i in 1:n
		# If this is a hole, then it will be inside another contour.
		k = findfirst(m[i,:] .== :inside)
		if k == nothing
			index[i] = (c+= 1)
		else
			hole[i] = k
		end
	end
	for i in 1:n
		if hole[i] > 0
			index[i] = -index[hole[i]]
		end
	end
	return index
end

@inline clip(op, p::P, q::P) where{P<:PolygonXor} =
	P(clip(op, paths(p), paths(q), fill=:nonzero))
@inline clip(op, s::P...) where{P<:PolygonXor} = reduce((p,q)->clip(op, p,q), s)

@inline offset(s::PolygonXor{T}, r; kwargs...) where{T} =
	PolygonXor{T}(offset(paths(s), r; kwargs...))

@inline area(shape::PolygonXor) = sum(area.(paths(shape)))
@inline convex_hull(shape::PolygonXor{T}...) where{T} =
	PolygonXor{T}(convex_hull([vertices.(shape)...;]))

# Minkowski sum of polygons and their unions ««1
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
function connect_holes(s::PolygonXor)#««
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
end#»»

function minkowski_sum(m1::PolygonXor, m2::PolygonXor)#««
	m1c = connect_holes(m1) # vector of Paths
	m2c = connect_holes(m2) # idem
	result = nothing
	for p1 in m1c, p2 in m2c
		# vector of paths
		s = fromc(Clipper.minkowski_sum(toc(p1), toc(p2), true))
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

# Triangulation and reconstruction from triangle««1
"""
    interior_point(poly)

Return an interior point of a simple polygon. The centroid of an interior
triangle provides a hole seed for either winding, including concave loops.
"""
function interior_point(poly)
	@assert length(poly) ≥ 3
	for (i,j,k) in triangulate(poly)
		a,b,c = (SVector{2,Float64}(poly[h]) for h in (i,j,k))
		p = a + (b-a)/3 + (c-a)/3
		# Check the rounded centroid in its triangle at the input precision.
		s = (cross(b-a,p-a), cross(c-b,p-b), cross(a-c,p-c))
		(minimum(s) > 0 || maximum(s) < 0) && return p
	end
	throw(ArgumentError("no representable interior point for polygon"))
end

"""Legacy spelling for `interior_point(poly)`. Either winding is accepted."""
@inline point_in_polygon(poly; orientation=nothing) = interior_point(poly)

# triangulates a simple loop
function triangulate(v::AbstractVector{<:SVector{2,<:Real}})
	triangles = LibTriangle.triangulation(v, [],
		[((i,i+1) for i in 1:length(v)-1)...; (length(v), 1)];
		reverse = !orientation(v))
# 	tri = basic_triangulation(
# 		Matrix{Float64}([transpose.(v)...;]),
# 		collect(1:length(v)))
# 	return orientation(v) ? [ (t[1], t[2], t[3]) for t in tri ] :
# 	 [(t[1], t[3], t[2]) for t in tri ]
end
function triangulate(m::PolygonXor)#««
# 	v = vertices(m)
	id = identify_polygons(m)
# 	edges = Matrix{Int}(undef, sum(length.(paths(m))), 2)
	tri = NTuple{3,Int}[]
	peri = loops(m)
	# triangulate each loop separately
	for (l, k) in pairs(id)
		k > 0 || continue
		# l is outer loop, h is list of holes
		h = filter((@closure j->id[j] == -k), eachindex(id))
		holes = [interior_point(p) for p in paths(m)[h]]
		push!(h, l) # source contour index, independent of the component number
		plist = paths(m)[h]
		edges = Vector{NTuple{2,Int}}(undef, sum(length.(plist)))
		c = 0
		labels = [peri[h]...;]
		for p in plist
			n = length(p)
			for i in 1:n-1
				edges[c+i] = (c+i, c+i+1)
# 				edges[c+i] = (labels[c+i], labels[c+i+1])
			end
				edges[c+n] = (c+n, c+1)
# 				edges[c+n] = (labels[c+n], labels[c+1])
			c+= n
		end
		t1 = LibTriangle.triangulation([plist...;], [], edges, [], holes)
		append!(tri, (labels[t[1]], labels[t[2]], labels[t[3]]) for t in t1)
# 		push!(tri, LibTriangle.triangulation([plist...;], labels, edges, [], holes)...)
	end
	return tri
end#»»
# reconstruction from triangles
# this is used by 3d->2d projection:
function PolygonXor{T}(points::AbstractVector{<:SVector{2}},
	faces::AbstractVector{<:Tuple{<:Integer,<:Integer,<:Integer}}) where{T}
	v=[PolygonXor{T}([points[f[1]], points[f[2]], points[f[3]]]) for f in faces ]
	return clip(:union, v...)
end

# this is used by 3d->2d slicing:
function glue_segments(points::AbstractVector, segments)
	n = length(points)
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
		a = a0; path = [points[a]]
		while !isempty(e)
			b = first(e)
			delete!(edges[a], b)
			delete!(edges[b], a)
			b == a0 && break
			# Adjacent mesh edges can round to the same plane intersection.
			points[b] != last(path) && push!(path, points[b])
			e = edges[b]
			a = b
		end
		length(path) > 1 && last(path) == first(path) && pop!(path)
		length(path) >= 3 && push!(loops, path)
	end
	return PolygonXor{eltype(eltype(points))}(loops)
end

# Intersections (2d)««1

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
end

