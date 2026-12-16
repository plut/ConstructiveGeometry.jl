isdefined(@__MODULE__, :SpatialSorting) || include("SpatialSorting.jl")
"""   PlanarGeometry

Basic shared functions of planar geometry.
"""
module PlanarGeometry
using ..SpatialSorting
using StaticArrays
using FixedPointNumbers

#««1 Wide multiplication
"""    wide_mul(x, y)

Computes the product, widening the type if needed (for integer-based types)."""
@inline wide_mul(x::T, y::T) where{T<:Integer} = widen(x) * widen(y)
@inline wide_mul(x::T, y::T) where{T<:AbstractFloat} = x*y
@inline wide_mul(x::T, y::T) where{T<:Rational} = x*y
@inline function wide_mul(x::Fixed{T,M}, y::Fixed{T,N}) where{T<:Integer, M, N}
	W = widen(T)
	reinterpret(Fixed{W,M+N}, W(reinterpret(T, x)) * W(reinterpret(T, y)))
end
@inline wide_div(a::Integer, b::Integer) = div(a, b, RoundNearest)
@inline wide_div(a::AbstractFloat, b::AbstractFloat) = a / b
@inline function wide_div(a::Fixed{T,M}, b::Fixed{U,N}) where{T,U,M,N}
	W = promote_type(T,U)
	reinterpret(Fixed{W,M-N},
		div(W(reinterpret(a)), W(reinterpret(b)), RoundNearest))
end

#««1 PowerOfTwo
struct PowerOfTwo{T} <: Real
	log::T
end
const Two = PowerOfTwo(1)
Base.log2(::PowerOfTwo{Val{N}}) where{N} = N
Base.log2(ε::PowerOfTwo{<:Integer}) = ε.log
# Julia evaluates negative literal powers via inv, e.g. Two^-16.
Base.inv(a::PowerOfTwo) = PowerOfTwo(-log2(a))
(T::Type{<:Integer})(ε::PowerOfTwo) = one(T) << log2(ε)
(::Type{Fixed{T,N}})(ε::PowerOfTwo) where{T,N} =
	reinterpret(Fixed{T,N}, T(ε << Val(N)))
(T::Type{<:AbstractFloat})(ε::PowerOfTwo) = ldexp(one(T), log2(ε))

Base.promote_rule(::Type{<:PowerOfTwo},
	T::Type{<:Union{AbstractFloat,Integer,Fixed}}) = T

Base.:(<<)(::PowerOfTwo{Val{N}}, ::Val{S}) where{N,S} =
	PowerOfTwo(Val(N+S))
Base.:(<<)(ε::PowerOfTwo{<:Integer}, ::Val{S}) where{S} =
	PowerOfTwo(log2(ε) + S)

Base.:*(::PowerOfTwo{Val{M}}, ::PowerOfTwo{Val{N}}) where{M,N} =
	PowerOfTwo(Val(M+N))
Base.:*(a::PowerOfTwo, b::PowerOfTwo) = PowerOfTwo(log2(a) + log2(b))
Base.:*(a::PowerOfTwo, x::Integer) = x << log2(a)
Base.:*(a::PowerOfTwo, x::Fixed) = reinterpret(typeof(x), a * reinterpret(x))
Base.:*(a::PowerOfTwo, x::AbstractFloat) = ldexp(x, log2(a))
Base.:*(x::Union{Integer,Fixed,AbstractFloat}, a::PowerOfTwo) = a*x
Base.:^(a::PowerOfTwo, n::Integer) = PowerOfTwo(log2(a)*n)

#««1 Planar primitives

"det2([T,] u, v): two-dimensional determinant of vectors u, v"
@inline det2(u, v) = wide_mul(u[1], v[2]) - wide_mul(u[2], v[1])
#  @inline det2(T::Type{<:Number}, u, v) =
#  	det2(convert.(T, (u[1], u[2])), convert.(T, (v[1], v[2])))
"det2(a,b,c): two-dimensional determinant of vectors (ab⃗), (ac⃗)"
@inline det2(a, b, c) = det2(b .- a, c .- a)
#  @inline det2(T::Type{<:Number}, a, b, c) =
#  	det2(convert.(T, (a[1], a[2])), convert.(T, (b[1], b[2])),
#  		convert.(T, (c[1], c[2])))

"wide_cross(u, v): cross-product, with wide_mul output type."
@inline wide_cross(u, v) = SVector(
	wide_mul(u[2], v[3]) - wide_mul(u[3], v[2]),
	wide_mul(u[3], v[1]) - wide_mul(u[1], v[3]),
	wide_mul(u[1], v[2]) - wide_mul(u[2], v[1]))
"wide_norm(u): ‖u‖₂², with wide_mul output type."
@inline wide_dot(u, v) = mapreduce(wide_mul, +, u, v)
@inline wide_norm(u) = sum(x->wide_mul(x, x), u)

@inline function assert_finite(p, d)
	if length(p) ≠ d
		throw(DimensionMismatch("Needs $(d)d points; got length(p) = $(length(p))"))
	end
	if !all(isfinite, p)
		throw(ArgumentError("Points must have finite coordinates: $p"))
	end
	true
end

"""    uniquesort!(list; by=identity)

Equivalent to unique!(sort!(list)).
"""
function uniquesort!(list; by=identity)
	sort!(list; by)
	isempty(list) && return list
	start = firstindex(list)
	previous = by(list[start])
	@inbounds for j in (start+1):lastindex(list)
		current = by(list[j])
		isequal(current, previous) && continue
		# start a new section:
		start+= 1
		list[start] = list[j]
		previous = current
	end
	return resize!(list, start + 1 - firstindex(list))
end

"""    orient_snap(d, p, q)
Snap test for almost-collinear vectors.
Cancellation in `p - q` can leave a residual on the scale of
`eps(T) * (abs(p) + abs(q))`. The factor 8 allows for rounding the
coordinate differences, products and subtraction. Exact types bypass it."""
@inline orient_snap(d::Union{Fixed,Integer,Rational}, _, _) = d
@inline orient_snap(d::T, p, q) where{T<:AbstractFloat} =
	abs(d) ≤ 8*eps(T)*(abs(p) + abs(q)) ? zero(T) : d
"""    orient2(a, b, c)

Signed double area of (a, b, c), positive for counterclockwise order.
For floating inputs, `orient_snap` treats near-cancellation as collinearity.
Use `BasicGeometry.orient2` when the sign must be resolved exactly.
"""
@inline function orient2(a, b, c)
	u = (b[1]-a[1], b[2]-a[2])
	v = (c[1]-a[1], c[2]-a[2])
	p = wide_mul(u[1], v[2])
	q = wide_mul(u[2], v[1])
	orient_snap(p-q, p, q)
end

#««1 2d functions
"""    signed_area(polygon)

Computes **twice** the signed area inside a polygon.
"""
function signed_area(polygon)
	length(polygon) < 3 && return zero(eltype(eltype(polygon)))
	a = first(polygon)
	vectors = (b .- a for b in Iterators.drop(polygon, 1))
	sum(det2(u, v) for (u, v) in zip(vectors, Iterators.drop(vectors, 1)))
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
		iszero(d) &&
			(min(a[1], b[1]) ≤ point[1] ≤ max(a[1], b[1])) &&
			(min(a[2], b[2]) ≤ point[2] ≤ max(a[2], b[2])) && return 0
		if (a[2] > point[2]) ≠ (b[2] > point[2])
			((d > 0) == (b[2] > a[2])) && (inside = -inside)
		end
		a = b
	end
	return inside
end
"""    loop_hierarchy(paths)

FIXME: move this to 2d geometry module.

Given simple pairwise non-intersecting loops, return the tree structure
formed by those loops, as a list of (loop) -> (next enclosing loop).

The algorithm here is O(n²); this could be lowered by O(n log n) by first
sorting the loops by area, but this would be efficient only in the case
of deeply nested loops, which is quite unlikely.
"""
loop_hierarchy(paths) = loop_hierarchy(Int, paths)
function loop_hierarchy(::Type{J}, paths) where{J<:Integer}
	n = J(length(paths))
	parent = zeros(J, n)
	areas = abs.(signed_area.(paths))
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
				parent[i] = j
				best = areas[j]
			end
		end
	end
	return parent
end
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
"""    convex_hull_list(points)
Returns the convex hull of the points, as a list of their indices.
The hull is given in ccw order, starting at the first point in lex ordering.
Loop is implicit.

The algorithm used is Andrew's monotone chain.
"""
function convex_hull_list(points)
#  	all(assert_finite.(points, 2))
	order = uniquesort!(collect(eachindex(points));
		by = i->(points[i][1], points[i][2])) # lex ordering
	# if we don't have enough points, the convex hull is trivial:
	length(order) ≤ 2 && return order
	# only the extreme points can belong to both chains, so this is the
	# bound (not 2*length(order)):
	hull = sizehint!(Int[], length(order) + 1)
	for i in order
		while (length(hull) ≥ 2) &&
				(orient2(points[hull[end-1]], points[hull[end]], points[i]) ≤ 0)
			pop!(hull)
		end
		push!(hull, i)
	end
	lower = length(hull)
	for i in Iterators.drop(Iterators.reverse(order), 1)
		while (length(hull) > lower) &&
				(orient2(points[hull[end-1]], points[hull[end]], points[i]) ≤ 0)
			pop!(hull)
		end
		push!(hull, i)
	end
	pop!(hull) # the starting vertex is there twice
	return hull
end
#««1 3d functions
"""    project2d(axis, vector)

Given an axis ±1,2,3 computed by `main_axis`, computes
a faithful, orientation-preserving projection of the `vector`
as a normal to the axis, given by selecting the two other coordinates.
"""
function project2d(axis, vec)
	# orientation-preserving projection:
	axis == 1 && return (vec[2], vec[3])
	axis == 2 && return (vec[3], vec[1])
	axis == 3 && return (vec[1], vec[2])
	axis ==-1 && return (vec[3], vec[2])
	axis ==-2 && return (vec[1], vec[3])
	axis ==-3 && return (vec[2], vec[1])
	throw(ArgumentError("Axis must be in ±1, ±2, ±3; got $axis"))
end
"""    main_proj_coordinates(direction)
Computes the 2 coordinates for projecting closest to the provided `direction`,
while remaining orientation-preserving.
"""
@inline function main_proj_coordinates(direction)
	(a1, a2, a3) = abs.(direction)
	if a1 ≥ a2
		if a1 ≥ a3
			return direction[1] > 0 ? (2,3) : (3,2)
		end
	elseif a2 > a3 # and a2 ≥ a1
		return direction[2] > 0 ? (3,1) : (1,3)
	end
	return direction[3] > 0 ? (1,2) : (2,1)
end

"""    face_normal_approx(points)

Approximate normal direction of the face defined by the points.
Exact direction would require a least-squares fit.
Instead, this picks the normal of the largest triangle
which starts at the first point.
"""
function face_normal_approx(points)
	base = first(points)
	diffs = (p .- base for p in points)
	u = argmax(wide_norm, diffs)
	# we should take a L² norm, but this would require *another* widening.
	# Instead we use a L¹ norm:
	n = argmax(w->sum(abs.(w)), (wide_cross(u, v) for v in diffs))
	return n
end

"""    best_fit_plane(points)

(centroid, normal vector) of best fit plane (L²) through the points.
"""
function best_fit_plane(points)
	centroid = sum(points) / length(points)
	covariance = sum(points) do p
		x, y, z = p - centroid
		SHermitianCompact{3}(SA[x*x, x*y, x*z, y*y, y*z, z*z])
	end
	normal = eigen(covariance).vectors[:, 1]
	return centroid, normal
end

"""    triangulate_convex_face(points; direction=nothing)

Triangulates a coplanar, convex face of 3d points,
given in any order.
Returns triples of labels of points, as provided by the `label` kw arg.
"""
function triangulate_convex_face(points; direction=nothing)
#  	if length(label) ≠ length(points)
#  		throw(DimensionMismatch("Number of labels ($(length(label))) must match number of points ($(length(points))"))
#  	end
	faces = NTuple{3, Int}[]
	(length(points) < 3) && return faces
	dir = something(direction, face_normal_approx(points))
	all(iszero, dir) && return faces

	i, j = main_proj_coordinates(dir)
	hull = convex_hull_list([SA[p[i], p[j]] for p in points])

	append!(faces, (hull[1], hull[k], hull[k+1]) for k in 2:length(hull)-1)
	return faces # a no-op but more readable
end
# »»1
end # module PlanarGeometry
