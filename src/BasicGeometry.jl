"""Shared determinants, planar hulls and face projections."""
module BasicGeometry

using LinearAlgebra
using StaticArrays
import Triangulate

"""Check dimension and finiteness. Return true for a valid point."""
@inline function assert_finite(p, d)
	length(p) == d || throw(DimensionMismatch(
		"needs $(d)d points; got length(p) = $(length(p))"))
	all(isfinite, p) || throw(ArgumentError("nonfinite point: $p"))
	return true
end

"""Signed determinant of two vectors, or of the edges from a to b and c.
An explicit working type converts coordinates before subtraction."""
@inline det2(u, v) = u[1]*v[2] - u[2]*v[1]
@inline det2(a, b, c) = det2(SA[b[1]-a[1], b[2]-a[2]],
	SA[c[1]-a[1], c[2]-a[2]])
@inline xy(T, p) = SVector{2,T}(p[1], p[2])
@inline det2(::Type{T}, u, v) where T = det2(xy(T, u), xy(T, v))
@inline det2(::Type{T}, a, b, c) where T =
	det2(xy(T, b)-xy(T, a), xy(T, c)-xy(T, a))

"""Signed Float64 determinant of three finite points (+ for CCW).
A cancellation filter accepts unambiguous floating results immediately.
The fallback obtains the sign from the exact inputs. If the determinant
underflows Float64, return its sign times the least positive Float64."""
@inline function orient2(a, b, c)
	T = promote_type(eltype(a), eltype(b), eltype(c))
	if T <: Union{Float16,Float32,Float64} &&
			all(p -> eltype(p) <: AbstractFloat, (a, b, c))
		u, v = xy(Float64, b)-xy(Float64, a), xy(Float64, c)-xy(Float64, a)
		p, q = u[1]*v[2], u[2]*v[1]
		d, scale = p-q, abs(p)+abs(q)
		# Bound cancellation using |p| + |q|. Eight epsilons leave room
		# for rounding the differences, products and final subtraction.
		# Below that scale (or near underflow), use the exact sign.
		if isfinite(scale) && abs(d) > max(floatmin(Float64), 8eps()*scale)
			return d
		end
		# Axis-aligned exact zeros are frequent in polygon data.
		if (iszero(u[1]) || iszero(v[2])) && (iszero(u[2]) || iszero(v[1]))
			return 0.0
		end
	elseif T <: Integer
		# Two differences of 62-bit coordinates and their cross product
		# fit in Int128, including the final subtraction.
		if T <: Union{Int8,UInt8,Int16,UInt16,Int32,UInt32} || (isbitstype(T) && all(
				p -> all(x -> -(Int128(1)<<60) <= x <= Int128(1)<<60,
					(p[1], p[2])), (a, b, c)))
			return Float64(det2(Int128, a, b, c))
		end
	end
	exact = det2(Rational{BigInt}, a, b, c)
	d = Float64(exact)
	return iszero(d) && !iszero(exact) ? copysign(nextfloat(0.), d) : d
end

"""Intersection of the infinite lines through a,b and c,d. The points
use vector arithmetic in their coordinate type. A zero denominator
(parallel or coincident lines, or a zero direction) has no unique answer."""
function line_intersection(a, b, c, d)
	u, v = b-a, d-c
	den = det2(u, v)
	iszero(den) && throw(ArgumentError("lines have no unique intersection"))
	return a + (det2(c-a, v)/den)*u
end

"""Signed index of the largest component of a finite nonzero 3D normal.
Ties prefer the first axis."""
function main_axis(n)
	assert_finite(n, 3)
	x, y, z = abs(n[1]), abs(n[2]), abs(n[3])
	i = x >= y && x >= z ? 1 : y >= z ? 2 : 3
	iszero(n[i]) && throw(ArgumentError("normal must be nonzero"))
	return n[i] > 0 ? i : -i
end

"""Drop the given signed axis, preserving orientation about that axis."""
@inline function project2d(axis, p)
	length(p) == 3 || throw(DimensionMismatch("expected a 3D point"))
	axis ==  1 && return (p[2], p[3])
	axis ==  2 && return (p[3], p[1])
	axis ==  3 && return (p[1], p[2])
	axis == -1 && return (p[3], p[2])
	axis == -2 && return (p[1], p[3])
	axis == -3 && return (p[2], p[1])
	throw(ArgumentError("axis must be one of ±1, ±2, ±3"))
end
@inline project2d(axis, p::StaticVector{3}) =
	SVector{2}(project2d(axis, Tuple(p)))

"""Stable sort by key, retaining the first representative of each key."""
function uniquesort!(a; by=identity)
	sort!(a; by)
	isempty(a) && return a
	k = firstindex(a)
	prev = by(a[k])
	for i in k+1:lastindex(a)
		key = by(a[i])
		if !isequal(prev, key)
			k += 1
			a[k] = a[i]
			prev = key
		end
	end
	return resize!(a, k-firstindex(a)+1)
end

# Signed zero denotes the same location in either coordinate.
@inline coordkey(x) = iszero(x) ? zero(x) : x
@inline pointkey(p) = (coordkey(p[1]), coordkey(p[2]))

"""
	convex_hull_list(points, I=Int)

Indices of extreme vertices, counterclockwise from the lexicographically
least point. Keep the first index at a repeated location and discard
collinear interior points. Andrew's monotone chain sorts once and makes
two linear stack scans. Each index must fit the supplied integer type.
"""
function convex_hull_list(points, ::Type{I}=Int) where {I<:Integer}
	all(p -> assert_finite(p, 2), points)
	order = uniquesort!(collect(I, eachindex(points));
		by=i -> pointkey(points[i]))
	length(order) <= 2 && return order
	hull = sizehint!(I[], length(order)+1)
	for i in order
		while length(hull) >= 2 &&
				orient2(points[hull[end-1]], points[hull[end]], points[i]) <= 0
			pop!(hull)
		end
		push!(hull, i)
	end
	lower = length(hull)
	for j in length(order)-1:-1:1
		i = order[j]
		while length(hull) > lower &&
				orient2(points[hull[end-1]], points[hull[end]], points[i]) <= 0
			pop!(hull)
		end
		push!(hull, i)
	end
	pop!(hull)
	return hull
end

"""Fit a plane by principal component analysis (orthogonal least squares).
The eigenvector of the centered covariance with least eigenvalue
minimizes the sum of squared orthogonal distances. Its sign is arbitrary.
For collinear inputs the minimizing plane is nonunique."""
function plane_normal(points)
	length(points) >= 3 || throw(ArgumentError("need at least three points"))
	all(p -> assert_finite(p, 3), points)
	a = SVector{3,Float64}(first(points))
	offset(p) = SVector{3,Float64}(p)-a
	scale = maximum(p -> maximum(abs, offset(p)), points)
	iszero(scale) && throw(ArgumentError("all points coincide"))
	delta(p) = offset(p)/scale
	center = sum(delta, points)/length(points)
	cov = sum(points) do p
		v = delta(p)-center
		v*v'
	end
	return SVector{3}(eigvecs(Symmetric(cov))[:,1])
end

"""
	triangulate_face(points; direction=nothing, map=eachindex(points))

Triangulate the **convex hull** of unordered, coplanar 3D sites.
Triangle computes a Delaunay triangulation in the dominant-axis projection.
This retains interior sites and collinear edge sites. Duplicate projected
locations keep the first ID. Degenerate sets yield no triangles.
Use constrained polygon triangulation for a concave boundary or holes.

Output triples index the input. Supply a normal to select winding, or use
the fitted plane's arbitrary orientation. The optional label vector is
applied only to finished triangles.
"""
function triangulate_face(points; direction=nothing, map=eachindex(points))
	length(points) == length(map) || throw(DimensionMismatch(
		"one label per point is required"))
	all(p -> assert_finite(p, 3), points)
	isnothing(direction) || main_axis(direction)
	faces = NTuple{3,eltype(map)}[]
	length(points) < 3 && return faces
	if isnothing(direction) && all(==(first(points)), points)
		return faces
	end
	axis = main_axis(isnothing(direction) ? plane_normal(points) : direction)
	seen = Set{Tuple{Float64,Float64}}()
	proj = SVector{2,Float64}[]
	ids = eltype(map)[]
	for (p, label) in zip(points, map)
		q = SVector{2,Float64}(project2d(axis, p))
		key = pointkey(q)
		if !(key in seen)
			push!(seen, key)
			push!(proj, q)
			push!(ids, label)
		end
	end
	length(proj) >= 3 || return faces
	all(q -> iszero(orient2(proj[1], proj[2], q)), proj) && return faces
	if length(proj) == 3
		t = orient2(proj...) > 0 ? (1, 2, 3) : (1, 3, 2)
		return push!(faces, ntuple(k -> ids[t[k]], 3))
	end
	input = Triangulate.TriangulateIO()
	input.pointlist = Float64[q[j] for j in 1:2, q in proj]
	mesh, _ = Triangulate.triangulate("Q", input)
	for t in eachcol(mesh.trianglelist)
		push!(faces, ntuple(k -> ids[t[k]], 3))
	end
	return faces
end

end # module BasicGeometry
