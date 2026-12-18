"""    Shared tools:
 - wide multiplication and determinants,
 - `PowerOfTwo` type,
 - projections and lifts,
 - triangulation. """
module BasicGeometry
using LinearAlgebra
using StaticArrays
import Triangulate

#««1 Ad-hoc types
"""    uniquesort!(list; by=identity)

Equivalent to unique!(sort!(list))."""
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
# was `coordkey`, `pointkey`
@inline canonicalize(x::Real) = iszero(x) ? zero(x) : x
@inline canonicalize(v::StaticVector) = canonicalize.(v)

#««2 `FiniteVector`: wrapper with guaranteed `isfinite` and length
struct NonFiniteVector{V} <: Exception
	vec::V
end
Base.showerror(io::IO, e::NonFiniteVector) =
	print(io, "NonFiniteVector: vector must be finite, got $(e.vec)")
@noinline _throw_nonfinite(v) = throw(NonFiniteVector(v))
@noinline _throw_wrongdim(n, v) = throw(DimensionMismatch("Incompatible vector dimension: expected $n, got $v"))

"""    FiniteVector{N,T}

A `StaticVector{N,T}` subtypes which promises all its coordinates to
be `isfinite`. Allows propagating such promises down code.

    FiniteVector{N,T}(isfinite, vec)

Builds a `FiniteVector` with already checked coordinates.

    x, y = FiniteVector{N,T}(data)

Extracts coordinates, checking for finiteness as needed.

Most often, this will be backed by `SVector`; see `FiniteSVector{N,T}`.
The parameter `V` still allows using special cases, such as static ranges
or static-unit vectors."""
struct FiniteVector{N,T<:Real,V<:StaticVector{N,T}} <: StaticVector{N,T}
	vec::V
	@inline FiniteVector{N,T,V}(::typeof(isfinite), v::V) where{N,T,V<:StaticVector{N,T}} = new{N,T,V}(v)
end
const FiniteSVector{N,T<:Real} = FiniteVector{N,T,SVector{N,T}}

"    _to_svector(F, ...): normalizes the input to a correctly-sized `SVector`."
_to_svector(::Type{FiniteVector}, v::StaticVector) = v
_to_svector(::Type{FiniteVector{N}}, v::StaticVector{N}) where{N} = v
_to_svector(::Type{FiniteVector{N,T}}, v::StaticVector{N}) where{N,T} =
	similar_type(v, T)(v)
_to_svector(::Type{FiniteVector{N,T,V}}, v::StaticVector{N}) where {N,T,V} =
	V(v)

_to_svector(F::Type{<:FiniteVector}, t::Tuple) = _to_svector(F, SVector(t))
_to_svector(F::Type{<:FiniteVector}, x::Real, etc::Real...) = _to_svector(F, (x, etc...))
_to_svector(::Type{FiniteVector}, v::AbstractVector) =
    throw(ArgumentError("Cannot infer static dimension N from dynamic $(typeof(v)); use FiniteVector{N}(v)"))
@inline function _to_svector(F::Type{<:FiniteVector{N}},
		v::AbstractVector) where{N}
	length(v) == N || _throw_wrongdim(N, v)
	return _to_svector(F, SVector{N}(ntuple(i -> @inbounds(v[i]), Val(N))))
end

# `isfinite` constructors; these don't re-check finiteness:
FiniteVector(::typeof(isfinite), v::V) where{N,T,V<:StaticVector{N,T}} =
	FiniteVector{N,T,V}(isfinite, v)
(F::Type{<:FiniteVector})(::typeof(isfinite), etc...) =
	FiniteVector(isfinite, _to_svector(F, etc...))

# generic constructor: check for finiteness
@inline function (F::Type{<:FiniteVector})(etc...)
	sv = _to_svector(F, etc...)
	all(isfinite, sv) || _throw_nonfinite(sv)
	return FiniteVector(isfinite, sv)
end

# Idempotent constructors:
# # Same type or missing target element type -> guaranteed finite, zero check
(F::Type{FiniteVector})(v::FiniteVector) = F(isfinite, v.vec)
(F::Type{FiniteVector{N}})(v::FiniteVector) where{N}  = F(isfinite, v.vec)

# Explicit target element type T:
# skip check if widening/same (promote_type(eltype(v), T) === T);
# re-check if narrowing (e.g. Float64 -> Float32)!
@inline function (F::Type{<:FiniteVector{N,T}})(v::FiniteVector) where {N,T}
	sv = _to_svector(F, v.vec)
	if promote_type(eltype(v), T) !== T
		all(isfinite, sv) || _throw_nonfinite(sv)
	end
	return FiniteVector(isfinite, sv)
end

# `StaticArrays` interface
Base.@propagate_inbounds Base.getindex(v::FiniteVector, i::Int) = v.vec[i]
StaticArrays.similar_type(::Type{<:FiniteVector}, ::Type{T}, s::Size{S}) where{T,S} = SVector{prod(S),T}

# convenience methods
@inline canonicalize(v::FiniteVector) =
	FiniteVector(isfinite, canonicalize.(v.vec))

@inline Base.convert(::Type{F}, x) where {F<:FiniteVector} = F(x)
@inline Base.convert(::Type{F}, x::F) where {F<:FiniteVector} = x

#««2 `FiniteVectors{N,T}`: an iterator/array of finite vectors
# Operating on sets of finite vectors; we have 2 cases:
#  - Lazy case: appropriate for O(n) algorithms. We can convert
#  on-the-fly: #  `(FiniteVector{N}(x) for x in list)`;
#  - Eager case: appropriate for Θ(n log n) algorithms;
#  this runs a 1-pass `isfinite` check on the inputs first
#  (except, of course, when they are already `FiniteVector`),
#  and then collects/wraps the input array as needed.
"""    FiniteVectorArray{N,T}

An array of finite vectors.
 - Wrapping an array of `FiniteVectors` is zero-cost.
 - Wrapping an array of `StaticVectors` runs a single-pass `isfinite` check.
"""
struct FiniteVectorArray{N,T<:Real,D,V<:StaticVector{N, T}, A<:AbstractArray{FiniteVector{N, T, V}, D}} <: AbstractArray{FiniteVector{N, T, V}, D}
	data::A
	@inline FiniteVectorArray{N, T, D, V, A}(::typeof(isfinite), data::A) where {N, T<:Real, D, V<:StaticVector{N, T}, A<:AbstractArray{FiniteVector{N, T, V}, D}} =
		new{N, T, D, V, A}(data)
end

# FiniteVectorArray: idempotent constructors
@inline FiniteVectorArray{N}(a::FiniteVectorArray{N}) where {N} = a
@inline FiniteVectorArray{N, T}(a::FiniteVectorArray{N, T}) where {N, T} = a

# Array{FiniteVector}: zero-check wrap
@inline FiniteVectorArray{N,T}(a::AbstractArray{<:FiniteVector{N,T,V},D}) where{N,T,V,D}=
	FiniteVectorArray{N,T,D,V,typeof(a)}(isfinite, a)
@inline FiniteVectorArray{N}(a::AbstractArray{FiniteVector{N,T,V},D}) where{N,T,V,D}=
	FiniteVectorArray{N,T}(a)

# Array{StaticVector}: 1-pass `isfinite` check + reinterpret
@inline function FiniteVectorArray{N,T}(a::AbstractArray{V}) where {N,T,V<:StaticVector{N,T}}
	if !isbitstype(V)
		return FiniteVectorArray{N,T}(FiniteVector{N,T}.(a))
	end
	foreach(v -> all(isfinite, v) || _throw_nonfinite(v), a)
	ra = reinterpret(FiniteVector{N,T,V}, a)
	# We can now use the specialized `AbstractArray{FiniteVector}` constructor:
	return FiniteVectorArray{N,T}(ra)
end
@inline FiniteVectorArray{N}(a::AbstractArray{V,D}) where {N,D,V<:StaticVector{N}} =
    FiniteVectorArray{N, eltype(V)}(a)

# 2. Fallback for any other array / iterator (e.g. Vector{Vector}, Generator, or type conversion T)
@inline function FiniteVectorArray{N, T}(itr) where {N, T}
    v = [FiniteVector{N, T}(p) for p in itr]
    return FiniteVectorArray{N, T}(v)
end
@inline function FiniteVectorArray{N}(itr) where {N}
    v = [FiniteVector{N}(p) for p in itr]
    return FiniteVectorArray{N}(v)
end

# `AbstractArray` interface:
Base.size(a::FiniteVectorArray) = size(a.data)
Base.IndexStyle(::Type{<:FiniteVectorArray{N, T, D, V, A}}) where {N, T, D, V, A} = Base.IndexStyle(A)
Base.@propagate_inbounds Base.getindex(a::FiniteVectorArray, i::Int) = a.data[i]
Base.@propagate_inbounds Base.getindex(a::FiniteVectorArray{N, T, D}, I::Vararg{Int, D}) where {N, T, D} = a.data[I...]

Base.@propagate_inbounds function Base.setindex!(a::FiniteVectorArray, x,i::Int)
	a.data[i] = x
	return a
end
Base.@propagate_inbounds function Base.setindex!(a::FiniteVectorArray{N,T,D},
		x,I::Vararg{Int,D}) where {N,T,D}
	a.data[I...] = x
	return a
end


#««1 Planar geometry
#««2 Determinants
Base.@propagate_inbounds det2(u, v) = u[1] * v[2] - u[2] * v[1]
Base.@propagate_inbounds det2(a, b, c) =
	det2((b[1] - a[1], b[2] - a[2]), (c[1] - a[1], c[2] - a[2]))
Base.@propagate_inbounds det2(::Type{T}, u, v) where{T} =
	det2((T(u[1]), T(u[2])), (T(v[1]), T(v[2])))
Base.@propagate_inbounds det2(::Type{T}, a, b, c) where{T} =
	det2((T(a[1]), T(a[2])), (T(b[1]), T(b[2])), (T(c[1]), T(c[2])))
"""    orient2(a, b, c)
Determinant of the triangle (abc), as a `Float64`,
returning the correct orientation (Shewchuck's rounding).
Exact nonzero determinants are never rounded to zero, but to ±nextfloat(0.)
Positive for counterclockwise, rounded to 0 when small enough."""
Base.@propagate_inbounds orient2(a, b, c) =
	_orient2(Tuple{eltype(a), eltype(b), eltype(c)}, a, b, c)

Base.@propagate_inbounds function _orient2(::Type{<:NTuple{3, Base.IEEEFloat}},
		a, b, c)
	u, v = (b[1] - a[1], b[2] - a[2]), (c[1] - a[1], c[2] - a[2])
	p, q = u[1] * v[2], u[2] * v[1]
	d, scale = p - q, abs(p) + abs(q)
	!isfinite(scale) && return d
	abs(d) > max(floatmin(Float64), 8eps() * scale) && return d
	any(iszero, (u[1], v[2])) && any(iszero, (u[2], v[1])) && return 0.0
	return _orient2_exact(Rational{BigInt}, a, b, c)
end

# catch-all fallback:
Base.@propagate_inbounds _orient2(::Type, a, b, c) =
	_orient2_exact(Rational{BigInt}, a, b, c)

const _SAFE_INT29 = one(Int32) << 29
const _SAFE_INT60 = one(Int64) << 60
@inline fits_int29(p::Integer) = -_SAFE_INT29 ≤ p < _SAFE_INT29
@inline fits_int60(p::Integer) = -_SAFE_INT60 ≤ p < _SAFE_INT60

Base.@propagate_inbounds function _orient2(::Type{<:NTuple{3, Integer}},
		a, b, c)
	all(fits_int29, (a[1], a[2])) && all(fits_int29, (b[1], b[2])) &&
		all(fits_int29, (c[1], c[2])) && return Float64(det2(Int64, a, b, c))
	all(fits_int60, (a[1], a[2])) && all(fits_int60, (b[1], b[2])) &&
		all(fits_int60, (c[1], c[2])) && return Float64(det2(Int128, a, b, c))
	return _orient2_exact(BigInt, a, b, c)
end

# We don't want to inline `BigInt` code that will, in practice,
# never be executed, thus bloating the caller function; hence
# `@noinline`:
@noinline function _orient2_exact(::Type{T}, a, b, c) where{T}
	exact = det2(T, a, b, c)
	d = Float64(exact)
	return iszero(d) && !iszero(exact) ? copysign(nextfloat(0.0), d) : d
end

#««2 Intersections
"""    line_intersection(a, b, c, d)
Intersection of (infinite) straight lines (ab) and (cd)."""
function line_intersection(a, b, c, d)
	u, v = b .- a, d .- c
	den = det2(u, v)
	iszero(den) && throw(ArgumentError("lines have no unique intersection"))
	return a + (det2(c .- a, v)/den)*u
end
#««2 Convex hull. FIXME later, move this to specialized file.
"""    convex_hull_list(J=Int32, points)

Returns a `Vector{J}` of the indices of points on the convex hull.
The hull is counterclockwise, starting from its minimal (lex) point.
Identical points are dropped. Loop is implicit.

Uses Andrew's monotone chain algorithm."""
convex_hull_list(points) = convex_hull_list(Int32, points)
function convex_hull_list(::Type{J}, pts) where{J<:Integer}
	points = FiniteVectorArray{2}(pts)
	perm = uniquesort!(collect(J, eachindex(points));
		by = i->canonicalize(points[i]))
	length(perm) ≤ 2 && return perm
	hull = sizehint!(J[], length(perm) + 1)
	for i in perm
		while length(hull) ≥ 2 &&
			orient2(points[hull[end-1]], points[hull[end]], points[i]) ≤ 0
				pop!(hull)
		end
		push!(hull, i)
	end
	lower  = length(hull)
	for i in Iterators.drop(Iterators.reverse(perm), 1)
		while length(hull) > lower &&
			orient2(points[hull[end-1]], points[hull[end]], points[i]) ≤ 0
				pop!(hull)
		end
		push!(hull, i)
	end
	pop!(hull) # the starting vertex is listed twice
	return hull
end
#««1 Projectors
"""    main_axis(direction)

Returns that of the six basic axes (±x,y,z, labelled as integers ±1,2,3)
which is closest to the given `direction`.
"""
function main_axis(direction)
	v = FiniteVector{3}(direction)
	a1, a2, a3 = abs.(v)
	if a1 ≥ a2 && a1 ≥ a3
		iszero(a1) && throw(ArgumentError(("null normal", direction)))
		return v[1] > 0 ? 1 : -1
	elseif a2 ≥ a3
		iszero(a2) && throw(ArgumentError(("null normal", direction)))
		return v[2] > 0 ? 2 : -2
	else
		iszero(a3) && throw(ArgumentError(("null normal", direction)))
		return v[3] > 0 ? 3 : -3
	end
end
@inline _select(v::Tuple, c::NTuple{N,Integer}) where{N} =
	tuple((v[j] for j in c)...,)
@inline _select(v::AbstractVector, c::NTuple{N,Integer}) where{N} =
	SVector(ntuple(j->v[c[j]], Val(N)))
@inline _select(v::FiniteVector, c::NTuple{N,Integer}) where{N} =
	FiniteVector(isfinite, ntuple(j->v[c[j]], Val(N)))

"""    project2d(axis, vector)

Given an axis ±{1,2,3} computed by `main_axis`, computes orientation-preserving
projection as a normal to that axis.

`FiniteVector` input has a `FiniteVector` output, etc.
"""
function project2d(axis, v)
	length(v) == 3 || _throw_wrongdim(3, v)
	axis ==  1 && return _select(v, (2, 3))
	axis ==  2 && return _select(v, (3, 1))
	axis ==  3 && return _select(v, (1, 2))
	axis == -1 && return _select(v, (3, 2))
	axis == -2 && return _select(v, (1, 3))
	axis == -3 && return _select(v, (2, 1))
	throw(ArgumentError(("axis must be ±{1,2,3}", axis)))
end

"""    plane_normal(points)
The unit normal vector to the best fit plane (L²) through the points.
Computes the eigenvector for the smallest eigenvalue
of the covariance matrix; arbitrary sign.

For collinear input, the returned vector is not unique."""
function plane_normal(pts)
	# we run multiple passes on this iterator, so must collect if needed:
	points = FiniteVectorArray{3,Float64}(pts)
	# now the length is known:
	length(points) >= 3 || throw(ArgumentError("need at least three points"))
	a = first(points)
	scale = maximum(p -> maximum(abs, p - a), points)
	iszero(scale) && throw(ArgumentError("all points coincide"))
	scaling_factor = inv(scale)
	renorm(p) = scaling_factor * (p - a)
	center = sum(renorm, points) / length(points)
	covariance = sum(points) do p
		x, y, z = renorm(p) - center
		SHermitianCompact(SA[x*x, x*y, x*z, y*y, y*z, z*z]) # v * v'
	end
	return FiniteVector{3}(isfinite, eigen(covariance).vectors[:,1])
end
#««1 Triangulations
# FIXME: move this to the triangulate submodule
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
		axis = main_axis(plane_normal(points))
	else
		axis = direction
	end
	proj = sizehint!(FiniteSVector{2,Float64}[], length(points))
	seen = sizehint!(Set{eltype(proj)}(), length(points))
	ids = sizehint!(eltype(map)[], length(points))
	for (p, l) in zip(points, label)
		q = canonicalize(project2d(axis, p))
		q ∈ seen && continue
		push!(seen, q)
		push!(proj, q)
		push!(ids, l)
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

end # module BasicGeometry
