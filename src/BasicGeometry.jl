"""    Shared tools:
 - wide multiplication and determinants,
 - `PowerOfTwo`, `FiniteVector` types,
 - projections and lifts.
"""
module BasicGeometry
using LinearAlgebra
using StaticArrays
using FixedPointNumbers

#««1 Ad-hoc types
#««2 misc.: uniquesort, canonicalize
@noinline _throw_argerror(etc...) = throw(ArgumentError(string(etc...)))
@noinline _throw_dimmismatch(etc...) = throw(DimensionMismatch(string(etc...)))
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

#««2 PowerOfTwo
struct PowerOfTwo{T} <: Real
	log::T
end
const Two = PowerOfTwo(1)
Base.log2(::PowerOfTwo{Val{N}}) where{N} = N
Base.log2(ε::PowerOfTwo{<:Integer}) = ε.log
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
# needed because Julia evaluates negative literal powers through `inv`:
Base.inv(a::PowerOfTwo) = PowerOfTwo(-log2(a))
Base.isfinite(::PowerOfTwo) = true
Base.ispow2(::PowerOfTwo) = true

#««2 `ArrayVec`: stack-allocated vector with bounded capacity
# FIXME: use this to encode triangle-triangle intersection!
"""    ArrayVec{N,T}

A mutable, fixed-capacity vector holding up to `N` elements of type `T`."""
mutable struct ArrayVec{N,T} <: AbstractVector{T}
	len::Int
	data::MVector{N,T}
end
Base.size(v::ArrayVec) = (v.len,)
Base.IndexStyle(::Type{<:ArrayVec}) = IndexLinear()
capacity(::Type{<:ArrayVec{N}}) where{N} = N
capacity(::ArrayVec{N}) where{N} = N

ArrayVec{N,T}() where{N,T} = ArrayVec{N,T}(0, MVector{N,T}(undef))
@inline ArrayVec{N,T}(itr) where{N,T} = append!(ArrayVec{N,T}(), itr)

# FIXME: use proper `HasEltype` dispatch?
ArrayVec{N}(itr) where{N} =
	ArrayVec{N,eltype(itr)}(itr)
Base.@propagate_inbounds Base.getindex(v::ArrayVec, i::Int) =
	(@boundscheck checkbounds(v, i); v.data[i])
Base.@propagate_inbounds Base.setindex!(v::ArrayVec, x, i::Int) =
	(@boundscheck checkbounds(v, i); v.data[i] = x)
Base.@propagate_inbounds function Base.push!(v::ArrayVec, x)
	@boundscheck v.len ≥ capacity(v) && throw(BoundsError(v, v.len+1))
	v.len+= 1
	@inbounds v.data[v.len] = x
	return v
end
Base.@propagate_inbounds function Base.resize!(v::ArrayVec, n::Integer)
	@boundscheck n ∉ 0:capacity(v)  && throw(BoundsError(v, n))
	v.len = n
	return v
end
Base.empty!(v::ArrayVec) = (v.len = 0; v)
Base.@propagate_inbounds Base.pop!(v::ArrayVec) =
	(@boundscheck checkbounds(v, 1); v.len-= 1; return v.data[v.len+1])

# handle `copy`, etc.
@inline Base.similar(::ArrayVec{N}, ::Type{S}, dims::Dims{1}) where{N,S} =
	resize!(ArrayVec{N,S}(), dims[1])
@inline Base.copy(v::ArrayVec{N,T}) where{N,T} =
	ArrayVec{N,T}(v.len, copy(v.data))
@inline function Base.map(f, v::ArrayVec{N}) where{N}
	T = Base.promote_op(f, eltype(v))
	out = ArrayVec{N,T}()
	@inbounds for i in eachindex(v)
		push!(out, f(v[i]))
	end
	return out
end

#««2 `Verified`: statically guarantee predicates on values
struct PredicateError{P,T} <: Exception
	value::T
	@inline PredicateError{P}(value) where{P} = new{P,typeof(value)}(value)
end
@inline PredicateError(::P, x) where{P<:Function} = PredicateError{P}(x)
_predicate(::PredicateError{P}) where{P} = P.instance
Base.showerror(io::IO, e::PredicateError) = print(io,
	"PredicateError: value $(e.value) failed predicate $(_predicate(e))")
@noinline _throw_predicate(p, v) = throw(PredicateError(p, v))

@inline istolerance(x) = isfinite(x) && x ≥ 0
@inline istolerance(::PowerOfTwo) = true

"""    Verified{P, T}

Statically guarantees that a value of type `T` satisfies predicate `P`.
Extract the value with `verify(predicate, x)`."""
struct Verified{P, T}
	value::T
	@inline Verified{P}(x::T) where{P,T} = new{P,T}(x)
end

@inline unwrap(x::Verified) = x.value
@inline unwrap(x) = x

"""    verify([T::Type, ]pred, x)

Unwraps `x` if `pred(x)` holds, or throws `PredicateError`."""
@inline verify(::P, x::Verified{P}) where {P} = x.value
@inline function verify(pred, x)
	y = unwrap(x)
	pred(y) || _throw_predicate(pred, y)
	return y
end

@inline verify(::Type{T}, pred::P, x::Verified{P, T}) where {T, P} = x.value
@inline function verify(::Type{T}, pred, x) where {T}
	y = T(unwrap(x))
	pred(y) || _throw_predicate(pred, y)
	return y
end

#««2 `FiniteVector`: statically-guaranteed `isfinite` static vector
@noinline _throw_nonfinite(v) = throw(PredicateError(isfinite, v))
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
	@inline FiniteVector{N,T,V}(::typeof(isfinite), v::V) where{N,T<:Real,V<:StaticVector{N,T}} = new{N,T,V}(v)
end
const FiniteSVector{N,T<:Real} = FiniteVector{N,T,SVector{N,T}}

"    _to_svector(F, ...): normalizes the input to a correctly-sized `SVector`."
_to_svector(::Type{FiniteVector}, v::StaticVector) = v
_to_svector(::Type{FiniteVector{N}}, v::StaticVector{N}) where{N} = v
_to_svector(::Type{FiniteVector{N,T}}, v::StaticVector{N}) where{N,T<:Real} =
	similar_type(v, T)(v)
_to_svector(::Type{FiniteVector{N,T,V}}, v::StaticVector{N}) where {N,T<:Real,V} = V(v)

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
@inline function _make_finite_vector(::Type{F}, etc...) where{F<:FiniteVector}
	sv = _to_svector(F, etc...)
	all(isfinite, sv) || _throw_nonfinite(sv)
	return FiniteVector(isfinite, sv)
end
(F::Type{<:FiniteVector})(etc...) = _make_finite_vector(F, etc...)
(F::Type{<:FiniteVector})(t::Tuple) = _make_finite_vector(F, t)
(F::Type{<:FiniteVector})(v::AbstractVector) = _make_finite_vector(F, v)
(F::Type{<:FiniteVector})(v::StaticVector) = _make_finite_vector(F, v)

# Idempotent constructors:
# # Same type or missing target element type -> guaranteed finite, zero check
(F::Type{FiniteVector})(v::FiniteVector) = F(isfinite, v.vec)
(F::Type{FiniteVector{N}})(v::FiniteVector) where{N}  = F(isfinite, v.vec)

# Explicit target element type T:
# skip check if widening/same (promote_type(eltype(v), T) === T);
# re-check if narrowing (e.g. Float64 -> Float32)!
@inline function (F::Type{<:FiniteVector{N,T}})(v::FiniteVector) where {N,T<:Real}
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

@inline Base.min(a::FiniteVector{N,T}, etc::FiniteVector{N,T}...) where{N,T} =
	FiniteVector(isfinite, min.(a.vec, map(x->x.vec, etc)...))
@inline Base.max(a::FiniteVector{N,T}, etc::FiniteVector{N,T}...) where{N,T} =
	FiniteVector(isfinite, max.(a.vec, map(x->x.vec, etc)...))

# the next lines force `min.(a, b)`, `max.(a,b)`, when a, b are
# FiniteVectors, to collect to FiniteVectors as well; this is required
# for merging `Box` in `SpatialSorting`:
@inline Base.broadcasted(::StaticArrays.StaticArrayStyle{1}, ::typeof(min),
		a::FiniteVector{N}, etc::FiniteVector{N}...) where {N} =
	FiniteVector(isfinite, min.(a.vec, map(x -> x.vec, etc)...))
@inline Base.broadcasted(::StaticArrays.StaticArrayStyle{1}, ::typeof(max),
		a::FiniteVector{N}, etc::FiniteVector{N}...) where {N} =
	FiniteVector(isfinite, max.(a.vec, map(x -> x.vec, etc)...))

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

#««2 Wide multiplication, dot, cross products
"""    wide_mul(x, y)

Computes the product, widening the type if needed (for integer-based types)."""
@inline wide_mul(x::T, y::T) where{T<:Integer} = widen(x) * widen(y)
@inline wide_mul(x::T, y::T) where{T<:AbstractFloat} = x*y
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

"wide_cross(u, v): cross-product, with wide_mul output type."
@inline wide_cross(u, v) = SVector(
	wide_mul(u[2], v[3]) - wide_mul(u[3], v[2]),
	wide_mul(u[3], v[1]) - wide_mul(u[1], v[3]),
	wide_mul(u[1], v[2]) - wide_mul(u[2], v[1]))
@inline wide_dot(u, v) = mapreduce(wide_mul, +, u, v)
"wide_norm(u): ‖u‖₂², with wide_mul output type."
@inline wide_norm(u) = sum(x->wide_mul(x, x), u)

#««1 Planar geometry
#««2 Basic functions: norm, determinant, orientation
@inline norm²(x) = sum(abs2, x)
@inline distance²(x, y) = norm²(x .- y)
Base.@propagate_inbounds det2(u, v) = u[1] * v[2] - u[2] * v[1]
Base.@propagate_inbounds det2(a, b, c) =
	det2((b[1] - a[1], b[2] - a[2]), (c[1] - a[1], c[2] - a[2]))
Base.@propagate_inbounds det2(::Type{T}, u, v) where{T} =
	det2((T(u[1]), T(u[2])), (T(v[1]), T(v[2])))
Base.@propagate_inbounds det2(::Type{T}, a, b, c) where{T} =
	det2((T(a[1]), T(a[2])), (T(b[1]), T(b[2])), (T(c[1]), T(c[2])))
Base.@propagate_inbounds wide_det2(u, v) =
	wide_mul(u[1], v[2]) - wide_mul(u[2], v[1])
"""    orient2(a, b, c)
Determinant of the triangle (abc), as a `Float64`,
returning the correct orientation (Shewchuck's rounding); positive for ↺.

For floating inputs, values below the noise threshold are snapped to
collinearity.

For exact inputs, nonzero determinants are never rounded to zero,
but to ±nextfloat(0.)"""
Base.@propagate_inbounds orient2(a, b, c) =
	_orient2(Tuple{eltype(a), eltype(b), eltype(c)}, a, b, c)

Base.@propagate_inbounds function _orient2(::Type{<:NTuple{3, Base.IEEEFloat}},
		a, b, c)
	u, v = (b[1] - a[1], b[2] - a[2]), (c[1] - a[1], c[2] - a[2])
	p, q = u[1] * v[2], u[2] * v[1]
	d, scale = p - q, abs(p) + abs(q)
	!isfinite(scale) && return d
	# Rounding noise ν on p, q is about eps()*(|p| + |q|).
	# Snapping below 8ν  allows to surely snap the noise.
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
	return iszero(d) && !iszero(exact) ? copysign(nextfloat(0.0), exact) : d
end
"""    twice_signed_area(points, [path = eachindex(points)])
What's written on the tin.
"""
function twice_signed_area(points, path = eachindex(points))
	if length(path) < 3
		z = zero(eltype(eltype(points)))
		return zero(wide_mul(z, z))
	end
	loop = (points[i] for i in path)
	a = first(loop)
	vectors = (b - a for b in Iterators.drop(loop, 1))
	head, tail = first(vectors), Iterators.drop(vectors, 1)
	init = (head, zero(wide_det2(head, head)))
	_, area = foldl(tail; init) do (u, a), v
		(v, a + wide_det2(u, v))
	end
	return area
end

signed_area(points, path = eachindex(points)) =
	twice_signed_area(points, path) / 2
#««2 Intersections
"""    line_intersection(a, b, c, d)
Intersection of (infinite) straight lines (ab) and (cd)."""
function line_intersection(a, b, c, d)
	u, v = b .- a, d .- c
	den = det2(u, v)
	iszero(den) && throw(ArgumentError("lines have no unique intersection"))
	return a + (det2(c .- a, v)/den)*u
end
"""    segments_intersect(a, b, c, d)
Returns `true` iff the segments [ab] and [cd] intersect."""
function segments_intersect(a, b, c, d)
	@inbounds for i in (1,2) # first check that the bboxes intersect:
		p, q = minmax(a[i], b[i])
		r, s = minmax(c[i], d[i])
		q < r && return false
		s < p && return false
	end
	# check that c, d lie on opposite sides of ab:
	dc, dd = orient2(a, b, c), orient2(a, b, d)
	dc > 0 && dd > 0 && return false
	dc < 0 && dd < 0 && return false
	# check that a, b lie on opposite sides of cd:
	da, db = orient2(c, d, a), orient2(c, d, b)
	da > 0 && db > 0 && return false
	da < 0 && db < 0 && return false
	return true
end
"""    point_in_segment(a, b, c; d, inside = true)
Returns `true` iff the 3 points form a segment a--b--c.
Optional: `d = orient2(a, b, c)`;
`inside = false`: returns true iff b is on the line (ac) but
not on the segment [ac].
"""
@inline function point_in_segment(a, b, c; d = orient2(a, b, c), inside = true)
	!iszero(d) && return false
	@inbounds for i in (1,2)
		p, q = minmax(a[i], c[i])
		p ≤ b[i] ≤ q || return !inside
	end
	return inside
end
"""    is_polygon_cusp(a, b, c)
Returns `true` iff the 3 points form a cusp at `b`: a--c--b."""
@inline function is_polygon_cusp(a, b, c)
	!iszero(orient2(a, b, c)) && return false
	@inbounds for i in (1,2)
		p, q = minmax(a[i], c[i])
		p ≤ b[i] ≤ q || return true
	end
	return false
end
#««1 Projectors
"""    max_axis(direction)

Returns that of the six basic axes (±x,y,z, labelled as integers ±1,2,3)
which is closest to the given `direction`.
"""
function max_axis(direction)
	v = FiniteVector{3}(direction)
	a1, a2, a3 = abs.(v)
	if a1 ≥ a2 && a1 ≥ a3
		iszero(a1) && _throw_argerror("null normal", direction)
		return v[1] > 0 ? 1 : -1
	elseif a2 ≥ a3
		iszero(a2) && _throw_argerror("null normal", direction)
		return v[2] > 0 ? 2 : -2
	else
		iszero(a3) && _throw_argerror("null normal", direction)
		return v[3] > 0 ? 3 : -3
	end
end
"""    min_axis(v)

Given a posiive vector v (max - min of bbox), returns the axis of
minimal extent, preserving orientation."""
function min_axis(v)
	v1, v2, v3 = FiniteVector{3}(v)
	if v1 < v2 && v1 < v3
		return 1
	elseif v2 < v3
		return 2
	else
		return 3
	end
end
	
@inline _select(v::Tuple, c::NTuple{N,Integer}) where{N} =
	tuple((v[j] for j in c)...,)
@inline _select(v::AbstractVector, c::NTuple{N,Integer}) where{N} =
	SVector(ntuple(j->v[c[j]], Val(N)))
@inline _select(v::FiniteVector, c::NTuple{N,Integer}) where{N} =
	FiniteVector(isfinite, ntuple(j->v[c[j]], Val(N)))

"""    project2d(axis, vector)

Given an axis ±{1,2,3} computed by `max_axis`, computes orientation-preserving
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
	_throw_argerror("axis must be ±{1,2,3}", axis)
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
	length(points) ≥ 3 || throw(ArgumentError("need at least three points"))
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
#»»1

end # module BasicGeometry
