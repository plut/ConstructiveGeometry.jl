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

#««2 Wide multiplication, dot, cross products
"""    WideOps

Exports widening bilinear operations: mul, dot, cross..."""
module WideOps
using FixedPointNumbers
using StaticArrays
export wide_mul, wide_dot, wide_cross, wide_norm, wide_det2, round_div

"""    wide_mul(x, y)

Computes the product, widening the type if needed (for integer-based types)."""
@inline wide_mul(x::T, y::T) where{T<:Integer} = widen(x) * widen(y)
@inline wide_mul(x::T, y::T) where{T<:AbstractFloat} = x*y
@inline function wide_mul(x::Fixed{T,M}, y::Fixed{T,N}) where{T<:Integer, M, N}
	W = widen(T)
	reinterpret(Fixed{W,M+N}, W(reinterpret(T, x)) * W(reinterpret(T, y)))
end
@inline round_div(a::Integer, b::Integer) = div(a, b, RoundNearest)
@inline round_div(a::AbstractFloat, b::AbstractFloat) = a / b
@inline function round_div(a::Fixed{X,M}, b::Fixed{Y,N}) where{X,Y,M,N}
	Z = promote_type(X, Y); W = widen(Z)
	offset = max(2N - M, 0)
	L = offset + M - N # == max(N, M - N)
	q = div(W(reinterpret(a)) << offset, W(reinterpret(b)), RoundNearest)
	return reinterpret(Fixed{Z,L}, Z(q))
end

Base.@propagate_inbounds wide_det2(u, v) =
	wide_mul(u[1], v[2]) - wide_mul(u[2], v[1])
Base.@propagate_inbounds wide_det2(a, b, c) = wide_det2(b - a, c - a)
"wide_cross(u, v): cross-product, with wide_mul output type."
@inline wide_cross(u, v) = SVector(
	wide_mul(u[2], v[3]) - wide_mul(u[3], v[2]),
	wide_mul(u[3], v[1]) - wide_mul(u[1], v[3]),
	wide_mul(u[1], v[2]) - wide_mul(u[2], v[1]))
@inline wide_dot(u, v) = mapreduce(wide_mul, +, u, v)
"wide_norm(u): ‖u‖₂², with wide_mul output type."
@inline wide_norm(u) = sum(x->wide_mul(x, x), u)
end # module WideOps
using .WideOps
#««2 SZero
module StaticZero
export Zero
"""    SZero

Type of a statically zero value."""
struct SZero <: Real end
"""    Zero
Statically zero value."""
const Zero = SZero()
Base.:+(::SZero, a::Real) = a
Base.:+(a::Real, ::SZero) = a
Base.:+(::SZero, ::SZero) = Zero
Base.:-(::SZero, a::Real) = -a
Base.:-(a::Real, ::SZero) = a
Base.:-(::SZero, ::SZero) = Zero
Base.:*(::SZero, ::Real) = Zero
Base.:*(::Real, ::SZero) = Zero
Base.:*(::SZero, ::SZero) = Zero
import ..BasicGeometry: wide_mul, round_div
wide_mul(::Real, ::SZero) = Zero
wide_mul(::SZero, ::Real) = Zero
wide_mul(::SZero, ::SZero) = Zero
round_div(::SZero, ::Real) = Zero # assuming we checked denom ≠ 0 before!

Base.zero(::Type{SZero}) = Zero
Base.zero(::SZero) = Zero
Base.iszero(::SZero) = true
Base.isone(::SZero) = false
Base.isfinite(::SZero) = true
Base.convert(::Type{T}, ::SZero) where{T<:Number} = zero(T)
Base.promote_rule(::Type{T}, ::Type{SZero}) where{T} = T
@inline Base.show(io::IO, ::SZero) = print(io, "0")
end # module StaticZero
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
Base.isone(a::PowerOfTwo) = iszero(log2(a))
Base.iszero(a::PowerOfTwo) = false

#««2 `ArrayVec`: stack-allocated vector with bounded capacity
"""    ArrayVecs

A module exporting at once `ArrayVec` and `capacity`."""
module ArrayVecs
using StaticArrays
export ArrayVec, capacity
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
end # module ArrayVec
#««2 `Verified`: statically guarantee predicates on values
"""    Verification

A module exporting the verification functions: `verify`, `Verified`,
	etc."""
module Verification
export Verified, verify, unwrap
export all_are, istolerance, isfinitept2, isfinitept3
using ..BasicGeometry: PowerOfTwo

struct PredicateError{P,T} <: Exception
	value::T
	@inline PredicateError{P}(value) where{P} = new{P,typeof(value)}(value)
end
@inline PredicateError(::P, x) where{P} = PredicateError{P}(x)
@inline _pred_name(::Type{P}) where{P} =
	isdefined(P, :instance) ? string(P.instance) : string(P)
Base.showerror(io::IO, e::PredicateError{P}) where{P} = print(io,
	"PredicateError: value $(e.value) failed predicate $(_pred_name(P))")
@noinline _throw_predicate(p, v) = throw(PredicateError(p, v))

@inline istolerance(x) = isfinite(x) && x ≥ 0
@inline istolerance(::PowerOfTwo) = true
@inline isfinitept2(v) = length(v) == 2 && all(isfinite, v)
@inline isfinitept3(v) = length(v) == 3 && all(isfinite, v)

"""    Verified(P, T)

Statically guarantees that a value of type `T` satisfies predicate `P`.
Extract the value with `verify(predicate, x)`."""
struct Verified{P, T}
	value::T
	@inline Verified{P}(x::T) where{P,T} = new{P,T}(x)
end
@inline Verified(::P, x) where{P} = Verified{P}(x)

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

"""    AllAre{P}

Encodes the conjunction of a predicate over a whole iterator;
AllAre(pred, itr) ↔ all(pred, itr)."""
struct AllAre{P} end
@inline _predicate(::AllAre{P}) where{P} = P.instance
@inline _pred_name(::Type{AllAre{P}}) where{P} = "all_are($(_pred_name(P)))"
@inline (a::AllAre)(itr) = all(_predicate(a), itr)
"""    all_are(pred)

Encapsulates `all`: `all_are(pred)(itr) = all(pred, itr)`."""
@inline function all_are(pred::P) where{P}
	isdefined(P, :instance) ||
		_throw_argerror("`all_are` requires a singleton predicate")
	AllAre{P}()
end
@inline function Base.iterate(v::Verified{AllAre{P}}, state...) where {P}
	next = iterate(v.value, state...)
	isnothing(next) && return nothing
	item, next_state = next
	return (Verified{P}(item), next_state)
end
Base.@propagate_inbounds function Base.getindex(v::Verified{AllAre{P}}, i) where {P}
	@boundscheck checkbounds(v.value, i)
	return Verified{P}(@inbounds v.value[i])
end
Base.length(v::Verified{<:AllAre}) = length(v.value)
Base.size(v::Verified{<:AllAre}) = size(v.value)
Base.isempty(v::Verified{<:AllAre}) = isempty(v.value)
Base.firstindex(v::Verified{<:AllAre}) = firstindex(v.value)
Base.lastindex(v::Verified{<:AllAre}) = lastindex(v.value)
Base.eachindex(v::Verified{<:AllAre}) = eachindex(v.value)
Base.eltype(::Type{Verified{AllAre{P}, V}}) where {P, V} =
	Verified{P, eltype(V)}

end # module Verification
using .Verification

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
	points = unwrap(points)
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
which is closest to the given `direction`."""
function max_axis(direction)
	v = verify(isfinitept3, direction)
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
	v1, v2, v3 = verify(isfinitept3, v)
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
#  @inline _select(v::FiniteVector, c::NTuple{N,Integer}) where{N} =
#  	FiniteVector(isfinite, ntuple(j->v[c[j]], Val(N)))

"""    project2d(axis, vector)

Given an axis ±{1,2,3} computed by `max_axis`, computes orientation-preserving
projection as a normal to that axis."""
function project2d(axis, v)
	v = verify(isfinitept3, v)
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
	raw = verify(all_are(isfinitept3), pts)
	points = raw isa AbstractArray ? raw : collect(raw)
	# now the length is known:
	length(points) ≥ 3 || _throw_argerror("Needs at least three points")
	a = first(points)
	scale = maximum(p -> maximum(abs, p - a), points)
	iszero(scale) && _throw_argerror("All points coincide")
	scaling_factor = inv(scale)
	renorm(p) = scaling_factor * (p - a)
	center = sum(renorm, points) / length(points)
	covariance = sum(points) do p
		x, y, z = renorm(p) - center
		SHermitianCompact(SA[x*x, x*y, x*z, y*y, y*z, z*z]) # v * v'
	end
	return Verified(isfinitept3, eigen(covariance).vectors[:,1])
end
#»»1

end # module BasicGeometry
