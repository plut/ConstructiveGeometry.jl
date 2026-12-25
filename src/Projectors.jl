isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
"""    Projectors

 - `AxisProjector` class (encapsulating projection and lift).
 - Point cloud projection.
"""
module Projectors
using LinearAlgebra
using StaticArrays
using FixedPointNumbers
using ..BasicGeometry: BasicGeometry, _throw_argerror
using ..BasicGeometry.Verification
using ..BasicGeometry.WideOps
using ..BasicGeometry.StaticZero

export AxisProjector, OrthProjector

#««1 `AbstractProjector`
abstract type AbstractProjector end
struct FormalInv{X}
	x::X
end

const Vec3 = Union{AbstractVector{<:Real},NTuple{3,<:Real},Verified{typeof(isfinitept3)}}
@inline (T::Type{<:AbstractProjector})(direction::Vec3,
	origin= SA[Zero,Zero,Zero])= _projector(T, direction, origin)
@inline (T::Type{<:AbstractProjector})(points) = _interpolate(T, points)

# syntactic sugar: p(v) and inv(p)(u)
@inline (p::AbstractProjector)(v) = project(p, v)
Base.inv(p::AbstractProjector) = FormalInv{typeof(p)}(p)
@inline (l::FormalInv{<:AbstractProjector})(u) = lift(l.x, u)

@inline project(p::AbstractProjector, v) =
	_project(p, SVector{3}(verify(isfinitept3, v)))
@inline lift(p::AbstractProjector, u) =
	_lift(p, SVector{2}(verify(isfinitept2, u)))

#««1 Axis projector: `AxisProjector` type
#««2 Axes
module Axes
using ..BasicGeometry: _throw_argerror
export Axis
"""    Axis
An `Enum` encoding one of the six basic directions ±{x,y,z}.
Encoding uses bit tricks: -dir = dir ⊻ 1; abs(dir) = dir & 6; etc."""
@enum Axis::UInt8 begin
	PosX = 0
	NegX = 1
	PosY = 2
	NegY = 3
	PosZ = 4
	NegZ = 5
end
Base.:-(a::Axis) = Axis(Integer(a) ⊻ 1)
@inline _throw_badaxis(axis::Axis) =
	_throw_argerror("axis must be ±{1,2,3}, got ", axis) # type stability
function insert(axis::Axis, u1, u2, z)
	axis == Axes.PosX && return (z, u1, u2)
	axis == Axes.NegX && return (z, u2, u1)
	axis == Axes.PosY && return (u2, z, u1)
	axis == Axes.NegY && return (u1, z, u2)
	axis == Axes.PosZ && return (u1, u2, z)
	axis == Axes.NegZ && return (u2, u1, z)
	_throw_badaxis(axis)
end
function select(axis::Axis, v1, v2, v3)
	axis == Axes.PosX && return (v2, v3)
	axis == Axes.NegX && return (v3, v2)
	axis == Axes.PosY && return (v3, v1)
	axis == Axes.NegY && return (v1, v3)
	axis == Axes.PosZ && return (v1, v2)
	axis == Axes.NegZ && return (v2, v1)
	_throw_badaxis(axis)
end
end # module Axes
using .Axes

"""    max_axis(direction)

Returns that of the six basic axes (±x,y,z, labelled a an `Axis`)
which is closest to the given `direction`."""
function max_axis(direction)
	v = verify(isfinitept3, direction)
	a1, a2, a3 = abs.(v)
	if a1 ≥ a2 && a1 ≥ a3
		iszero(a1) && _throw_argerror("null normal", direction)
		return v[1] > 0 ? Axes.PosX : Axes.NegX
	elseif a2 ≥ a3
		iszero(a2) && _throw_argerror("null normal", direction)
		return v[2] > 0 ? Axes.PosY : Axes.NegY
	else
		iszero(a3) && _throw_argerror("null normal", direction)
		return v[3] > 0 ? Axes.PosZ : Axes.NegZ
	end
end
#««2 Type definition
"""    AxisProjector

A structure containing information about a 3d -> 2d projection
defined via selecting coordinates (so not orthogonal),
and optionally about the lift back to a certain plaine in 3d.

Can be applied to any type by defining methods for `lift` and `project`.

    AxisProjector(points)

Computes a 2d axis projector which should approximately preserve
the shape of the point cloud, eliminating the smallest extended dimension
from the bounding-box of the points."""
struct AxisProjector{T} <: AbstractProjector
	axis::Axis
	lift::NTuple{3,T}
	@inline AxisProjector(axis::Axis, x::T, y::T, z::T) where{T} =
		new{T}(axis, (x, y, z))
end
"helper function for computing the AxisProjector value."
@inline function _projector_div(a::Axis, u1::AbstractFloat, u2, u3, d)
	q = inv(u1)
	return AxisProjector(a, -u2*q, -u3*q, oftype(u1, d*q))
end
@inline function _projector_sign(a::Axis, u1, u2, u3, d)
	iszero(u1) && _throw_argerror("null normal: ", u1)
	if u1 > 0
		return _projector_div(a, u1, u2, u3, d)
	else
		return _projector_div(-a, u1, u3, u2, d)
	end
end
"""    AxisProjector(direction, [origin])

Without the origin: computes a linear projector, which only extracts a pair
of coordinates for orientation-preserving 3d→2d projection.

With the origin: computes an affine projector, i.e. defines the affine lift
as well as the projection."""
@inline function _projector(::Type{AxisProjector}, direction, origin)
	dir = verify(isfinitept3, direction)
	v1, v2, v3 = dir
	a1, a2, a3 = abs(v1), abs(v2), abs(v3)
	d = wide_dot(dir, origin)
	if a1 ≥ a2 && a1 ≥ a3
		return _projector_sign(Axes.PosX, v1, v2, v3, d)
	elseif a2 ≥ a3
		return _projector_sign(Axes.PosY, v2, v3, v1, d)
	else
		return _projector_sign(Axes.PosZ, v3, v1, v2, d)
	end
end
#««2 `project`, `lift`
@inline _project(p::AxisProjector, v) =
	SVector{2}(Axes.select(p.axis, v[1], v[2], v[3]))

@inline function _lift(p::AxisProjector, u)
	z = oftype(u[1], p.lift[1]*u[1] + p.lift[2]*u[2] + p.lift[3])
	return SVector{3}(Axes.insert(p.axis, u[1], u[2], z))
end

#««2 Point cloud projection, using bounding box
"""    min_axis(v)

Given a posiive vector v (max - min of bbox), returns the axis of
minimal extent, preserving orientation."""
function min_axis(v)
	v1, v2, v3 = verify(isfinitept3, v)
	if v1 < v2 && v1 < v3
		return Axes.PosX
	elseif v2 < v3
		return Axes.PosY
	else
		return Axes.PosZ
	end
end
function _interpolate(::Type{AxisProjector}, points)
	points = verify(all_are(isfinitept3), points)
	lo = hi = first(points)
	for p in Iterators.drop(points, 1)
		lo = min.(lo, p)
		hi = max.(hi, p)
	end
	# YES this can overflow. In theory. Frankly: I don't care.
	axis = min_axis(Verified(isfinitept3, hi - lo))
	return AxisProjector(axis, Zero, Zero, Zero)
end

#««1 Axis projector for exact types: `ExactAxisProjector`
"""    ExactAxisProjector

Methods for `AxisProjector` for exact types are deferred to this.
Division by the denominator is done only at the end of each `lift`,
preserving precision."""
struct ExactAxisProjector{U,V,D} <: AbstractProjector
	axis::Axis
	u::U
	v::NTuple{2,V}
	denom::D
end
@inline _projector_div(a::Axis, v1::Union{Integer,Fixed}, v2, v3, d) =
	ExactAxisProjector(a, d, (v2, v3), v1)
@inline _project(p::ExactAxisProjector, v) =
	SVector{2}(Axes.select(p.axis, v[1], v[2], v[3]))
@inline function _lift(p::ExactAxisProjector, u)
	num = p.u - wide_dot(p.v, u)
	z = oftype(u[1], round_div(num, p.denom))
	return SVector{3}(Axes.insert(p.axis, u[1], u[2], z))
end
	
#««1 Orthogonal projector: `OrthProjector` type
#««2 Type definition
"""    OrthProjector{U,V}

An orthogonal projector, with optionally lifting coordinates."""
struct OrthProjector{U,V} <: AbstractProjector
	v1::SVector{3,U}
	v2::SVector{3,U}
	origin::SVector{3,V}
	@inline OrthProjector(v1::StaticVector{3,U}, v2::StaticVector{3,U},
		origin::StaticVector{3,V}) where{U,V} = new{U,V}(v1, v2, origin)
end
@inline function _projector(::Type{OrthProjector}, direction, origin)
	w = SVector{3}(verify(isfinitept3, direction))
	a = min_axis(abs.(w))
	# compute k = max axis and u = (w ∧ eₖ):
	if a in (Axes.PosX, Axes.NegX)
		u0 = SA[0, w[3], -w[2]]
	elseif a in (Axes.PosY, Axes.NegY)
		u0 = SA[-w[3], 0, w[1]]
	else
		u0 = SA[w[2], -w[1], 0]
	end
	u1 = normalize(u0)
	v0 = wide_cross(w, u1)
	v1 = oftype(u1, normalize(v0))
	return OrthProjector(u1, v1, SVector{3}(verify(isfinitept3, origin)))
end
#««2 Projection and lift
function _project(p::OrthProjector, v)
	T = promote_type(typeof(v[1]), typeof(v[2]), typeof(v[3]),
		typeof(p.v1[1]), typeof(p.origin[1]))
	w = SVector{3,T}(v - p.origin)
	return SA[T(wide_dot(p.v1, w)), T(wide_dot(p.v2, w))]
end
@inline _lift(p::OrthProjector, u) =
	SVector{3}(ntuple(i->p.origin[i] + u[1]*p.v1[i] + u[2]*p.v2[i], Val(3)))
#««2 Point cloud: use plane normal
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
@inline _interpolate(::Type{OrthProjector}, points) =
	OrthProjector(plane_normal(points), first(points))
#»»1
end # module

