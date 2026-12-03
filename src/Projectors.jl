isdefined(@__MODULE__, :PlanarGeometry) || include("PlanarGeometry.jl")

"""
	Projectors

Orientation-preserving coordinate projections between a plane in 3D and
two retained coordinates. `Projector(normal, point)` also defines the affine
lift onto that plane; omitting point uses the plane through the origin.
The dominant axis is the default. A third argument selects a signed axis
with the same sign as the corresponding normal component.
Plane coefficients use working precision, independently of point storage.
"""
module Projectors
using ..PlanarGeometry: project2d
import ..PlanarGeometry: main_axis
using LinearAlgebra
using StaticArrays
export main_axis, project2d, project1d, Projector, project, lift

"Use at least Float64 for plane coefficients. Preserve wider floating types and widen integer, rational or fixed-point storage to Float64."
@inline worktype(::Type{T}) where{T<:AbstractFloat} = promote_type(Float64,T)
@inline worktype(::Type{<:Real}) = Float64

"""
Return the signed component of a 3D point along `axis`, one of ±1, ±2
or ±3. The result keeps the scalar arithmetic of the input.
"""
@inline function project1d(axis,u)
	length(u) == 3 || throw(DimensionMismatch("expected a three-dimensional point"))
	1 ≤ abs(axis) ≤ 3 || throw(ArgumentError("axis must be one of ±1, ±2, ±3"))
	return axis > 0 ? u[axis] : -u[-axis]
end

"""
    Projector(direction, point=(0,0,0), axis=main_axis(direction))

Represent the plane through `point` perpendicular to the finite, nonzero
`direction`. Both arguments have three coordinates. The signed dropped
axis must agree with the sign of the corresponding nonzero normal component.
Calling the projector keeps two input coordinates. Its inverse lifts those
coordinates back onto the plane, with slopes and offset stored at least in
Float64 precision. The two maps are inverses on the plane up to rounding.
"""
struct Projector{T}
	dir::Int8
	lift::NTuple{3,T}
end
@inline main_axis(p::Projector) = p.dir
struct FormalInv{X}
	x::X
end

@inline Projector(direction) = Projector(direction,(0,0,0))
function Projector(direction,point,axis::Integer=main_axis(direction))
	length(direction) == 3 || throw(DimensionMismatch("a normal must have three coordinates"))
	all(isfinite,direction) || throw(ArgumentError("normal must be finite"))
	1 ≤ abs(axis) ≤ 3 || throw(ArgumentError("axis must be one of ±1, ±2, ±3"))
	sign(direction[abs(axis)]) == sign(axis) || throw(ArgumentError(
		"projection axis must agree with a nonzero normal component"))
	length(point) == 3 || throw(DimensionMismatch("expected a three-dimensional anchor"))
	all(isfinite,point) || throw(ArgumentError("plane anchor must be finite"))
	T = promote_type(worktype(eltype(direction)),worktype(eltype(point)))
	n = ntuple(i -> T(direction[i]),Val(3))
	a = ntuple(i -> T(point[i]),Val(3))
	u,v = project2d(axis,n)
	w = n[abs(axis)]
	return Projector{T}(Int8(axis),(-u/w,-v/w,dot(n,a)/w))
end

"""
Keep the two oriented coordinates selected by `p`. Tuples, ordinary
vectors and static vectors produce their corresponding planar representation.
The input point can be anywhere in space.
"""
@inline project(p::Projector,u) = project2d(p.dir,u)
"""
Reconstruct the omitted coordinate on the projector's plane from its
two retained coordinates. Evaluate the affine formula in working precision
and convert that component once to the input scalar type. This conversion
can round or fail for restricted scalar types. Preserve the two given values.
"""
@inline function lift(p::Projector{T},u) where{T}
	length(u) == 2 || throw(DimensionMismatch("expected a two-dimensional point"))
	# Convert before multiplying: FixedPoint products must not round each
	# intermediate or the slopes stored in the projector. Round only z.
	x,y = T(u[1]),T(u[2])
	z = convert(eltype(u),muladd(p.lift[1],x,muladd(p.lift[2],y,p.lift[3])))
	p.dir == 1 && return (z,u[1],u[2])
	p.dir == 2 && return (u[2],z,u[1])
	p.dir == 3 && return (u[1],u[2],z)
	p.dir == -1 && return (z,u[2],u[1])
	p.dir == -2 && return (u[1],z,u[2])
	p.dir == -3 && return (u[2],u[1],z)
	throw(ArgumentError("invalid projector axis"))
end
@inline (p::Projector)(u) = project(p,u)
Base.inv(p::Projector) = FormalInv(p)
@inline (l::FormalInv{<:Projector})(u) = lift(l.x,u)

@inline function project(p::Projector,u::AbstractVector)
	return collect(project2d(p.dir,u))
end
@inline function lift(p::Projector,u::AbstractVector)
	length(u) == 2 || throw(DimensionMismatch("expected a two-dimensional point"))
	return collect(lift(p,(u[1],u[2])))
end
@inline lift(p::Projector, u::StaticVector{2}) =
	SVector{3,eltype(u)}(lift(p,u.data))
@inline project(p::Projector, u::StaticVector{3}) =
	SVector{2,eltype(u)}(project(p,(u.data)))
end
