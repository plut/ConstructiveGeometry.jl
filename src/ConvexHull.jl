isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :EquivalenceStructures) || include("EquivalenceStructures.jl")
isdefined(@__MODULE__, :Projectors) || include("Projectors.jl")
module ConvexHull
using LinearAlgebra
using StaticArrays

import Polyhedra; const PH = Polyhedra # for convex hull
import GLPK

using ..BasicGeometry: verify, all_are, isfinitept2, det2, canonicalize, orient2
using ..EquivalenceStructures: uniquesort!
using ..Projectors
# using MiniQhull

# `Polyhedra` interface««1
@inline polyhedra_lib(T::Type{<:Real}) =
	Polyhedra.DefaultLibrary{T}(GLPK.Optimizer)

#  # fixing an oversight in Polyhedra.jl: it has multiplications but no
#  # divisions
#  @inline Base.:(/)(h::Polyhedra.HyperPlane, α::Real) =
#  	Polyhedra.HyperPlane(h.a / α, h.β / α)

# converts a path to a matrix, with points as row:
# FIXME: add a method to force the point dimension with Val(2) etc.
# FIXME: accept iterators in addition to vectors
@inline poly_vrep(points::AbstractVector) = stack(points; dim=1)
@inline poly_vrep(points::Matrix) = points
# FIXME: accept iterators in addition to vectors
@inline poly_eltype(points::AbstractVector) = eltype(eltype(points))
@inline poly_eltype(points::Matrix) = eltype(points)

# HRepElement is the supertype of HalfSpace and HyperPlane
@inline direction(h::Polyhedra.HRepElement) = h.a
@inline function normalize(h::Polyhedra.HRepElement)
	n = norm(direction(h))
	iszero(n) ? h : typeof(h)(h.a/n, h.β/n)
end
@inline (h::Polyhedra.HRepElement)(p) = dot(h.a, p) - h.β
@inline ∈(p, h::Polyhedra.HyperPlane) = iszero(h(p))
@inline Base.convert(T::Type{<:Polyhedra.HRepElement},
		h::Polyhedra.HRepElement) = T(h.a, h.β)
"""    vpoly(points...)
Builds a `Polyhedra.polyhedron`, in vrep, from a list of points."""
@inline function vpoly(points; lib=true)
	# FIXME: pass a Val() instead of a Bool!
	if lib
		return PH.polyhedron(PH.vrep(poly_vrep(points))),
			polyhedra_lib(poly_eltype(points))
	else
		return PH.polyhedron(PH.vrep(poly_vrep(points)))
	end
end

# 2d convex hull ««1
#««2 Convex hull. FIXME later, move this to specialized file.
"""    convex_hull_list(J=Int32, points)

Returns a `Vector{J}` of the indices of points on the convex hull.
The hull is counterclockwise, starting from its minimal (lex) point.
Identical points are dropped. Loop is implicit.

Uses Andrew's monotone chain algorithm."""
@inline convex_hull_list(points) = convex_hull_list(Int32, points)
function convex_hull_list(::Type{J}, pts) where{J<:Integer}
	points = verify(all_are(isfinitept2), pts)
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

"""    convex_hull([vector of 2d points])

Returns the convex hull (as a vector of 2d points, ordered in direct
order).
"""
@inline convex_hull(points::AbstractVector{<:StaticVector{2}}) =
	points[convex_hull_list(points)]

# """
#     convex_hull(x::Geometry{3}...)
# 
# Returns the convex hull of the union of all the given solids, as a
# pair `(points, faces)`. `faces` is a list of triangles.
# """
# @inline convex_hull(x::AbstractGeometry{3}) =
# 	convex_hull(vcat([vertices(y) for y in x]...))

# this is the version using MiniQhull: #««
# convex_hull(points::AbstractVector{<:AnyVec(2)}) =
#		# Delaunay triangulation:
#		let T = MiniQhull.delaunay([p[i] for i in 1:2, p in points]),
#				N = length(points),
#				M = zeros(Bool, N, N) # ⚠ memory O(N²)
#		# mark all edges:
#		for (a,b,c) in eachcol(T)
#			b1 = points[b] - points[a]
#			c1 = points[c] - points[a]
#			d = b1[1]*c1[2] - b1[2]*c1[1] # determinant === orientation of triangle
#			if d < 0
#				M[a,b] = M[b,c] = M[c,a] = true
#			else
#				M[b,a] = M[c,b] = M[a,c] = true
#			end
#		end
#		# list of remaining edges (retrograde oriented)
#		L= sort([(i,j) for i in 1:N, j in 1:N if M[i,j] && ! M[j,i]], by=v->v[1])
#		next(i) = L[searchsorted(L, i, by=y->y[1])][1][2]
#		R = zeros(Int, length(L))
#		R[1:2] .= L[1] # initialize with first edge
#		for i in 3:length(R)
#			R[i] = next(R[i-1])
#		end
#		# returns in retrograde ordering (OpenSCAD convention):
#		points[R]
# end#»»
# this is the version using Polyhedra:««
# """
#     convex_hull([vector of 2d points])
# 
# Returns the convex hull (as a vector of 2d points).
# """
# function convex_hull(points::Union{AbstractVector{<:Vec{2}},
# 	AbstractMatrix{<:Number}})
# # M is a matrix with the points as *columns*, hence the transpose
# # below:
# 	PH = Polyhedra
# 	poly = vpoly(points)
# 	PH.removevredundancy!(poly)
# 	return Vec{2}.(collect(PH.points(poly)))
# end
# »»

# 3d convex hull««1
"""     convex_hull(vector of 3d points)

Returns the convex hull of these points, as a pair `(points, faces)`.
All the faces are triangles, oriented outwards."""
function convex_hull(pts::AbstractVector{<:StaticVector{3,T}}) where{T}
	isempty(pts) && return (points = SVector{3,T}[], faces=SVector{3,Int}[])
	M = Float64[p[j] for p in pts, j in 1:3]
	poly = PH.polyhedron(PH.vrep(M), polyhedra_lib(Float64))
	PH.removevredundancy!(poly)
	V = SVector{3,T}.(collect(PH.points(poly)))

	triangles = SVector{3,Int}[]
	for i in PH.eachindex(PH.halfspaces(poly)) # index of halfspace
		h = PH.get(poly, i)
		pts = PH.incidentpointindices(poly, i) # vector of indices of points
		vlist = [SVector{3,T}(PH.get(poly, j)) for j in pts]
		for t in triangulate_face(vlist; direction = h.a)
			push!(triangles, ntuple(k->pts[t[k]].value, 3))
		end
	end
	return (points=V, faces=triangles)
end

#»»1
export convex_hull
end # module
