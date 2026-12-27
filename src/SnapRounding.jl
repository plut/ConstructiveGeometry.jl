isdefined(@__MODULE__, :EquivalenceStructures) || include("EquivalenceStructures.jl")
isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :SpatialSorting) || include("SpatialSorting.jl")
module SnapRounding
using StaticArrays
using FixedPointNumbers
using ..EquivalenceStructures: EquivalenceStructures, uniquesort!
using ..BasicGeometry: det2, orient2, PowerOfTwo
using ..BasicGeometry.WideOps
using ..SpatialSorting: Box, intersections

# Elementary types and functions ««1

#  @inline snap(x, ε) = snap(promote(x, ε)...)
#  @inline snap(x::T, ε::T) where{T<:Integer} = x - rem(x, T(2)*ε, RoundNearest)
#  @inline snap(x::T, ε::T) where{T<:Fixed} =
#  	reinterpret(T, snap(reinterpret(x), reinterpret(ε)))
#  @inline snap(x::T, ε::T) where{T<:AbstractFloat} = round(x/(2ε)) * (2ε)

"""    snap(x, ε)
Rounds `x` to a multiple `2m ε`, returning `m`."""
@inline function snap(x::Integer, ε::PowerOfTwo)
	v = log2(ε)
	v < 0 && return x << (-v-1)
	return (x + ε) >> (1 + v)
end

@inline snap(x::Fixed{<:Integer,N}, ε::PowerOfTwo) where{N} =
	snap(reinterpret(x), ε << Val(N))
@inline snap(x::AbstractFloat, ε::PowerOfTwo) =
	round(Base.inttype(typeof(x)), ldexp(x, -log2(ε)-1), RoundNearestTiesUp)

"""    unsnap(T, m, ε)
Equivalent to `oftype(T, 2m ε)`."""
@inline function unsnap(T::Type{<:Integer}, m, ε::PowerOfTwo)
	v = log2(ε) + 1
	v < 0 && return T(m) >> -v
	return T(m) << v
end
@inline unsnap(F::Type{Fixed{T,N}}, m, ε::PowerOfTwo) where{T<:Integer, N} =
	reinterpret(F, unsnap(T, m, ε << Val(N)))
@inline unsnap(T::Type{<:AbstractFloat}, m, ε::PowerOfTwo) =
	ldexp(T(m), 1 + log2(ε))

# TODO: write non-power-of-two implementations of `snap`, `unsnap`.

default_eps(::Type{Float32}) = PowerOfTwo(Val(-12))
default_eps(::Type{Float64}) = PowerOfTwo(Val(-26))
default_eps(::Type{<:Fixed{<:Any,N}}) where{N} = PowerOfTwo(Val(-N))
default_eps(::Type{<:Integer}) = PowerOfTwo(0)

@inline _point(::Type{P}, x...) where{P} = P(x...)
@inline _point(::Type{Any}, x...) = SVector(x...)
@inline snappoint(x, ε) = SVector(snap.(x, ε)...)
@inline unsnappoint(P::Type, T::Type{<:Real}, (p, q), ε) =
	_point(P, unsnap(T, p, ε), unsnap(T, q, ε))

"A half-open pixel: [p-ε, p+ε[."
struct Pixel{P,E}
	center::P
	ε::E
end
Pixel(center) = Pixel(center, one(eltype(center)))
Base.in(point, pixel::Pixel) = all(eachindex(pixel.center)) do i
	-pixel.ε ≤ point[i] - pixel.center[i] < pixel.ε
end

"a closed segment"
struct Segment{P,Q}
	p::P
	q::Q
end

# Integer-coordinate geometry: point and segment snapping ««1
"does the line hit the pixel? as a boolean."
@inline function line_hits_pixel(v, d, ε)
	# third separating axis between line and pixel: orthogonal to the line.
	x, y = wide_mul(ε, v[1]), wide_mul(ε, v[2])
	# L is the line with direction v and equation det2(v, z) == d.
	# On the pixel [-ε,ε[ × [-ε, ε[, the extrema of det2(v, z) are ±ε‖v‖₁.
	abs(d) < abs(x) + abs(y) && return true
	# the lower-left corner also belongs to the cell:
	return d == x - y
end


"does segment hit the box? as a boolean."
function intersects(segment::Segment, pixel::Pixel)
	# uses separating axis theorem:
	# both convex bodies intersect iff, for each normal to one of their
	# faces, the projections intersect
	# there are 3 normals: horizontal, vertical (box), slanted (segment)
	a = SVector(segment.p[1] - pixel.center[1], segment.p[2] - pixel.center[2])
	b = SVector(segment.q[1] - pixel.center[1], segment.q[2] - pixel.center[2])
	left, right = a[1] < b[1] ? (a, b) : (b, a)
	ε = pixel.ε
	# first two normals: horizontal and vertical axis
	right[1] < -ε && return false
	left[1] ≥ ε && return false
	max(left[2], right[2]) < -ε && return false
	min(left[2], right[2]) ≥ ε && return false
	# if the segment is axis-aligned and both projection cross, then it hits:
	left[1] == right[1] && return true
	left[2] == right[2] && return true
	# third normal is the normal to the segment itself,
	# i.e. are all four corners of the square on the same side?
	v = right - left
	d = wide_det2(left, right)
	r = wide_mul(ε, v[1] + abs(v[2]))
	area = abs(d)
	area < r && return true # signed distance from (0,0) to line
	area > r && return false # too far!
	return d == wide_mul(ε, v[1] - v[2]) # grazing bottom-left corner
end

"""    snapintersect((a, b), (c, d))
Given two integer-coordinate segments, return either
the coordinates of the integer pixel where they properly intersect,
or `nothing`."""
function snapintersect((a, b), (c, d))
	# working on integer coordinates; we use `det2` instead of `orient2`.
	abc = wide_det2(a, b, c)
	abd = wide_det2(a, b, d)
	# if c, d are on the same side of ab, then no segment intersection:
	abc ≥ 0 && abd ≥ 0 && return nothing
	abc ≤ 0 && abd ≤ 0 && return nothing
	den = abd - abc
	cda = wide_det2(c, d, a)
	cdb = cda - den # == orient2(c, d, b)
	cda ≥ 0 && cdb ≥ 0 && return nothing
	cda ≤ 0 && cdb ≤ 0 && return nothing

	# compute the intersection point:
	# P = a + cda/(cda-cdb) (b-a) = (a*cdb + b*cda)/(cda-cdb);
	# rounding halves up.
	num, den = den > 0 ? (cda, den) : (-cda, -den)
	ab = (widen(b[1]) - widen(a[1]), widen(b[2]) - widen(a[2]))
	cd = (widen(d[1]) - widen(c[1]), widen(d[2]) - widen(c[2]))
	# for usual sizes, we can manage without widening.
	# Namely, if num < den ≤ 2^(2k+1), then the rounded numerator
	# 2*num*ab + den fits in 3k+1 signed bits;
	# this gives k = 20 for Int64, k = 41 for Int128.
	offset = one(den) << ((8sizeof(den) - 4) ÷ 3)
	# A bit-trick for checking |x| < 2^B is:
	# (x + 2^B) ∈ [0, 2^(B+1)[, i.e. has its high bits unset;
	# this is stable under bitwise `or`, thus avoiding arithmetic:
	if unsigned((ab[1] + offset)|(ab[2]+offset)|(cd[1]+offset)|(cd[2]+offset)) < 2offset
		return a .+ oftype.(a, fld.((2 * num) .* ab .+ den, 2 * den))
	else
		W = widen(typeof(den))
		numW, denW, abW = W(num), W(den), W.(ab)
		return a .+ oftype.(a, fld.((2*numW) .* abW .+ denW, 2*denW))
	end
end

# Operating on sets of points and segments ««1
# Working in integer coordinates, we don't need ε
Base.@propagate_inbounds function edge_bbox(vertices, (i, j))
	u, v = vertices[i], vertices[j]
	Box(min.(u, v), max.(u, v))
end
Base.@propagate_inbounds edge_bboxes(vertices, edges) =
	(edge_bbox(vertices, e) for  e in edges)

# Snap rounding algorithm ««1
"""    hotpixels([J = Int32,] vertices, edges; stack)
Taking as inputs integer-coordinate snapped vertices,
finds all integer pixels hit by either a vertex, or an edge intersection.
Returns:
 - `pixels`: uniquesorted list of hot pixels;
 - `pointmap`: maps input vertex to pixel index.
Optional:
 - `stack`: an allocated `Vector{NTuple{2,Int}}` buffer.
"""
@inline hotpixels(vertices, edges; kw...) =
	hotpixels(Int32, vertices, edges; kw...)
function hotpixels(J::Type{<:Integer}, vertices, edges; stack = NTuple{2,Int}[])
	# initialize the set of hot pixels by the snapped vertices:
	hot = copy(vertices)
	# append all segment intersections:
	boxes = edge_bboxes(vertices, edges)
	@inbounds for (i, j) in intersections(J, boxes; stack)
		a1, b1 = edges[i]
		a2, b2 = edges[j]
		# remove touching edges:
		(a1 == a2 || a1 == b2 || b1 == a2 || b1 == b2) && continue
		u1, v1, u2, v2 = vertices[a1], vertices[b1], vertices[a2], vertices[b2]
		# forget collapsed edges:
		(u1 == v1 || u2 == v2) && continue
		r = snapintersect((u1, v1), (u2, v2))
		!isnothing(r) && push!(hot, r)
	end
	# we don't need `pointmap` for the segment intersections:
	(names, class) = EquivalenceStructures.uniquenames(J, hot;
		maplen = length(vertices))
	return (; pixels = names, pointmap = class)
end

"""    tracechains([J = Int32,] vertices, edges, pixels; [stack])
Returns a list of, for each input edge, the `pixels` it met on its path."""
tracechains(vertices, edges, pixels; kw...) =
	tracechains(Int32, vertices, edges, pixels; kw...)
@inline function tracechains(J::Type{<:Integer}, vertices, edges, pixels;
		stack = NTuple{2,Int}[])
	# We work in integer coordinates! This removes the needs for ε > 0.
	segboxes = edge_bboxes(vertices, edges)
	pixboxes = (Box(p, p) for p in pixels)
	chains = [sizehint!(J[], 2) for _ in edges]
	@inbounds for (i, j) in intersections(J, segboxes, pixboxes; pos2=min, stack)
		a, b = edges[i]
		u, v, p = vertices[a], vertices[b], pixels[j]
		# Separating axis theorem: both convex bodies (line, pixel) intersect
		# iff, for each normal direction to one of their faces, the
		# projections intersect.
		# Of the three possible separating axes, two were already tested by
		# the tree. We test the third one only:
		#
		# Our box here has coordinates ±½. Using 2d instead makes these
		# coordinates integers, allowing the use of integer arithmetic.
		d = wide_det2(p, u, v)
		line_hits_pixel(v - u, d + d, one(eltype(p))) && push!(chains[i], J(j))
	end
	@inbounds for ((a, _), chain) in zip(edges, chains)
		length(chain) ≤ 1 && continue # should not happen; may we @assert ?
		v = vertices[a]
		# On both projections, distance from the origin increases along the chain:
		sort!(chain; by = i -> Tuple(abs.(pixels[i] .- v)))
	end
	return chains
end

"""    snapchains(J, vertices, edges)
One pass of snap rounding on the integer lattice.
Routes each input edge through the centres of all crossed hot pixels.
k
This is the hot pixel construction from [Hobby 1999]((https://doi.org/10.1016/S0925-7721(99)00021-8)."""
function snapchains(::Type{J}, vertices, edges;
		stack = sizehint!(NTuple{2,Int}[], 64)) where{J<:Integer}
	(; pixels, pointmap) = hotpixels(J, vertices, edges; stack)
	chains = tracechains(J, vertices, edges, pixels; stack)
	return (; points = pixels, pointmap, chains)
end
"""    snapround([type = Int32,] vertices, edges, ε)
Snap rounding, with indices of the given type.
Given a (messy) segment graph `(vertices, edges)`,
`vertices` being geometric and `edges` being combinatorial,
returns `(newvertices, newedges, point_map, chains)`,
where
 - `newvertices`, `newedges` form a simple segment graph,
 - `point_map` maps old vertices indices to new point indices,
 - `chains[i]` is the list of `newvertices` indices met along `edges[i]`,
   in order.

"""
snapround(vertices, edges, ε; kw...) =
	snapround(Int32, vertices, edges, ε; kw...)
function snapround(::Type{J}, vertices, edges, ε) where{J<:Integer}
	Base.require_one_based_indexing(vertices, edges)
	T = promote_type(eltype(eltype(vertices)), typeof(ε))
	snapped = [snappoint(v, ε) for v in vertices]
	(; points, pointmap, chains) = snapchains(J, snapped, edges)
	out_edges = sizehint!(NTuple{2,J}[], length(edges))
	@inbounds for chain in chains, k in 2:length(chain)
		p, q = chain[k-1], chain[k]
		p ≠ q && push!(out_edges, minmax(p, q))
	end
	return (;
		points = [unsnappoint(eltype(vertices), T, p, ε) for p in points],
		edges = uniquesort!(out_edges),
		pointmap, chains)
end
#»»1

end # module SnapRounding
