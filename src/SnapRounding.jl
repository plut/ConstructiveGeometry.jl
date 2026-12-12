isdefined(@__MODULE__, :PlanarGeometry) || include("PlanarGeometry.jl")
isdefined(@__MODULE__, :SpatialSorting) || include("SpatialSorting.jl")
module SnapRounding
using StaticArrays
using FixedPointNumbers
using ..PlanarGeometry: det2, orient2, uniquesort!, wide_mul
using ..SpatialSorting: Box, intersections

# Elementary types and functions ««1

#  @inline snap(x, ε) = snap(promote(x, ε)...)
#  @inline snap(x::T, ε::T) where{T<:Integer} = x - rem(x, T(2)*ε, RoundNearest)
#  @inline snap(x::T, ε::T) where{T<:Fixed} =
#  	reinterpret(T, snap(reinterpret(x), reinterpret(ε)))
#  @inline snap(x::T, ε::T) where{T<:AbstractFloat} = round(x/(2ε)) * (2ε)

struct PowerOfTwo{T} <: Real
	log::T
end
@inline Base.log2(::PowerOfTwo{Val{N}}) where{N} = N
@inline Base.log2(ε::PowerOfTwo{<:Integer}) = ε.log
@inline (T::Type{<:Integer})(ε::PowerOfTwo) = one(T) << log2(ε)
@inline (::Type{Fixed{T,N}})(ε::PowerOfTwo) where{T,N} =
	reinterpret(Fixed{T,N}, T(ε << Val(N)))
@inline (T::Type{<:AbstractFloat})(ε::PowerOfTwo) = ldexp(one(T), log2(ε))

Base.promote_rule(::Type{<:PowerOfTwo},
	T::Type{<:Union{AbstractFloat,Integer,Fixed}}) = T

@inline Base.:(<<)(::PowerOfTwo{Val{N}}, ::Val{S}) where{N,S} =
	PowerOfTwo(Val(N+S))
@inline Base.:(<<)(ε::PowerOfTwo{<:Integer}, ::Val{S}) where{S} =
	PowerOfTwo(log2(ε) + S)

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
	round(Base.inttype(typeof(x)), ldexp(x, -log2(ε)-1))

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
	d = det2(left, right)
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
	abc = orient2(a, b, c)
	abd = orient2(a, b, d)
	# if c, d are on the same side of ab, then no segment intersection:
	abc ≥ 0 && abd ≥ 0 && return nothing
	abc ≤ 0 && abd ≤ 0 && return nothing
	den = abd - abc
	cda = orient2(c, d, a)
	cdb = cda - den # == orient2(c, d, a)
	cda ≥ 0 && cdb ≥ 0 && return nothing
	cda ≤ 0 && cdb ≤ 0 && return nothing

	# compute the intersection point: P = a + cda/(cda-cdb) (b-a)
	# = (a*cdb + b*cda)/(cda-cdb)
	num, den = den > 0 ? (cda, den) : (-cda, -den)
	ab = (widen(b[1]) - widen(a[1]), widen(b[2]) - widen(a[2]))
	cd = (widen(d[1]) - widen(c[1]), widen(d[2]) - widen(c[2]))
	# for usual sizes (up to 2^20 base units; 1m in real size),
	# we can manage without widening.
	# A bit-trick for checking |x| < 2^20 is:
	# (x + 2²⁰) ∈ [0, 2²¹[, i.e. has its high bits unset;
	# this is stable under bitwise or, thus avoiding arithmetic:
	offset = 1<<20
	if typeof(den) == Int64 &&
		unsigned((ab[1]+offset)|(ab[2]+offset)|(cd[1]+offset)|(cd[2]+offset)) < 2offset
		return a .+ oftype.(a, fld.((2 * num) .* ab .+ den, 2 * den))
	else
		W = widen(typeof(den))
		numW, denW, abW = W(num), W(den), W.(ab)
		return a .+ oftype.(a, fld.((2*numW) .* abW .+ denW, 2*denW))
	end
end

"""    split_edge!(tree, points, u, v, ε, found_buf, todo_buf, hits_buf)
Finds all hot pixels in `tree` whose (half-open) pixel box intersects 
"""
# Operating on sets of points and segments ««1
Base.@propagate_inbounds function edge_bbox(vertices, (i, j),
		ε = zero(eltype(eltype(vertices))))
	u, v = vertices[i], vertices[j]
	Box(min.(u, v), max.(u, v) .+ ε)
end
Base.@propagate_inbounds edge_bboxes(vertices, edges, ε...) =
	(edge_bbox(vertices, e, ε...) for  e in edges)

"""    deduplicate([type = Int32,] vertices; [maplen])
Groups vertices which snaps to the same pixel. Returns a tuple:
 - `pixels`: sorted (lex) vector of pixels containing at least one vertex;
 - `pointmap`: maps vertex index to pixel index.
Optional:
 - `maplen`: `pointmap` will only be defined up to this length.
"""
deduplicate(vertices; kw...) = deduplicate(Int32, vertices; kw...)
function deduplicate(J::Type{<:Integer}, vertices; maplen = length(vertices))
	isempty(vertices) && return (; pixels = eltype(vertices)[], pointmap = J[])
	perm = sortperm(vertices)
	pixels = sizehint!(eltype(vertices)[], length(vertices))
	pointmap = Vector{J}(undef, maplen)
	@inbounds begin
		i = perm[1]
		last_seen = vertices[i]
		push!(pixels, last_seen)
		(i ≤ maplen) && (pointmap[i] = one(J))
		for (k, i) in Iterators.drop(pairs(perm), 1)
			v = vertices[i]
			if v ≠ last_seen
				last_seen = v
				push!(pixels, v)
			end
			if i ≤ maplen
				pointmap[i] = J(length(pixels))
			end
		end
	end
	return (; pixels, pointmap)
end

# Snap rounding algorithm ««1
"""    hotpixels([J = Int32,] vertices, edges; stack)
Taking as inputs integer-coordinate snapped vertices,
finds all integer pixels hit by either a vertex, or an edge intersection.
Returns:
 - `pixels`: uniquesorted list of hot pixels;
 - `pointmap`: maps input vertex to pixel index;
 - `tree`: the `BoxTree` built on the edges.
"""
@inline hotpixels(vertices, edges; kw...) =
	hotpixels(Int32, vertices, edges; kw...)
function hotpixels(J::Type{<:Integer}, vertices, edges; stack = NTuple{2,Int}[])
	# initialize the set of hot pixels by the snapped vertices:
	hot = copy(vertices)
	# append all segment intersections:
	boxes = edge_bboxes(vertices, edges)
	@inbounds for (i, j) in intersections(boxes; stack)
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
	return deduplicate(J, hot; maplen = length(vertices))
end

"""    tracechains([J = Int32,] vertices, edges, pixels; [stack])
Returns a list of, for each input edge, the `pixels` it met on its path."""
tracechains(vertices, edges, pixels; kw...) =
	tracechains(Int32, vertices, edges, pixels; kw...)
@inline function tracechains(J::Type{<:Integer}, vertices, edges, pixels;
		stack = NTuple{2,Int}[])
	ε = one(eltype(eltype(pixels)))
	segboxes = edge_bboxes(vertices, edges, ε)
	pixboxes = (Box(p, p .+ ε) for p in pixels)
	chains = [sizehint!(J[], 2) for _ in edges]
	@inbounds for (i, j) in intersections(segboxes, pixboxes; pos2 = min, stack)
			a, b = edges[i]
			seg = Segment(vertices[a], vertices[b])
			intersects(seg, Pixel(pixels[j], ε)) && push!(chains[i], J(j))
	end
	@inbounds for ((a, _), chain) in zip(edges, chains)
		length(chain) ≤ 1 && continue # should not happen; may we @assert ?
		v = vertices[a]
		# sort by L∞ distance from the starting point
		sort!(chain; by= let v=v; i->maximum(abs.(pixels[i] .- v)) end)
	end
	return chains
end

"""    snapround([type = Int32,] vertices, edges, ε)
Snap rounding. Given a (messy) segment graph `(vertices, edges)`,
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
	stack = sizehint!(NTuple{2,Int}[], 64)
	snapped = [snappoint(v, ε) for v in vertices]
	(; pixels, pointmap) = hotpixels(J, snapped, edges; stack)
	chains = tracechains(J, snapped, edges, pixels; stack)
	out_edges = sizehint!(NTuple{2,J}[], length(edges))
	@inbounds for chain in chains, k in 2:length(chain)
		p, q = chain[k-1], chain[k]
		p ≠ q && push!(out_edges, minmax(p, q))
	end
	return (;
		points = [unsnappoint(eltype(vertices), T, p, ε) for p in pixels],
		edges = uniquesort!(out_edges),
		pointmap, chains)
end

"""    snap_round!(points, segments, ε)

Simplifies the 2d straight-line graph given by the geometric `points`
and the combinatorial `segments`.
Updates `points`, `segments` to the new configuration.
In addition, returns `(point_map, chains)`;
`point_map` maps old point index to new point index,
while `segment_map[i]` is the list of new point indices along old segment `i`.

Uses Halperin-Packer's Iterated Snap Rounding algorithm on a L∞-grid
of spacing `2ε`.
"""
function snap_round!(points, segments, ε = default_eps(eltype(eltype(points))))
	Base.require_one_based_indexing(points, segments)
	P = eltype(points)                          # point type
	T = promote_type(eltype(points), typeof(ε)) # coord type
	J = typeof(first(first(segments)))          # index type
	εT = T(ε)
	isempty(segments) && return J[], Vector{J}[]
end

#»»1

end # module SnapRounding
