isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :Projectors) || include("Projectors.jl")
# keeping from new version:
# 1. handling degenerates triangles,
# 2. Sutherland-Hodgman 2d polygon clipping for 000 case
#    (clip_polygon)
"""    TriangleIntersections

Computing the intersection of two 2d or 3d triangles.
The triangles vertices may be of any type supporting indexation,
`cross`, and `dot`, and interaction with the `Projector` type."""
module TriangleIntersections
using LinearAlgebra
using ..BasicGeometry: det2, orient2
using ..BasicGeometry.WideOps
using ..BasicGeometry.Verification
using ..BasicGeometry.ArrayVecs
using ..Projectors
using StaticArrays

module Constants
@enum Position::Int8 begin
	interior = 0
	vertex1 = 2|4
	vertex2 = 4|1
	vertex3 = 1|2
	edge23 = 1
	edge31 = 2
	edge12 = 4
	invalid = -1
end
@inline Base.show(io::IO, a::Position) = print(io,
	(a == interior) ? "interior" : 
	(a == vertex1) ? "vertex1" : 
	(a == vertex2) ? "vertex2" : 
	(a == vertex3) ? "vertex3" : 
	(a == edge23) ? "edge23" :
	(a == edge31) ? "edge31" :
	(a == edge12) ? "edge12" : "invalid")
@inline isvertex(a::Position) = count_ones(Integer(a)) == 2
@inline isedge(a::Position) = count_ones(Integer(a)) == 1
@inline Base.:&(a::Position, b::Position) = Position(Integer(a)&Integer(b))
@inline Base.:|(a::Position, b::Position) = Position(Integer(a)|Integer(b))
@inline function Base.:<<(a::Position, i::Integer)
	j = mod(i, 3)
	return Position(((Integer(a)<<j)|(Integer(a)>>(3-j)))&7)
end
"branch-less computation of vertex or edge index."
@inline index(a::Position) = Integer(a) ≤ 3 ? Integer(a) : 7-Integer(a)
@inline index(a::Position, ::typeof(isvertex)) = 6-Integer(a)+Integer(a)>>2
@inline index(a::Position, ::typeof(isedge)) = Integer(a)-Integer(a)>>2
@inline same_edge(a::Position, b::Position) = (a & b) != interior
const vertices = (vertex1, vertex2, vertex3)
const vertices_flip = (vertex3, vertex2, vertex1)
end # module Constants
import .Constants: Position, isvertex, isedge, index, same_edge
#««1 Elementary functions


barycenter(p1, p2, λ) = p2 + λ*(p1-p2) # λp1+(1-λ)p2
@inline function barycenter((p1, w1), (p2, w2))
	# (p1*w1 + p2*w2) / (w1 + w2)
	# = p1 + w2/(w1+w2)*(p2-p1)
	den = w1 + w2
	u = p2 .- p1
	v = map(x -> oftype(x, round_div(wide_mul(x, w2), den)), u) # w2/den * u
	return p1 .+ v
end
	
# Predicates, etc.
# for norm we generally use ‖⋅‖∞, which is slightly cheaper than ‖⋅‖²:
L∞(a) = maximum(abs, a)
L∞(a, b) = L∞(b .- a)
"are points a and b identical?"
samepoint(a, b, ε) = L∞(a, b) ≤ ε
"are 2d points (a, b, c) collinear?"
collinear2(a, b, c, ε) = abs(det2(a, b, c)) ≤ ε
"are 3d points (a, b, c) collinear?"
collinear3(a, b, c, ε) = sum(abs, wide_cross(a .- b, c .- b)) ≤ ε
"distance tolerance, at the scale of the coordinates"
@inline function tolerance(a, b, ε)
	ε = verify(istolerance, ε)
	T = eltype(first(a))
	na = maximum(L∞, a)
	nb = maximum(L∞, b)
	# Coordinates of both triangles carry rounding noise;
	# the floating-point representation scales the intrinsic noise eps(T)
	# by a factor max(|a|, |b|).
	# We scale this up by 2^5 so that operations on pure noise
	# remain snapped to zero.
	return max(T(ε), 32eps(T) * max(na, nb))
end
@inline plane_tolerance(n, ε) = ε * sum(abs, n)
"tests if all vertices of `a` lie on the plane defined by `b`"
@inline function on_plane(a, b, ε)
	n = cross(b[2] - b[1], b[3] - b[1])
	δ = plane_tolerance(n, ε)
	return !iszero(n) && all(p->abs(dot(n, p-b[1])) ≤ δ, a)
end
@inline function coplanar(a, b, ε = 0)
	a, b = float_triangles(a, b)
	δ = tolerance(a, b, ε)
	return on_plane(a, b, δ) && on_plane(b, a, δ)
end

#««1 Degeneracy test
"""    degeneracy(triangle, ε)

Encodes any degeneracy of the `triangle` using the constants from `Position`:
 - `vertexᵢ`, if the `i`-th vertex is less than ε from the opposite edge,
 - `edgeᵢ`, if the `i`-th edge is shorter than ε,
 - `interior` if at least two edges are shorter than ε,
 - `invalid` if the triangle is not degenerate."""
function degeneracy(triangle, ε = zero(eltype(first(triangle))))
	ε = verify(istolerance, ε)
	(a1, a2, a3) = triangle
	v12, v23, v31 = a2 - a1, a3 - a2, a1 - a3
	d12, d23, d31 = L∞(v12), L∞(v23), L∞(v31)
	# If two
	if d12 ≤ ε
		(d23 ≤ ε || d31 ≤ ε) && return Constants.interior 
		return Constants.edge12 # a ≈ b
	elseif d23 ≤ ε
		(d31 ≤ ε) && return Constants.interior
		return Constants.edge23
	elseif d31 ≤ ε
		return Constants.edge31
	end
	n∞ = L∞(wide_cross(v12, v23))
	# Let (1,2) be the longest edge. If v3 is closer than ε (approx),
	# then this is a flat triangle.
	if d12 ≥ d23 && d12 ≥ d31 # d12 is max
		n∞ ≤ wide_mul(promote(ε, d12)...) && return Constants.vertex3
	elseif d23 ≥ d31 # d23 ≥ d31 and (d31 > d12 or d23 > d12)
		n∞ ≤ wide_mul(promote(ε, d23)...) && return Constants.vertex1
	else # d31 > d23 and (d31 > d12 or d23 > d12)
		n∞ ≤ wide_mul(promote(ε, d31)...) && return Constants.vertex2
	end

	return Constants.invalid # not degenerate
end

#««1 IntersectionData
"""    struct IntersectionData

Describes an intersection. Each point of the returned polygon
is labelled by its positions on both input simplexes,
using the enums from `TriangleIntersection.Constants`.

`P` is the point type, `N` the maximum number of entries.
"""
const IntersectionData{N,P} = ArrayVec{N,Pair{P,NTuple{2,Position}}}
pointtype(::IntersectionData{N,P}) where{N,P} = P

@inline IntersectionData{N,P}(head::Pair, tail::Pair...) where{N,P} =
	IntersectionData{N,P}((head, tail...))
@inline swap(v::IntersectionData) = map(v) do (pt, (a, b)); pt => (b, a) end

#««1 Macros
"""    @match_signs (z1, z2, z3) [(a1, a2, a3)...] [tol=ε] begin
      "000" => [code], ...
    end
Matches the 27 possible sign combinations of the first triple,
up to tolerance `ε`, modulo the dihedral group generated by
cyclic shifts of the 3 variables and global sign negation.
In each arms, the values of all triples are bound in a `let` block
to correspond to the matched pattern, and `turn ∈ 0:2`, `flip::Bool`
are bound as compile-time constants. The matched arm is returned."""
macro match_signs(etc...)
	triples = []
	tol = nothing
	@assert(length(etc) ≥ 2, "@match_signs: needs at least 2 arguments")
	for a in etc[1:end-1]
		if Meta.isexpr(a, :tuple)
			@assert(length(a.args) == 3,
				"@match_signs takes tuples of length 3, got $a")
			push!(triples, a.args)
		elseif Meta.isexpr(a, :(=)) # keyword argument
			if a.args[1] == :tol
				tol = esc(a.args[2])
			else
				error("@match_signs: unknown keyword argument '$(a.args[1])'")
			end
		else
			error("@match_signs: unknown argument '$a'")
		end
	end
	@assert(!isempty(triples), "@match_signs: needs at leat one triple")
	tol = something(tol, :(zero($(esc(triples[1][1])))))
	arm = Dict{String, Any}()
	
	@assert(Meta.isexpr(etc[end], :block),
		"@match_signs: last argument must be a `begin..end` block")
	for a in etc[end].args
		a isa LineNumberNode && continue # ignore this line
		
		@assert(Meta.isexpr(a, :call) && a.args[1] == :(=>),
			"expected `pattern => body` arms, got $a")
		pattern, rhs = a.args[2], a.args[3]
		body = Meta.isexpr(rhs, :block) ? rhs : Expr(:block, rhs)
		if pattern == :_
			arm["default"] = body
		else
			@assert(pattern isa String, "pattern must be a String")
			@assert(length(pattern) == 3,
				"pattern must be 3 character long, got $(length(pattern))")
			@assert(all(c->c in ('-', '0', '+'), pattern),
				"expected a pattern of [-0+] characters: \"$pattern\"")
			arm[pattern] = body
		end
	end
	neg = Dict('+'=>'-','-'=>'+','0'=>'0')
	function bind_arm(body, turn, flip)
		bindings = [:($(esc(:turn)) = $turn), :($(esc(:flip)) = $flip)]
		if !iszero(turn) # in julia, a `let x = x` fails because unitialized
			for t in triples
				lhs = Expr(:tuple, t...)
				rhs = Expr(:tuple, (t[mod1(i + turn, 3)] for i in 1:3)...)
				push!(bindings, esc(:($lhs = $rhs)))
			end
		end
		return Expr(:let, Expr(:block, bindings...), esc(body))
	end
	function exprfor(s)
		(a, b, c) = s
		(d, e, f) = (neg[i] for i in s)
		candidates = (
			("$a$b$c", 0, false),
			("$b$c$a", 1, false),
			("$c$a$b", 2, false),
			("$d$e$f", 0, true),
			("$e$f$d", 1, true),
			("$f$d$e", 2, true),
			("default", 0, false),
		)
		for (pattern, turn, flip) in candidates
			haskey(arm, pattern) && return bind_arm(arm[pattern], turn, flip)
		end
		error("@match_signs: missing handler for sign pattern \"$s\"")
	end
	function build(i, f, p)
		v = esc(triples[1][i])
		quote
			if     $v >  $tol; $(f(p*'+'))
			elseif $v < -$tol; $(f(p*'-'))
			else             ; $(f(p*'0'))
			end
		end # quote
	end
	expr1(p) = build(3, exprfor, p)
	expr2(p) = build(2, expr1, p)
	return build(1, expr2, "")
end
#««1 2d intersections
"""    edge_tolerance(a, b, c, ε)
Given a triangle (abc) and a distance tolerance ε, computes the
area tolerance below which a point is snapped to an edge.
"""
@inline function edge_tolerance(a, b, c, ε)
	# in `inter_touch`, we use the three areas (abp), (bcp), (cap)
	# write p = αa+βb+γc, α+β+γ=1 (barycentric coordinates), then
	# ‖p-b‖∞ ≤ (α+γ)·diameter; thus, if α,γ ≤ ε/(2 diameter), then
	# ‖p-b‖∞ ≤ ε.
	diameter = max(L∞(a, b), L∞(b, c), L∞(c, a))
	# The 0.25 bound prevents three coordinates from triggering
	# simultaneously (since at least one of α,β,γ is ≥ 1/3).
	return abs(orient2(a,b, c)) * min(ε / (2diameter), oftype(diameter, .25))
end
"""    inter_segment2_halfplane(s::IntersectionData, (p, q), l, δ)

Intersects `s` with the closed half-plane defined by `det(p,q,x) ≥ 0`,
using the edge label `l` for the line `(p, q)`.
The incoming segment is stored in a 0-2 point `IntersectionData`.
`δ` is an area tolerance.
"""
function inter_segment2_halfplane(it::IntersectionData, halfplane, l, δ)
	(b1, b2) = halfplane
	isempty(it) && return it
	X = typeof(it)
	@inbounds (a1, (u1, v1)) = it[1]
	d1 = orient2(b1, b2, a1)
	if length(it) == 1
		d1 <-δ && return X()
		d1 ≤ δ && return X(a1 => (u1, v1|l))
		return X(a1 => (u1, v1))
	end
	# length(it) == 2
	@inbounds (a2, (u2, v2)) = it[2]
	d2 = orient2(b1, b2, a2)
	# (uv) ∩ (pq) = u+(v-u)*[pqu]/[pqu-pqv]
	if d1 < -δ
		d2 <-δ && return X()
		d2 ≤ δ && return X(a2 => (u2, v2|l))
		# opposite signs: compute intersection
		c = barycenter(a1 => -d2, a2 => d1)
		return X(c => (u1&u2, (v1&v2)|l), a2 => (u2, v2))
	elseif d1 ≤ δ # a1 ∈ (pq)
		d2 <-δ && return X(a1 => (u1, v1|l))
		d2 ≤ δ && return X(a1 => (u1, v1|l), a2 => (u2, v2|l))
		return X(a1 => (u1, v1|l), a2 => (u2, v2))
	end
	# d1 > δ
	d2 <-δ && return X(a1 => (u1, v1), 
		barycenter(a1=>-d2, a2=>d1) => (u1&u2, (v1&v2)|l))
	d2 ≤ δ && return X(a1 => (u1, v1), a2 => (u2, v2|l))
	return X(a1 => (u1, v1), a2 => (u2, v2))
end
"""    inter_segment2_triangle(segment, seg_labels, tri, tri_labels, ε)
Intersection of the 2d segment with the triangle; labels are provided."""
function inter_segment2_triangle2(seg, labels_seg, tri, labels_tri, ε)
	(a1, a2) = seg
	(u1, u2) = labels_seg
	(b1, b2, b3) = tri
	δ = edge_tolerance(b1, b2, b3, ε)
	(v1, v2, v3) = labels_tri
	it0 = IntersectionData{2,typeof(a1)}(
		a1 => (u1, Constants.interior),
		a2 => (u2, Constants.interior))
	it1 = inter_segment2_halfplane(it0, (b2, b3), v2 & v3, δ)
	it2 = inter_segment2_halfplane(it1, (b3, b1), v3 & v1, δ)
	it3 = inter_segment2_halfplane(it2, (b1, b2), v1 & v2, δ)
	return it3
end

#««1 Triangle intersections
@inline float_triangles(a, b) =
	convert_triangles(promote_type(eltype(first(a)), eltype(first(b))), a, b)
@inline convert_triangles(::Type{T}, a, b) where{T<:AbstractFloat} =
	svector_triangles(SVector{3,T}, a, b)
@inline convert_triangles(::Type, a, b) =
	svector_triangles(SVector{3,Float64}, a, b)
@inline svector_triangles(P::Type{<:SVector{3}}, a, b) = map(P, a), map(P, b)
"""    inter(triangle1, triangle2, [ε = 0])
Computes the intersection of two nondegenerate 3-dimensional triangles,
as a `IntersectionData` structures. Tolerance ε is a distance.

The computations require some 3×3 determinants;
call this function only with points on float coordinates.

Loosely inspired by
[Devillers, Guigue, _Faster triangle-triangle intersection tests_;
 https://hal.inria.fr/inria-00072100/document]."""
function inter(a, b, ε = zero(eltype(eltype(a))))
	a, b = float_triangles(a, b)
	ε = tolerance(a, b, ε) # verifies `istolerance`
	a1, a2, a3 = a
	b1, b2, b3 = b
	u1, u2, u3 = Constants.vertices # vertices of A
	labels_b = Constants.vertices

	normalB = cross(b2 - b1, b3 - b1)
	@assert(!iszero(normalB), "degenerate triangle B")
	δ = plane_tolerance(normalB, ε)

	da1 = dot(normalB, a1 - b1)
	da2 = dot(normalB, a2 - b1)
	da3 = dot(normalB, a3 - b1)

	# Classify A against B's supporting plane
	# In the cases where this is enough to decide, we return already.
	# Otherwise (+--), we continue.
	return @match_signs((da1, da2, da3), (a1, a2, a3), (u1, u2, u3), tol = δ,
	begin
		"+++" => IntersectionData{6, typeof(a1)}()
		"0--" => inter_touch(a1, u1, b, labels_b, normalB, ε)
		"0+-" => inter_arrow((a1, a2, a3), (u1, u2, u3), (da1, da2, da3),
			b, labels_b, normalB, ε)
		"+00" => inter_border((a2, a3), (u2, u3), b, labels_b, normalB, ε)
		"+--" => begin
			# if `flip == true` (i.e. original match is `-++`), swap (b2, b3)
			# so that a1 is on the positive side of the supporting plane of B:
			b_oriented = flip ? (b3, b2, b1) : b
			v_oriented = flip ? Constants.vertices_flip : Constants.vertices
			inter_transverse((a1, a2, a3), (u1, u2, u3), (da1, da2, da3),
				b_oriented, v_oriented, normalB, ε)
		end
		"000" => inter_coplanar((a1, a2, a3), (u1, u2, u3), b, labels_b, normalB, ε)
	end)
end
"""    inter_transverse
Computes the intersection, assuming `a1` is on the `+` side of b
and `a2, a3` are on the `-` side.
`uᵢ` are the vertex labels of the triangle A, and `vᵢ` of B;
they have been permuted to match the vertex orders.
"""
function inter_transverse(a, labels_a, dist_a, b, labels_b, normalB, ε)
	a1, a2, a3 = a
	u1, u2, u3 = labels_a
	da1, da2, da3 = dist_a
	b1, b2, b3 = b
	v1, v2, v3 = labels_b
	# Classify B against A's supporting plane
	normalA = cross(a2 - a1, a3 - a1)
	@assert(!iszero(normalA), "degenerate triangle A")
	δ = plane_tolerance(normalA, ε)
	db1 = dot(normalA, b1 - a1)
	db2 = dot(normalA, b2 - a1)
	db3 = dot(normalA, b3 - a1)

	return @match_signs((db1, db2, db3), (b1, b2, b3), (v1, v2, v3), tol = δ,
	begin
		"+++" => IntersectionData{6, typeof(a1)}()
		"0--" => swap(inter_touch(b1, v1, a, labels_a, normalA, ε))
		"0+-" => swap(inter_arrow((b1, b2, b3), (v1, v2, v3), (db1, db2, db3),
										a, labels_a, normalA, ε))
		"+00" => swap(inter_border((b2, b3), (v2, v3), a, labels_a, normalA, ε))
		"+--" => begin
			# here we already know that `a₁` must be alone on the + side of B.
			# flipping the B triangle would change the signs of the aᵢ! forbidden.
			# instead, we permute a (3↔2): this leaves the aᵢ on the correct sides,
			# and since this reverses normalA, swaps the signs of the bᵢ as well.
			a_oriented = flip ? (a1, a3, a2) : a
			u_oriented = flip ? (u1, u3, u2) : labels_a
			da_oriented = flip ? (da1, da3, da2) : dist_a
			db_oriented = flip ? (-db1, -db2, -db3) : (db1, db2, db3)
			# direction of the common line of both planes
			line_dir = cross(normalA, normalB)
			# normalize in L∞:
			step = iszero(line_dir) ? zero(line_dir) :
				(ε / L∞(line_dir)) * line_dir
			inter_crossing(a_oriented, u_oriented, da_oriented,
				(b1, b2, b3), (v1, v2, v3), db_oriented, step)
		end
		# Due to tolerances, if A is larger than B, the vertices of B can be
		# close to A even though A crosses B's plane.
		"000" => inter_coplanar(a, labels_a, b, labels_b, cross(b2-b1, b3-b1), ε)
	end)
end
"""    inter_crossing

Computes the intersection, assuming that `a1` is alone on the `+` side of b,
and `b1` is alone on the `+` side of `a`."""
function inter_crossing(a, labels_a, dist_a, b, labels_b, dist_b, step)
	(a1, a2, a3) = a
	(u1, u2, u3) = labels_a
	(da1, da2, da3) = dist_a
	(b1, b2, b3) = b
	(v1, v2, v3) = labels_b
	(db1, db2, db3) = dist_b
	X = IntersectionData{6, typeof(a1)}

	δ(p, q) = abs(dot(step, cross(p - a1, q - b1)))
	a1b1a2 = cross(b1 - a1, a2 - a1)
	da2b2 = dot(a1b1a2, b2 - a1)
	δ22 = δ(a2, b2)
	da2b2 < -δ22 && return X()

	a1b1a3 = cross(b1 - a1, a3 - a1)
	da3b3 = dot(a1b1a3, b3 - a1)
	δ33 = δ(a3, b3)
	da3b3 > δ33 && return X()
	δ23 = δ(a2, b3)
	δ32 = δ(a3, b2)

	# Edge labels of the four piercing edges
	A1A2 = u1 & u2; A1A3 = u1 & u3
	B1B2 = v1 & v2; B1B3 = v1 & v3

	# Piercing points of A's edges on plane B, and B's edges on plane A
	# Note: `da1` and `-da2` have the same sign (both positive if unflipped,
	# both negative if flipped)
	A2(x) = barycenter(a2 => da1, a1 => -da2) => (A1A2, x)
	A3(x) = barycenter(a3 => da1, a1 => -da3) => (A1A3, x)
	B2(x) = barycenter(b2 => db1, b1 => -db2) => (x, B1B2)
	B3(x) = barycenter(b3 => db1, b1 => -db3) => (x, B1B3)

	# Devillers–Guigue Fig. 5 symbolic interval-overlap decision tree
	da2b3 = dot(a1b1a2, b3 - a1)
	if da2b3 < -δ23
		da2b2 ≤ δ22 && return X(B2(A1A2))
		da3b2 = dot(a1b1a3, b2 - a1)

		da3b2 < -δ32 && return X(A2(Constants.interior), B2(Constants.interior))
		da3b2 ≤ δ32  && return X(A2(Constants.interior), B2(A1A3))
		return X(A2(Constants.interior), A3(Constants.interior))
	elseif da2b3 ≤ δ23 # B3 lies on edge [a1, a2]
		da3b2 = dot(a1b1a3, b2 - a1)
		da3b2 < -δ32 && return X(B3(A1A2), B2(Constants.interior))
		da3b2 ≤ δ32 && return X(B3(A1A2), B2(A1A3))
		return X(B3(A1A2), A3(Constants.interior))
	elseif da3b3 < -δ33
		da3b2 = dot(a1b1a3, b2 - a1)
		da3b2 < -δ32 && return X(B3(Constants.interior), B2(Constants.interior))
		da3b2 ≤ δ32  && return X(B3(Constants.interior), B2(A1A3))
		return X(B3(Constants.interior), A3(Constants.interior))
	end
	@assert da3b3 ≤ δ33
	return X(B3(A1A3)) # B3 lies on edge [a1, a3]
end
"""    inter_touch(a1, u1, b, normalB, ε)

Returns the intersection when triangle `A` touches the supporting plane of `B`
at the single vertex `a1` (with label `u1`).
"""
function inter_touch(a1, u1, (b1, b2, b3), labels_b, normalB, ε)
	X = IntersectionData{6, typeof(a1)}
	proj = AxisProjector(normalB)
	v1, v2, v3 = labels_b

	pa1 = proj(a1)
	(pb1, pb2, pb3) = proj.((b1, b2, b3))
	δ = edge_tolerance(pb1, pb2, pb3, ε)

	d12 = orient2(pb1, pb2, pa1)
	d12 < -δ && return X()
	
	d23 = orient2(pb2, pb3, pa1)
	d23 < -δ && return X()
	
	d31 = orient2(pb3, pb1, pa1)
	d31 < -δ && return X()

	if d12 ≤ δ # pa1 ∈ [pb1, pb2]
		d23 ≤ δ && return X(a1 => (u1, v2)) # pa1 ≈ pb2
		d31 ≤ δ && return X(a1 => (u1, v1)) # pa1 ≈ pb1
		return X(a1 => (u1, v1 & v2))
	elseif d23 ≤ δ # pa1 ∈ ]pb2, pb3]
		d31 ≤ δ && return X(a1 => (u1, v3)) # pa1 ≈ pb3
		return X(a1 => (u1, v2 & v3))
	elseif d31 ≤ δ # pa1 ∈ ]pb3, pb1[
		return X(a1 => (u1, v3 & v1))
	end
	return X(a1 => (u1, Constants.interior))
end
@inline function lift(proj, it::IntersectionData)
	# we can't just `map` since we extend from IntersectionData{2}
	# to IntersectionData{6}:
#  	return map(((p, label),)->(section(p) => label), it)
	section = inv(proj)
	P = typeof(section(zero(pointtype(it))))
	X = IntersectionData{6,P}
	return append!(X(), (section(p) => label for (p, label) in it))
end
"""    inter_arrow(a, labels_a, dist_a, b, normalB, ε)

Computes the intersection when the supporting plane of `B` cuts triangle `A`
through vertex `a1` (`|da1| ≤ ε`) and the opposite edge `(a2, a3)`."""
function inter_arrow((a1, a2, a3), (u1, u2, u3), (da1, da2, da3),
		(b1, b2, b3), labels_b, normalB, ε)
	proj = AxisProjector(normalB, b1)
	@assert abs(da1) ≤ plane_tolerance(normalB, ε)

	(pa1, pa2, pa3, pb1, pb2, pb3) = proj.((a1, a2, a3, b1, b2, b3))
	# Interior of segment (a2, a3) pierces plane B
	# (`da2` and `da3` have opposite signs):
	c = barycenter(pa2 => -da3, pa3 => da2)
	it = inter_segment2_triangle2((pa1, c), (u1, u2 & u3),
		(pb1, pb2, pb3), labels_b, ε)
	return lift(proj, it)
end
"""    inter_border(seg_a, labels_seg_a, b, labels_b, normalB, ε)

Computes the intersection when edge `(a2, a3)` (with labels `u2,u3`)
lies on the supporting plane of `B`."""
function inter_border((a2, a3), (u2, u3), (b1, b2, b3), labels_b, normalB, ε)
	proj = AxisProjector(normalB, b1)
	(pa2, pa3, pb1, pb2, pb3) = proj.((a2, a3, b1, b2, b3))

	it = inter_segment2_triangle2((pa2, pa3), (u2, u3),
		(pb1, pb2, pb3), labels_b, ε)
	return lift(proj, it)
end
"""    inter_coplanar(tri_a, labels_a, tri_b, labels_b, normalB, ε)
Computes intersection when both triangles are coplanar."""
@inline function inter_coplanar((a1, a2, a3), labels_a, (b1, b2, b3),
		labels_b, normalB, ε)
	proj = AxisProjector(normalB, b1)
	(pa1, pa2, pa3, pb1, pb2, pb3) = proj.((a1, a2, a3, b1, b2, b3))
	(u1, u2, u3) = labels_a
	if orient2(pa1, pa2, pa3) < 0
		# if the triangles have opposite orientations
		it = inter_triangle2((pa3, pa2, pa1), (u3, u2, u1),
			(pb1, pb2, pb3), labels_b, ε)
	else
		it = inter_triangle2((pa1, pa2, pa3), labels_a,
			(pb1, pb2, pb3), labels_b, ε)
	end
	return lift(proj, it)
end
"""    inter_triangle2(a, labels_a, b, labels_b, ε = 0)

Computes the intersection polygon (0 to 6 vertices)
of two counterclockwise 2D triangles.
Uses Sutherland-Hodgman's clippping: triangle `a` is successively clipped
by each of the half-planes defining `b`.
"""
function inter_triangle2((a1, a2, a3), labels_a, (b1, b2, b3), labels_b,
	ε = zero(eltype(a1)))
	(u1, u2, u3) = labels_a
	(v1, v2, v3) = labels_b
	P = typeof(a1)
	poly0 = IntersectionData{6, P}(
		a1 => (u1, Constants.interior),
		a2 => (u2, Constants.interior),
		a3 => (u3, Constants.interior))
	δ = edge_tolerance(b1, b2, b3, ε)
	poly1 = inter_polygon2_halfplane(poly0, (b2, b3), v2 & v3, δ)
	poly2 = inter_polygon2_halfplane(poly1, (b3, b1), v3 & v1, δ)
	poly3 = inter_polygon2_halfplane(poly2, (b1, b2), v1 & v2, δ)
	return poly3
end
"""    inter_polygon2_halfplane(poly::IntersectionData{6, P}, (b1, b2), l, ε)

Clips a convex polygon `poly` (up to 6 vertices)
against the closed half-plane `orient2(b1, b2, x) ≥ 0`;
`l` is the edge label for the line `(b1b2)`,
and `δ` is the area tolerance.
"""
function inter_polygon2_halfplane(poly::IntersectionData{6}, (b1, b2), l, δ)
	X = typeof(poly)
	n = length(poly)
	n == 0 && return X()
	n ≤ 2 && return inter_segment2_halfplane(poly, (b1, b2), l, δ)

	out = X()
	@inbounds begin
		a_prev, (u_prev, v_prev) = poly[n]
		d_prev = orient2(b1, b2, a_prev)

		for i in 1:n
			a_curr, (u_curr, v_curr) = poly[i]
			d_curr = orient2(b1, b2, a_curr)

			if d_prev < -δ
				if d_curr > δ
					c = barycenter(a_prev => -d_curr, a_curr => d_prev)
					push!(out, c => (u_prev & u_curr, (v_prev & v_curr) | l))
				end
			elseif d_prev ≤ δ
				push!(out, a_prev => (u_prev, v_prev | l))
			else
				push!(out, a_prev => (u_prev, v_prev))
				if d_curr < -δ
					c = barycenter(a_prev => -d_curr, a_curr => d_prev)
					push!(out, c => (u_prev & u_curr, (v_prev & v_curr) | l))
				end
			end

			a_prev, u_prev, v_prev, d_prev = a_curr, u_curr, v_curr, d_curr
		end
	end
	return out
end
#»»1
end # module TriangleIntersections
