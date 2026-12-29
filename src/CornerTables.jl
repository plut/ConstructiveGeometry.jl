isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :Projectors) || include("Projectors.jl")
isdefined(@__MODULE__, :NamedIndices) || include("NamedIndices.jl")
isdefined(@__MODULE__, :EquivalenceStructures) || include("EquivalenceStructures.jl")
# FIXME: see 41b9106 for basic ops (Co
"""    CornerTables

Exports: `CornerTable` type.

Representation of triangular meshes as corner tables.
This module implements only the combinatorial (topological) operations.
For the geometric operations, see `TriangularMeshes`.

References:
 - data structure: [Rossignac 2001](https://www.cc.gatech.edu/~jarek/papers/CornerTableSMI.pdf))
 - non-manifold extensions: [Shin et al 2004](https://www.researchgate.net/profile/Hayong_Shin/publication/4070748_Efficient_topology_construction_from_triangle_soup/links/55efd5b408ae199d47c02cd2.pdf))
"""
module CornerTables
using ..BasicGeometry: _throw_argerror
using ..NamedIndices
using ..EquivalenceStructures: EquivalenceStructures, constant_runs,
	uniquesort!

# For a mesh with `n` vertices, `c` connected components, and genus `g`,
# we will find
#  * 2n - 4c + 4g faces,
#  * 6n - 12c + 12g half-edges,
#  * 3n - 6c + 6g edges.
#««1 Helper functions: try_sizehint, maybe_collect
@inline _try_length(itr, ::Union{Base.HasLength,Base.HasShape}) = length(itr)
@inline _try_length(itr, _) = missing
@inline try_length(itr) = _try_length(itr, Base.IteratorSize(itr))
@inline try_sizehint!(v, ::Missing) = v
@inline try_sizehint!(v, n::Integer) = sizehint!(v, n)

@inline maybe_collect(::Type{T}, v::AbstractVector{T}) where{T} = v
@inline maybe_collect(::Type{T}, v) = collect(T, v)

"""    compact_indices!(indices, n) do x; ... end

ASSUMES `indices` IS SORTED.
For each successive value `i ∈ indices,` apply the supplied
function `f(n, i₁)`, `f(n-1, i₂)`.
This is used for moving some elements marked for deletion
to the end of the containing array.
"""
function compact_indices!(f, indices::AbstractVector{T}, n::Integer) where{T}
	lo, hi = 1, length(indices)
	cursor = T(n)
	while lo ≤ hi
		if indices[hi] == cursor # don't need to 
			hi-= 1
		else
			f(cursor, indices[lo])
			lo+= 1
		end
		cursor-= one(T)
	end
	return Integer(cursor)
end

#««1 Data structure
#««2 `RepeatVector`
"""    RepeatVector{T}

An infinite-length vector with constant value."""
struct RepeatVector{T} <: AbstractVector{T}
	elt::T
end
# this vector should always be used on secondary struct fields:
@inline Base.length(v::RepeatVector) = error("no length!")
# and never iterated, of course
@inline Base.getindex(v::RepeatVector, ::Integer) = v.elt
@inline Base.checkbounds(::Type{Bool}, ::RepeatVector, _) = true
@inline Base.sizehint!(v::RepeatVector, _) = v
@inline Base.resize!(v::RepeatVector, _) = v
@inline Base.getindex(v::RepeatVector, ::AbstractVector) = v
@inline function Base.append!(v::RepeatVector, w::RepeatVector)
	v.elt == w.elt ||
		_throw_argerror("RepeatVector should have the same element")
	return v
end
@inline Base.map(f, v::RepeatVector) = RepeatVector(f(v.elt))

const NothingVector = RepeatVector{Nothing}
@inline NothingVector() = NothingVector(nothing)
@inline NothingVector(::UndefInitializer, _) = NothingVector()
@inline Base.setindex!(::NothingVector, ::Nothing, ::Integer) = nothing

#««2 Type definition: named indices and `CornerTable`
@NamedIndex Vertex v
@NamedIndex Corner c
@NamedIndex Fan k
@NamedIndex Face f
@NamedIndex Side s
# Older naming scheme:
#  @NamedIndex Edge e
#  @NamedIndex Cell c
#  @NamedIndex Node n

"""    ismultiple(corner)

By convention, opposite corners are stored as:
 * 0, for an open (border) edge;
 * `-c`, for a multiple edge;
 * `c`, for a simple edge (i.e. when `opposite(opposite(c)) == c`)."""
@inline ismultiple(c::Corner) = Integer(c) < 0
@inline issimple(c::Corner) = Integer(c) > 0
@inline isboundary(c::Corner) = iszero(Integer(c))

@inline isisolated(k::Fan) = iszero(Integer(k))

@inline function face_side(c::Corner)
	n = Integer(c)
	q, r = fldmod1(n, oftype(n, 3))
	return Face(q), Side(r)
end
@inline function face(c::Corner)
	n = Integer(c)
	return Face(fld1(n, oftype(n, 3)))
end
@inline lastcorner(f::Face{J}) where{J} = Corner(J(3*Integer(f)))
@inline function Corner(f::Face, s::Side)
	q, r = Integer(f), Integer(s)
	return Corner(oftype(q, 3) * (q - one(q)) + r)
end
"""    next(corner)

Implicit storage. Cycles mod 3: 1→2→3→1, etc."""
@inline function next(c::Corner)
	m = Integer(c)
	return Corner(oftype(m, iszero(m % 3) ? m - 2 : m + 1))
end
@inline function prev(c::Corner)
	m = Integer(c)
	return Corner(oftype(m, isone(m % 3) ? m + 2 : m - 1))
end
"""    next_prev(corner)

Computes both `next` and `prev` in a single operation."""
@inline function next_prev(c::Corner)
	m = Integer(c)
	r = m % 3
	n = iszero(r) ? m - 2 : m + 1
	p = isone(r) ? m + 2 : m - 1
	return Corner(oftype(m, n)), Corner(oftype(m, p))
end
"""    CornerTable{J}

An enlarged corner table, storing the following data:
 - per vertex: its geometric site, and the index of any fan at this vertex;
 - per corner: the index of its opposite corner, and of the containing fan;
 - per fan: the index of the first edge, next fan, and the attached vertex.
 - per face: attribute data

Sign conventions:
 - opposite edge < 0 signals a multiple edge (chained circularly).
"""
struct CornerTable{J<:Signed,P,A}
	# per vertex:
	site::Vector{P} # → geometry
	anyfan::Vector{Fan{J}}
	# per corner:
	opposite::Vector{Corner{J}}
	fan::Vector{Fan{J}}
	# per fan:
	nextfan::Vector{Fan{J}}
	firstcorner::Vector{Corner{J}}
	vertex::Vector{Vertex{J}}
	# TODO. attribute per face, possibly indexing into a global attr table.
	attr::A
end

@inline indextype(::Type{<:CornerTable{J}}) where{J} = J
@inline indextype(::CornerTable{J}) where{J} = J
@inline pointtype(::Type{<:CornerTable{J,P}}) where{J,P} = P
@inline pointtype(::CornerTable{J,P}) where{J,P} = P

@inline CornerTable{J,P}(::UndefInitializer, nv, nf, nk, a) where{J,P} =
	CornerTable{J,P,typeof(a)}(
		Vector{P}(undef, nv), Vector{Fan{J}}(undef, nv),
		Vector{Corner{J}}(undef, 3nf), Vector{Fan{J}}(undef, 3nf),
		Vector{Fan{J}}(undef, nk), Vector{Corner{J}}(undef, nk),
			Vector{Vertex{J}}(undef, nk), a)
#««2 Storage
@inline nvertices(t::CornerTable) = indextype(t)(length(t.site))
@inline function nvertices!(t::CornerTable, n)
	m = indextype(t)(n)
	resize!(t.site, m)
	resize!(t.anyfan, m)
	return t
end
@inline ncorners(t::CornerTable) = indextype(t)(length(t.opposite))
@inline allcorners(t::CornerTable{J}) where{J} =
	reinterpret(Corner{J}, one(J):J(ncorners(t)))
@inline nfaces(t::CornerTable) = indextype(t)(fld(length(t.opposite), 3))
@inline function nfaces!(t::CornerTable, n)
	f = indextype(t)(n)
	m = oftype(f, 3)*f
	resize!(t.opposite, m)
	resize!(t.fan, m)
	resize!(t.attr, n)
	return t
end
@inline nfans(t::CornerTable) = indextype(t)(length(t.nextfan))
@inline function nfans!(t::CornerTable, n)
	m = indextype(t)(n)
	resize!(t.nextfan, m)
	resize!(t.firstcorner, m)
	resize!(t.vertex, m)
	return t
end

#««2 Accessors
@inline site(t::CornerTable, v::Vertex) = t.site[Integer(v)]
@inline site!(t::CornerTable, v::Vertex, x) = t.site[Integer(v)] = x
@inline anyfan(t::CornerTable, v::Vertex) = t.anyfan[Integer(v)]
@inline anyfan!(t::CornerTable, v::Vertex, x) = t.anyfan[Integer(v)] = x

@inline opposite(t::CornerTable, c::Corner) = t.opposite[Integer(c)]
@inline opposite!(t::CornerTable, c::Corner, x) = t.opposite[Integer(c)] = x
@inline fan(t::CornerTable, c::Corner) = t.fan[Integer(c)]
@inline fan!(t::CornerTable, c::Corner, x) = t.fan[Integer(c)] = x

@inline nextfan(t::CornerTable, k::Fan) = t.nextfan[Integer(k)]
@inline nextfan!(t::CornerTable, k::Fan, x) = t.nextfan[Integer(k)] = x
@inline firstcorner(t::CornerTable, k::Fan) = t.firstcorner[Integer(k)]
@inline firstcorner!(t::CornerTable, k::Fan, x) =
	t.firstcorner[Integer(k)] = x
@inline vertex(t::CornerTable, k::Fan) = t.vertex[Integer(k)]
@inline vertex!(t::CornerTable, k::Fan, x) = t.vertex[Integer(k)] = x

@inline attr(t::CornerTable, f::Face) = t.attr[Integer(f)]
@inline attr!(t::CornerTable, f::Face, x) = t.attr[Integer(f)] = x
@inline attrs!(t::CornerTable{J,P,A}, a::A) where{J,P,A} =
	a === t.attr ? t : typeof(t)(t.site, t.anyfan, t.opposite, t.fan,
			t.nextfan, t.firstcorner, t.vertex, a)

@inline apex(t::CornerTable, c::Corner) = vertex(t, fan(t, c))

"""    pushfan!(t, corner, vertex)

Appends a fan (starting at `corner`, containing `vertex`),
and returns its `Fan` index."""
@inline function pushfan!(t::CornerTable, c::Corner, v::Vertex)
	push!(t.firstcorner, c)
	push!(t.vertex, v)
	k1 = Fan(indextype(t)(length(t.vertex))) # our new fan
	k0 = anyfan(t, v) # previous fan here, if any.
	if isisolated(k0) # no previous fan; we link k1 → k1
		push!(t.nextfan, k1)
		anyfan!(t, v, k1)
	else # there was a previous k1; we insert k0 after k1
		push!(t.nextfan, nextfan(t, k0))
		nextfan!(t, k0, k1)
	end
	return k1
end

"""    face_vertices(t, faces)
Returns a Vector of all vertices incident to the provided `faces`."""
function face_vertices(t::CornerTable{J}, faces) where{J}
	v = try_sizehint!(Vertex{J}[], 3*try_length(faces))
	for f in faces
		c = lastcorner(f)
		push!(v, apex(t, c-2), apex(t, c-1), apex(t, c))
	end
	return v
end
#««2 Radial walking: opposites!, unlink_corner!
"""    opposites!(t, corners)

Link together the list of `corners`, depending on its length:
 - for a single corner, mark it as a border;
 - for a corner pair, make a simple edge;
 - for at least 3 corners, make a multiple edge.
TODO: add an optional matching iterator on vertices for reporting
reversed edges.
"""
function opposites!(t, corners)
	c1 = first(corners)
	if length(corners) == 1 # isolated edge!
		opposite!(t, c1, zero(c1))
		return
	end
	cn = last(corners)
	if length(corners) == 2
		opposite!(t, c1, cn)
		opposite!(t, cn, c1)
		return
	end
	c = c1
	for c2 in Iterators.drop(corners, 1)
		opposite!(t, c, -c2)
		c = c2
	end
	opposite!(t, cn, -c1)
end
"""    multi_prev(t, corner, [start], [next])
For a multiple-edge corner, finds the corner *preceding* c in the loop.
Optionally, we can give a bit of headstart on the loop.
"""
@inline function multi_prev(t::CornerTable, c::Corner,
		start = c, next=-opposite(t, start))
	while next ≠ c
		start, next = next, -opposite(t, next)
	end
	return start
end
"""    unlink_corner!(t, corner)

Removes a single corner from the `opposite` chain around an edge.
Does not update fans."""
function unlink_corner!(t::CornerTable, c::Corner)
	op = opposite(t, c)
	# if the corner is already isolated, we have nothing to do:
	isboundary(op) && return
	if issimple(op) # simple edge → bounary edge
		opposite!(t, op, zero(c))
	else
		# this is a multiple edge, we just need to detach it from the cycle
		c1 = -op
		c2 = -opposite(t, c1)
		if c2 == c # special case: border of a double-sheet
			opposite!(t, c1, zero(c))
		else
			c3 = -opposite(t, c2)
			if c3 == c # cycle of 3 edges becomes simple
				opposite!(t, c1, c2)
				opposite!(t, c2, c1)
			else # cycle of ≥ 4 edges remains multiple; detach `c` from it:
				opposite!(t, multi_prev(t, c, c2, c3), op)
			end
		end
	end
	opposite!(t, c, zero(c))
	return
end
@inline function unlink_face!(t::CornerTable, f::Face)
	c = lastcorner(f)
	unlink_corner!(t, c)
	unlink_corner!(t, c-1)
	unlink_corner!(t, c-2)
end
#««2 Star-like walking: fan_start, star, unlink_fan
"an iterator over all fans over a vertex"
struct FansIterator{T,J}
	table::T
	start::Fan{J}
end
@inline Base.IteratorSize(::Type{<:FansIterator}) = Base.SizeUnknown()
@inline function Base.iterate(i::FansIterator)
	isisolated(i.start) && return nothing
	return (i.start, nextfan(i.table, i.start))
end
@inline function Base.iterate(i::FansIterator, k)
	k == i.start && return nothing
	return (k, nextfan(i.table, k))
end
@inline fans(t::CornerTable, v::Vertex) = FansIterator(t, anyfan(t, v))

"""    fan_start(t, corner)

If the fan containing `corner` is closed, returns `(corner, true)`.
Otherwise, returns its first corner and `false`."""
@inline function fan_start(t::CornerTable, c0::Corner)
	c = c0
	# walk *backwards* along the fan to find its first corner:
	while true
		c_op = opposite(t, prev(c))
		!issimple(c_op) && return c, false
		c = prev(c_op)
		c == c0 && return c, true
	end
end
"an iterator over the star of a fan"
struct StarIterator{T,J}
	table::T
	start::Corner{J}
end
@inline Base.IteratorSize(::Type{<:StarIterator}) = Base.SizeUnknown()
@inline Base.iterate(s::StarIterator) = (s.start, next(s.start))
@inline function Base.iterate(s::StarIterator, c)
	c_op = opposite(s.table, c)
	!issimple(c_op) && return nothing
	c1, c2 = next_prev(c_op)
	c1 == s.start && return nothing
	return c1, c2
end
"""    star(t, corner)

Iterates over the star of a fan."""
@inline star(t::CornerTable, c::Corner) = StarIterator(t, c)
@inline star(t::CornerTable, k::Fan) = StarIterator(t, abs(firstcorner(t, k)))
"""    prev_fan(t, fan, [start], [next])
Finds the *previous* fan in the circularly linked list.
Optionally, can be given a bit of headstart in the loop.
"""
@inline function prev_fan(t::CornerTable, start::Fan,
		next::Fan = nextfan(t, start))
	k = start
	while next ≠ start
		k, next = next, nextfan(t, next)
	end
	return k
end
"""    replace_in_loop!(t, fan1 => fan2)
In the circular fan list, replaces the pointer to `fan1`
by a pointer to `fan2`."""
@inline function replace_in_loop!(t, (src, dest)::Pair{<:Fan,<:Fan},
		next = nextfan(t, src), v = vertex(t, src))
	prev = prev_fan(t, src, next)
	nextfan!(t, prev, dest)
	anyfan(t, v) == src && anyfan!(t, v, dest)
	return nothing
end
"""    unlink_fan!(t, fan)

Removes a single fan from the `nextfan` chain around a vertex.
Does not resize the fan arrays."""
function unlink_fan!(t::CornerTable, k::Fan)
	v = vertex(t, k)
	next = nextfan(t, k)
	if next == k
		anyfan(t, v) == k && anyfan!(t, v, zero(k))
	else
		replace_in_loop!(t, k => next, next, v)
	end
	return nothing
end
"""    attach_vertex!(t, corner, vertex)
Attaches a single `corner` to this vertex."""
function attach_vertex!(t::CornerTable, c::Corner, v::Vertex)
	isisolated(fan(t, c)) || return
	first_corner, closedfan = fan_start(t, c)
	# at this point, either we walked a complete closed fan,
	# or `first_corner` is the first corner of the fan:
	k = pushfan!(t, closedfan ? first_corner : -first_corner, v)
	# mark all the corners in this fan as belonging to it:
	for c1 in star(t, first_corner)
		fan!(t, c1, k)
	end
end

#««1 Table construction
#««2 `DetachedCorners` structure
"""    DetachedCorners{J}

Keeps track of `(corner, vertex)` pairs that were detached
during table updates.
Contains a matched array of corners and vertices.
"""
struct DetachedCorners{J}
	vec::Vector{Pair{Corner{J},Vertex{J}}}
#  	corners::Vector{Corner{J}}
#  	vertices::Vector{Vertex{J}}
	@inline DetachedCorners{J}() = new{J}(Pair{Corner{J},Vertex{J}}[])
end
@inline Base.push!(d::DetachedCorners, x::Pair{<:Corner,<:Vertex}) =
	push!(d.vec, x)
#  	push!(d.corners, c)
#  	push!(d.vertices, v)
@inline Base.length(d::DetachedCorners) = length(d.vec)
@inline Base.sizehint!(d::DetachedCorners, n) = (sizehint!(d.vec, n); d)
#  	(sizehint!(d.corners, n); sizehint!(d.vertices, n); d)
Base.@propagate_inbounds Base.getindex(d::DetachedCorners, i::Integer) =
	d.vec[i]
#  	@boundscheck checkbounds(d.corners, i)
#  	return d.corners[i] => d.vertices[i]
#  end
@inline Base.iterate(d::DetachedCorners, i = 1) = iterate(d.vec, i)
#  	i > length(d) && return nothing
#  	return (d[i], i+1)
#  end
@inline function filter_corners!(f, d::DetachedCorners)
	filter!(d.vec) do (c, _); f(c) end
	return d
end
@inline Base.sort!(d::DetachedCorners) = (sort!(d.vec; by=first); d)
@inline searchcorner(d::DetachedCorners{J}, c::Corner{J}) where{J} =
	searchsortedfirst(d.vec, (c, Vertex(zero(J))); by=first)
@inline setcorner!(d::DetachedCorners, j::Integer, c::Corner) =
	(d.vec[j] = (c => last(d.vec[j])); d)
#««2 Step 1. Initialization and allocation.
# Naming scheme:
# ┌────────────┬───────────────────┐
# │ Field      │  Verbs            │
# ├────────────┼───────────────────┤
# │opposite    │ link, unlink      │
# │fan, anyfan │ attach, detach    │
# │storage     │ append, delete    │
# └────────────┴───────────────────┘
# Call graph:
# append_faces!
# ├─link_edges_edgesort!
# │ ├┬ canon_edge_keys
# │ │├─ edge_key
# │ │└─ for_canon_edges
# │ └┬ link_corners_keyed!
# │  └─ opposites!
# └┬ attach_faces!
#  └─ attach_vertex!
"""    alloc_cornertable

Initializes a corner table, filling only the non-combinatorial info,
that is, the list of sites and attributes."""
@inline function alloc_cornertable(::Type{CornerTable{J,P}}, points, nf,
		attrs = NothingVector()) where{J<:Signed, P}
	nv = length(points)
	nc = 3nf
	return CornerTable{J,P,typeof(attrs)}(
		collect(P, points), # site
		fill(Fan(J(0)), nv), # anyfan
		Vector{Corner{J}}(undef, nc), # opposite
		fill(Fan(J(0)), nc), # fan
		Fan{J}[], # nextfan
		Corner{J}[], # firstcorner
		Vertex{J}[], # vertex
		attrs)
end
"""    alloc_faces!(t, nf, [new_attrs])

Extends face storage for up to `nf`, filling with detached corners."""
@inline function alloc_faces!(t::CornerTable{J}, nf,
		new_attrs = NothingVector())
	old_nc = ncorners(t)
	nfaces!(t, nf)
	append!(t.attr, new_attrs)
	nc = ncorners(t)
	fill!(@view(t.opposite[old_nc+1:nc]), Corner(zero(J)))
	fill!(@view(t.fan[old_nc+1:nc]), Fan(zero(J)))
	return t
end
#««2 Step 2. Linking the edges.
#««3 Common methods
"""    for_canon_edges(triangles) do (vmin, vmax, reversed, j) ... end

Iterates the provided function  over all canonicalized edges
of the set of faces.

For each edge, `f` is called with inputs: `vmin` = its minimal vertex,
`vmax` = its maximal vertex, `reversed::Bool` = where these swapped?,
`j` = corner index.

The closure pattern, instead of an iterator, guarantees that the loop
over the 3 sides fo each triangle will be unrolled.
"""
@inline function for_canon_edges(f, triangles)
	j = 0
	@inbounds for (v1, v2, v3) in triangles
		if v2 ≥ v3
			f(v3, v2, true, j+=1)
			if v1 ≥ v3
				f(v3, v1, false, j+=1)
				if v1 ≥ v2 # 123
					f(v2, v1, true, j+=1)
				else # 213
					f(v1, v2, false, j+=1)
				end
			else # 231
				f(v1, v3, true, j+=1)
				f(v1, v2, false, j+=1)
			end
		else
			f(v2, v3, false, j+=1)
			if v1 ≥ v3 # 132
				f(v3, v1, false, j+=1)
				f(v2, v1, true, j+=1)
			else
				f(v1, v3, true, j+=1)
				if v1 ≥ v2
					f(v2, v1, true, j+=1)
				else
					f(v1, v2, false, j+=1)
				end
			end
		end
	end
end

#««3 Edge-sorting algorithm
# for two Int32, we pack in a single Int64, for simpler sorting:
@inline edge_key(u::Int32, v::Int32) =
	UInt64(UInt32(u)) << 32 | UInt64(UInt32(v))
# TODO: is it a good idea to use the same trick for (Int64,Int64)->Int128?
@inline edge_key(u::Integer, v::Integer) = (u, v)

"""    canon_edge_keys(triangles)

List of canonical edges of all triangles."""
@inline function canon_edge_keys(::Type{J},
		triangles::AbstractVector{NTuple{3,J}}) where{J<:Integer}
	nf = length(triangles)
	v0 = zero(J)
	edges = sizehint!(typeof(edge_key(v0, v0))[], 3*nf)
	for_canon_edges(triangles) do vmin, vmax, _, _
		push!(edges, edge_key(vmin, vmax))
	end
	return edges
end
@inline extend_edge_keys(keys, corners, detached = ()) = (keys, corners)
@inline function extend_edge_keys(keys, corners, detached)
	# TODO
end
"""    link_corners_keyed!(t, keys, corners)

Given two aligned vectors:
 - `keys`, uniquely identifying vertex pairs of edges,
 - `corners`, the corner IDs associated to these edges,
builds the `opposite` cycles in the table."""
function link_corners_keyed!(t::CornerTable, keys,
		corners::AbstractVector{<:Corner})
	isempty(keys) && return
	perm = sortperm(keys)
	for range in constant_runs(keys, perm)
		opposites!(t, @view(corners[@view(perm[range])]))
	end
end
"""    link_edges_edgesort!(t, triangles)

Assuming `points` are geometric sites,
`triangles` are deduplicated triples of indices into `points`,
and `attrs` is an iterator aligned with `triangles`,
returns the built `CornerTable`.

Uses a global sort of all canonicalized edges.
Complexity is O(F log F), in the number of *added* triangles.
This can be useful for adding a few triangles to a big table.
"""
function link_edges_edgesort!(t::CornerTable{J}, triangles,
		detached = ()) where{J}
	keys = canon_edge_keys(J, triangles)
	link_corners_keyed!(t, keys, allcorners(t))
end
#««3 Vertex-sorting algorithm
# (Expected to be the faster method!)
# TODO, split this huge function in two
"""    link_edges_vertexsort!(t, triangles)

Given a list of triangle of vertex indices,
builds the edge and fan connectivity of the table. Returns the table.

Complexity is linear in the number of *pre-existing* vertices of the table.
Don't use this for adding a few triangles to a big table!"""
function link_edges_vertexsort!(t::CornerTable{J}, triangles) where{J}
	nv, nc = nvertices(t), ncorners(t)
	nv == 0 && return t
	triangles = maybe_collect(NTuple{3,J}, triangles)

	# Step 1: count number of edges attached to each min-vertex
	edgecount = zeros(J, nv)
	for_canon_edges(triangles) do vmin, _, _, _
		edgecount[vmin]+= one(J)
	end
	cumsum!(edgecount, edgecount)
	# Step 2: group all the destination (max) vertices and corner indices
	# by min-vertex
	dest = Vector{Vertex{J}}(undef, nc)
	corner = Vector{Corner{J}}(undef, nc)
	# `cursor` maps a vmin vertex to the index in the above arrays
	# at which we can start writing:
	cursor = similar(edgecount)
	cursor[1] = zero(J); @view(cursor[2:end]).= @view(edgecount[1:end-1])
	for_canon_edges(triangles) do vmin, vmax, rev, j
		i = (cursor[vmin]+= one(J))
		dest[i] = Vertex(rev ? -vmax : vmax)
		corner[i] = Corner(J(j))
	end

	# Step 3: for each min-vertex, sort the view of max-vertices
	perm = sizehint!(Int[], 16)
	imin = 1
	for (vmin, imax) in pairs(edgecount)
		vmin_range = imin:imax
		vmin_dest = @view(dest[vmin_range])
		vmin_corner = @view(corner[vmin_range])
		
		resize!(perm, length(vmin_range))
		sortperm!(perm, vmin_dest; by=abs)
		# group by runs of edges all pointing to the same destination:
		for run in constant_runs(@view(vmin_dest[perm]); by=abs)
			opposites!(t, @view(vmin_corner[@view(perm[run])]))
		end
		imin = imax+1
	end
	return t
end
#««2 Step 3. Attaching the fans
"""    attach_faces!(t, triangles, [start], [detached])

Attaches all vertices from the list of triangles,
and optionally re-attaches all (corner, vertex) pairs that were detached."""
@inline function attach_faces!(t::CornerTable{J}, triangles,
		start = Corner(J(0)), detached_corners = ()) where{J}
	for (c, v) in detached_corners
		attach_vertex!(t, c, v)
	end
	c = start
	for (f, (v1, v2, v3)) in enumerate(triangles)
		c+= 1
		attach_vertex!(t, c, Vertex(J(Integer(v1))))
		c+= 1
		attach_vertex!(t, c, Vertex(J(Integer(v2))))
		c+= 1
		attach_vertex!(t, c, Vertex(J(Integer(v3))))
	end
	return t
end
#««2 Toplevel methods, calling steps 1, 2, 3.
"""    append_faces!(t, triangles, [attr]; method)

Rebuilds `t` to match the list of triangle faces provided.
"""
function append_faces!(t::CornerTable{J}, triangles, a = t.attr;
		method = :vertex) where{J}
	nf = length(triangles)
	nfaces!(t, nf)
	fill!(t.anyfan, Fan(zero(J)))
	fill!(t.fan, Fan(zero(J))) # not reset to [], so we refill with 0
	nfans!(t, 0)

	if method == :vertex
		link_edges_vertexsort!(t, triangles)
	elseif method == :edge
		link_edges_edgesort!(t, triangles)
	else
		_throw_argerror("unknown face stitching method: ", method)
	end

	attach_faces!(t, triangles)
	return attrs!(t, a)
end

@inline function CornerTable{J,P}(points, faces, attrs = NothingVector();
		method = :vertex) where{J,P}
	t = alloc_cornertable(CornerTable{J,P}, points, 0, attrs)
	append_faces!(t, maybe_collect(NTuple{3,J}, faces); method)
	return t
end
@inline CornerTable{J}(points, faces, attrs=NothingVector(); kw...) where{J} =
	CornerTable{J,eltype(points)}(points, faces, attrs; kw...)
@inline CornerTable(points, faces, attrs = NothingVector(); kw...) =
	CornerTable{Int32}(points, faces, attrs; kw...)
#««1 Vertex/face deletion
#««2 Step 1. Detaching the fans.
""""    move_fan!(t, src => dest)

Updates a fan's index, and all references to it.
Overwrites pre-existing data attached to `dest`."""
function move_fan!(t, (src, dest)::Pair{<:Fan,<:Fan})
	src == dest && return
	v = vertex(t, src)
	next = nextfan(t, src)
	c = firstcorner(t, src)

	vertex!(t, dest, v)
	nextfan!(t, dest, next)
	firstcorner!(t, dest, c)

	# update reference to `src` in its fan loop:
	if next == src
		nextfan!(t, dest, dest)
		anyfan!(t, v, dest)
	else
		replace_in_loop!(t, src => dest, next, v)
		nextfan!(t, dest, next) # close the loop back again
	end
	for c in star(t, abs(c))
		fan!(t, c, dest)
	end
	return nothing
end
"""    detach_vertices!(t, vertices)

Detaches the fans from all provided `vertices`.
Compacts the table by swapping the freed fans to the end positions.

Returns a vector of detached (corner, vertex) pairs."""
function detach_vertices!(t::CornerTable{J}, del_vertices) where{J}
	# collect dirty fans and corners, using `fans` + `star` iterators.
	# this uses `anyfan`, `fan`, `nextfan`, `firstcorner`, `opposite`
	# and releases `fan`, `anyfan`.
	nd = try_length(del_vertices)
	dirty_fans = try_sizehint!(Fan{J}[], nd)
	detached_corners = try_sizehint!(Tuple{Corner{J},Vertex{J}}[], 6nd)
	for v in del_vertices
		for k in fans(t, v)
			push!(dirty_fans, k)
			for c in star(t, k)
				push!(detached_corners, (c, v))
				fan!(t, c, Fan(zero(J)))
			end
		end
		anyfan!(t, v, Fan(zero(J)))
		# we don't even need to unlink the fans, since the anyfan! release
		# makes the whole loop inaccessible from the vertex.
	end
	sort!(dirty_fans)
	nk = compact_indices!(dirty_fans, nfans(t)) do keep_k, del_k
		move_fan!(t, keep_k => del_k)
	end
	nfans!(t, nk)
	return detached_corners
end
#««2 Step 2. Unlinking the edges.
"""    move_corner!(t, src => dest)

Updates a corner's index, including all references to it in the `opposite`
and `firstcorner` tables.
Overwrites pre-existing data attached to `dest`.
"""
function move_corner!(t::CornerTable, (src, dest)::Pair{<:Corner,<:Corner})
	src == dest && return # shortcut
	op = opposite(t, src)
	k = fan(t, src)
	
	opposite!(t, dest, op)
	fan!(t, dest, k)

	# update reference to `src` in its radial cycle:
	if issimple(op)
		opposite!(t, op, dest)
	elseif ismultiple(op)
		opposite!(t, multi_prev(t, src, src, -op), -dest)
	end

	# if `src` is the first corner in its fan, we also update that:
	if !isisolated(k)
		fc = firstcorner(t, k)
		if fc == src
			firstcorner!(t, k, dest)
		elseif fc == -src
			firstcorner!(t, k, -dest)
		end
	end
	return nothing
end
"""    move_face!(t, src => dest)

Update a face's index (and the three attached corners),
including all references to it.
Overwrites pre-existing data attached to `dest`.
"""
function move_face!(t, (src, dest)::Pair{<:Face,<:Face})
	src == dest && return
	c_src, c_dest = lastcorner(src), lastcorner(dest)
	move_corner!(t, c_src => c_dest)
	move_corner!(t, c_src-1 => c_dest-1)
	move_corner!(t, c_src-2 => c_dest-2)
	attr!(t, dest, attr(t, src))
	return nothing # type-stability
end
"""    unlink_faces!(t, del_faces, detached_corners)

Unlinks radial `opposite` cycles from the edges of `del_faces`.
Compacts the table by swapping with the end positions."""
function unlink_faces!(t::CornerTable{J}, del_faces, detached_corners) where{J}
	del_faces = uniquesort!(maybe_collect(Face{J}, del_faces))
	isempty(del_faces) && return detached_corners
	
	# `detached_corners` contains all the corners from the detached
	# vertices, including those which were not in the detached faces!
	# we will need to reattach those corners later, but we exclude those
	# from the deleted faces (now that we have that list):
	filter!(detached_corners) do (c, _)
		!insorted(face(c), del_faces)
	end
	for f in del_faces
		unlink_face!(t, f)
	end
end
#««2 Step 3: deallocation
"""    free_faces!(t, del_faces, detached_corners)

Removes the unlinked `del_faces`, updating corner indices by swapping
with the end of the array. Also updates the corner indices
in `detached_corners`."""
function free_faces!(t::CornerTable{J}, del_faces, detached_corners) where{J}
	# Compact the corner table while maintaining the (corner -> vertex)
	# relation in `detached_corners`; to keep the `detached_corners` vector
	# sorted, the corner substitutions are first collected in a vector,
	# then applied as a batch after the search.
	rename_corners = Tuple{Int,Corner{J}}[]
	sort!(detached_corners; by=first)
	nf = compact_indices!(del_faces, nfaces(t)) do keep_f, del_f
		c3_src, c3_dest = lastcorner(keep_f), lastcorner(del_f)
		for s in zero(J):J(2)
			c_src, c_dest = c3_src - s, c3_dest - s
			# Shortcut: we only need to rename dirty vertices,
			# and those are necessarily isolated now:
			isisolated(fan(t, c_src)) || continue
			j = searchsortedfirst(detached_corners, (c_src, Vertex(zero(J)));
				by=first)
			push!(rename_corners, (j, c_dest))
		end
		move_face!(t, keep_f => del_f)
	end
	nfaces!(t, nf)
	# Apply the substitution to `detached_corners`, maintaining the order.
	for (j, c) in rename_corners
		detached_corners[j] = (c, detached_corners[j][2])
	end
	return sort!(detached_corners; by=first)
end
#««1 Concatenation
#««2 Raw concatenation
struct FaceSource32
	data::UInt64
end
@inline source(s::FaceSource32) = (s.data >> 32) % Int32
@inline sourceface(s::FaceSource32) = s.data % Int32
@inline facesource(operand::Int32, face::Int32) =
	FaceSource32(UInt64(UInt32(operand))<<32 | UInt64(UInt32(face)))
@inline facesource(operand::Integer, face::Integer) = (operand, face)
@inline facesource_type(::Type{J}) where{J} =
	typeof(facesource(zero(J), zero(J)))

function Base.cat(tables::CornerTable{J,P}...) where{J,P}
	out_v = sum(nvertices(t) for t in tables)
	out_f = sum(nfaces(t) for t in tables)
	out_k = sum(nfans(t) for t in tables)

	out = CornerTable{J,P}(undef, out_v, out_f, out_k,
		Vector{facesource_type(J)}(undef, out_f))

	offset_v = 0
	offset_c = 0
	offset_k = 0
	offset_f = 0
	for (idx, t) in enumerate(tables)
		tv, tc, tf, tk = nvertices(t), ncorners(t), nfaces(t), nfans(t)
		@inbounds copyto!(out.site, 1+offset_v, t.site, 1, tv)
		@inbounds for i in 1:tv
			k = Integer(t.anyfan[i])
			out.anyfan[offset_v+i] = Fan(J(iszero(k) ? 0 : offset_k + k))
		end
		@inbounds @simd for i in 1:tc
			c = Integer(t.opposite[i])
			out.opposite[offset_c+i] = Corner(J(iszero(c) ? 0 :
				c < 0 ? c - offset_c : c + offset_c))
		end
		@inbounds @view(out.fan[offset_c+1:offset_c+tc]).=
			t.fan .+ Ref(Fan(J(offset_k)))
		@inbounds @simd for i in 1:tk
			k = Integer(t.nextfan[i])
			out.nextfan[offset_k+i] = Fan(J(iszero(k) ? 0 : k + offset_k))
		end
		@inbounds @simd for i in 1:tk
			c = Integer(t.firstcorner[i])
			# TODO: is c + copysign(offset_k, c) as efficient?
			out.firstcorner[offset_k+i] = Corner(J(c < 0 ? c - offset_c :
				c + offset_c))
		end
		@inbounds @view(out.vertex[offset_k+1:offset_k+tk]) .=
			t.vertex .+ Ref(Vertex(J(offset_v)))
		@inbounds for f in 1:tf
			out.attr[offset_f + f] = facesource(J(idx), J(f))
		end

		offset_v+= tv
		offset_c+= tc
		offset_k+= tk
		offset_f+= tf
	end
	return out
end
#««2 `merge_vertices`: vertex deduplication
"""    merge_vertices!(t, relation)

Given a `relation` (iterator over pairs of vertex indices),
merges all equivalent indices (over the symmetric, transitive closure),
in time O(V + F), using a `UnionFind` structure."""
function merge_vertices!(t::CornerTable{J}, relation) where{J}
	# using the `UnionFind` structure, compute the vertex collapse:
	nv, vmap = EquivalenceStructures.try_quotient_map(J,
		nvertices(t), relation)
	# shortcut: if `relation` merged nothing, we can skip.
	isnothing(vmap) && return (t, nothing)

	# reassign `t.site`.
	# root (kept) indices appear in increasing order; i.e., a new root
	# index will always be equal to the cursor.
	cursor = one(J)
	for (u, v) in pairs(vmap)
		v ≠ cursor && continue # not a root; this was already mapped
		cursor ≠ u && (t.site[cursor] = t.site[u]) 
		cursor+= 1
	end
	nvertices!(t, nv)

	# scan faces, finding collapsing faces (those where vmap sends any two
	# vertices to the same index).
	# store the new faces in `newfaces`, and the map from new face index to
	# old face index in `fmap_inv`.
	newfaces = sizehint!(NTuple{3,J}[], nfaces(t))
	fmap_inv = sizehint!(J[], nfaces(t))
	c = 1
	for f in 1:nfaces(t)
		v1 = vmap[Integer(apex(t, Corner(c)))]
		c+= 1
		v2 = vmap[Integer(apex(t, Corner(c)))]
		c+= 1
		v3 = vmap[Integer(apex(t, Corner(c)))]
		c+= 1
		(v1 == v2 || v2 == v3 || v3 == v1) && continue
		push!(newfaces, (v1, v2, v3))
		push!(fmap_inv, J(f))
	end

	# For fans, nastier things may happen: several fans can merge if their
	# vertices do! We instead rebuild from the list of triangles.
	return append_faces!(t, newfaces, t.attr[fmap_inv]), vmap
end
#««2 Face replacement
"""    replace_faces_old!(t, removed_faces, new_faces, new_attrs)

OLD CODE.
Given an iterator of removed face indices,
a vector of new faces, and new attributes, replaces the faces,
rebuilding topology in O(F+V) time.

Deleting the same face twice is allowed (and harmless)."""
function replace_faces_old!(t::CornerTable{J}, del_faces, add_faces,
		new_attrs = NothingVector()) where{J}
	isempty(del_faces) && isempty(add_faces) && return t
	old_nf = nfaces(t)
	kept = trues(old_nf)
	del_nf = 0
	@inbounds for f in del_faces
		i = Integer(f)
		kept[i] || continue # killing the same face twice is allowed
		kept[i] = false
		del_nf+= 1
	end
	faces = try_sizehint!(NTuple{3,J}[], old_nf-del_nf+try_length(add_faces))
	@inbounds for f in 1:old_nf
		kept[f] || continue
		c3 = 3*f
		v1 = Integer(apex(t, Corner(J(c3 - 2))))
		v2 = Integer(apex(t, Corner(J(c3 - 1))))
		v3 = Integer(apex(t, Corner(J(c3))))
		push!(faces, (v1, v2, v3))
	end
	for (v1, v2, v3) in add_faces
		push!(faces, (J(Integer(v1)), J(Integer(v2)), J(Integer(v3))))
	end
	return append_faces!(t, faces, append!(t.attr[kept], new_attrs))
end
#««1 End
#»»1
end
