isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :NamedIndices) || include("NamedIndices.jl")
isdefined(@__MODULE__, :EquivalenceStructures) || include("EquivalenceStructures.jl")
# FIXME: see 41b9106 for basic ops  (including some geometry)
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
	uniquesort!, elements, representative, representative_index,
	try_equivalence_structure

# For a mesh with `n` vertices, `c` connected components, and genus `g`:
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
@inline maybe_collect(::Type{T}, v) where{T} = collect(T, v)
@inline maybe_collect(v::Vector) = v
@inline maybe_collect(v) = collect(v)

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

#««1 Data structures
#««2 Type definition: named indices and `CornerTable`
@NamedIndex Vertex v
@NamedIndex Corner c
@NamedIndex Fan k
@NamedIndex Face f
@NamedIndex Attr a
#  @NamedIndex Side s
"""    ismultiple(corner)

By convention, opposite corners are stored as:
 * 0, for an open (border) edge;
 * `-c`, for a multiple edge;
 * `c`, for a simple edge (i.e. when `opposite(opposite(c)) == c`)."""
@inline ismultiple(c::Corner) = Integer(c) < 0
@inline issimple(c::Corner) = Integer(c) > 0
@inline isboundary(c::Corner) = iszero(Integer(c))

@inline isisolated(k::Fan) = iszero(Integer(k))

#  @inline function face_side(c::Corner)
#  	n = Integer(c)
#  	q, r = fldmod1(n, oftype(n, 3))
#  	return Face(q), Side(r)
#  end
@inline function face(c::Corner)
	n = Integer(c)
	return Face(fld1(n, oftype(n, 3)))
end
@inline lastcorner(f::Face{J}) where{J} = Corner(J(3*Integer(f)))
"""    for_corners(face) do c; ... end

Unrolled iteration over the three sides of a face."""
@inline function for_corners(g, f::Face{J}) where{J}
	c = lastcorner(f)
	g(c); g(c-1); g(c-2)
	return nothing
end
@inline function for_corners(g, f1::Face{J}, f2::Face{J}) where{J}
	c1, c2 = lastcorner(f1), lastcorner(f2)
	g(c1, c2); g(c1-1, c2-1); g(c1-2, c2-2)
	return nothing
end
#  @inline function corner(f::Face, s::Side)
#  	q, r = Integer(f), Integer(s)
#  	return Corner(oftype(q, 3) * (q - one(q)) + r)
#  end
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
 - per fan: the index of the first edge, next fan, and the attached vertex;
 - per face: an index to the attribute associated to this triangle;
 - a global table of attributes (≈ logical faces).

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
	attr::Vector{Attr{J}}
	attributes::Vector{A}
end

@inline CornerTable{J,P,A}(::UndefInitializer, nv, nf, nk) where{J,P,A} =
	CornerTable{J,P,A}(
		Vector{P}(undef, nv), Vector{Fan{J}}(undef, nv),
		Vector{Corner{J}}(undef, 3nf), Vector{Fan{J}}(undef, 3nf),
		Vector{Fan{J}}(undef, nk), Vector{Corner{J}}(undef, nk),
			Vector{Vertex{J}}(undef, nk),
		Vector{Attr{J}}(undef, nf), A[])

@inline indextype(::Type{<:CornerTable{J}}) where{J} = J
@inline indextype(::CornerTable{J}) where{J} = J
@inline pointtype(::Type{<:CornerTable{J,P}}) where{J,P} = P
@inline pointtype(::CornerTable{J,P}) where{J,P} = P
@inline attrtype(::CornerTable{J,P,A}) where{J,P,A} = A

#««2 Storage
@inline nvertices(t::CornerTable) = indextype(t)(length(t.site))
@inline function nvertices!(t::CornerTable, n)
	m = indextype(t)(n)
	resize!(t.site, m)
	resize!(t.anyfan, m)
	return t
end
@inline ncorners(t::CornerTable) = indextype(t)(length(t.opposite))
@inline nfaces(t::CornerTable) = indextype(t)(fld(length(t.opposite), 3))
"**Sets** number of faces to n."
@inline function _nfaces!(t::CornerTable, n, new_attrs)
	f = indextype(t)(n)
	m = oftype(f, 3)*f
	resize!(t.opposite, m)
	resize!(t.fan, m)
	if isnothing(new_attrs) # shrink case
		resize!(t.attr, n)
	else
		append!(t.attr, new_attrs)
		length(t.attr) ≠ n && _throw_argerror("Wrong number of attributes")
	end
	return t
end
@inline shrink_nfaces!(t::CornerTable, n) = _nfaces!(t, n, nothing)
@inline grow_nfaces!(t::CornerTable, n, new_attrs) = _nfaces!(t, n, new_attrs)

@inline nfans(t::CornerTable) = indextype(t)(length(t.nextfan))
@inline function nfans!(t::CornerTable, n)
	m = indextype(t)(n)
	resize!(t.nextfan, m)
	resize!(t.firstcorner, m)
	resize!(t.vertex, m)
	return t
end

"""    alloc_attributes!(t, n, attribute::A)

Allocates the single attribute `A`, and returns an iterator returning
`n` times the allocated index."""
@inline function alloc_attributes!(t::CornerTable{J,P,A}, n::Integer,
		attribute::A) where{J,P,A}
	# single-attribute case:
	push!(t.attributes, attribute)
	return Iterators.repeated(Attr(J(length(t.attributes))), n)
end
# all methods need `where{J,P,A}` to make disambiguation clear:
"""    alloc_attributes!(t, n, attr_ids:)

Returns directly the `n` attribute indices `attr_ids`."""
@inline alloc_attributes!(t::CornerTable{J,P,A}, n::Integer,
	attr_ids) where{J,P,A} = Iterators.take(attr_ids, n)

"""    alloc_attributes!(t, n, indices, attributes)

Receives a list of new `attributes` and of `indices` indexing into that list.
Allocates the new attributes and returns an iterator of `Attr{J}`
pointing into the new attributes, matching the indices."""
@inline function alloc_attributes!(t::CornerTable{J,P,A}, n::Integer,
		indices, attributes) where{J,P,A}
	old_na = length(t.attributes)
	append!(t.attributes, attributes)
	return Iterators.take((Attr(J(old_na + i)) for i in indices), n)
end

#««2 Accessors
Base.@propagate_inbounds site(t::CornerTable, v::Vertex) = t.site[Integer(v)]
Base.@propagate_inbounds site!(t::CornerTable, v::Vertex, x) =
	t.site[Integer(v)] = x
Base.@propagate_inbounds anyfan(t::CornerTable, v::Vertex) =
	t.anyfan[Integer(v)]
Base.@propagate_inbounds anyfan!(t::CornerTable, v::Vertex, x) =
	t.anyfan[Integer(v)] = x

Base.@propagate_inbounds opposite(t::CornerTable, c::Corner) =
	t.opposite[Integer(c)]
Base.@propagate_inbounds opposite!(t::CornerTable, c::Corner, x) =
	t.opposite[Integer(c)] = x
Base.@propagate_inbounds fan(t::CornerTable, c::Corner) = t.fan[Integer(c)]
Base.@propagate_inbounds fan!(t::CornerTable, c::Corner, x) =
	t.fan[Integer(c)] = x
Base.@propagate_inbounds eachface(t::CornerTable{J}) where{J} =
	reinterpret(Face{J}, J(1):J(nfaces(t)))

Base.@propagate_inbounds nextfan(t::CornerTable, k::Fan) =
	t.nextfan[Integer(k)]
Base.@propagate_inbounds nextfan!(t::CornerTable, k::Fan, x) =
	t.nextfan[Integer(k)] = x
Base.@propagate_inbounds firstcorner(t::CornerTable, k::Fan) =
	t.firstcorner[Integer(k)]
Base.@propagate_inbounds firstcorner!(t::CornerTable, k::Fan, x) =
	t.firstcorner[Integer(k)] = x
Base.@propagate_inbounds vertex(t::CornerTable, k::Fan) = t.vertex[Integer(k)]
Base.@propagate_inbounds vertex!(t::CornerTable, k::Fan, x) =
	t.vertex[Integer(k)] = x

Base.@propagate_inbounds attr(t::CornerTable, f::Face) = t.attr[Integer(f)]
Base.@propagate_inbounds attr!(t::CornerTable, f::Face, x) =
	t.attr[Integer(f)] = x

Base.@propagate_inbounds apex(t::CornerTable, c::Corner) =
	vertex(t, fan(t, c))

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
		for_corners(f) do c
			push!(v, apex(t, c))
		end
	end
	return v
end
#««2 Geometry accessors
Base.@propagate_inbounds function face_vertices(t::CornerTable{J},
		f::Face{J}) where{J}
	c = lastcorner(f)
	@boundscheck checkbounds(t.fan, c)
	return @inbounds((apex(t, c-2), apex(t, c-1), apex(t, c)))
end
Base.@propagate_inbounds function face_sites(t::CornerTable{J},
		f::Face{J}) where{J}
	c = lastcorner(f)
	@boundscheck checkbounds(t.fan, c)
	return @inbounds((site(t, apex(t, c-2)), site(t, apex(t, c-1)),
		site(t, apex(t, c))))
end
#««2 Radial walking: opposites!, unlink_corner!, for_radial
"""    opposites!(t, corners)

Link together the list of `corners`, depending on its length:
 - for a single corner, mark it as a border;
 - for a corner pair, make a simple edge;
 - for at least 3 corners, make a multiple edge.
TODO: add an optional matching iterator on vertices for reporting
reversed edges.
"""
function opposites!(t::CornerTable, corners)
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
@inline unlink_face!(t::CornerTable, f::Face) =
	for_corners(c->unlink_corner!(t, c), f)
"""    RadialIterator{T,J}

Radial iterator around an edge."""
struct RadialIterator{T,J}
	table::T
	start::Corner{J}
end
@inline Base.IteratorSize(::Type{<:RadialIterator}) = Base.SizeUnknown()
@inline Base.iterate(r::RadialIterator) =
	(r.start, opposite(r.table, r.start))
@inline function Base.iterate(r::RadialIterator, op::Corner)
	isboundary(op) && return nothing
	issimple(op) && return (op, zero(op))
	c = -op
	c == r.start && return nothing
	return (c, opposite(r.table, c))
end
"""    radial(t, corner)

Radial iterator over the edge of `corner` (starting with `corner` itself)."""
@inline radial(t::CornerTable, c::Corner) = RadialIterator(t, c)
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
@inline function replace_in_loop!(t::CornerTable,
		(src, dest)::Pair{<:Fan,<:Fan},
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

#««1 Construction methods
#««2 `Seams` structure
"""    Seams{J}

Preserves data which was deleted during face update.
 - `detached`: corners belonging to the same fan as a detached face.
   The fan of these corners was zeroed; we need to store these corners
   with the attached vertex.
 - `unlinked`: corners belonging to the same radial cycle as an edge of a
   detached face. Since the two other corners from this face (next, prev)
   are detached, we can guarantee next_prev(c) ∈ `detached`.

API is similar to a Dict{Corner,Vertex} + a Set{Corner}.
The data is stored as two vectors sorted by corner."""
struct Seams{J}
	detached::Vector{Tuple{Corner{J},Vertex{J}}}
	unlinked::Vector{Corner{J}}
	@inline Seams{J}() where{J} =
		new{J}(Tuple{Corner{J},Vertex{J}}[], Corner{J}[])
end
@inline Base.isempty(s::Seams) = isempty(s.detached)
@inline function Base.sizehint!(s::Seams, nf)
	sizehint!(s.detached, 6*nf)
	sizehint!(s.unlinked, 3*nf)
	return s
end
@inline Base.sort!(s::Seams) =
	(sort!(s.detached; by=first); uniquesort!(s.unlinked); s)
"Using the corner->vertex map"
Base.@propagate_inbounds function getvertex(d::Seams{J}, c::Corner) where{J}
	range = searchsorted(d.detached, (c, Vertex(zero(J))); by=first)
	return @inbounds(d.detached[first(range)][2])
end
"Removing corners from `del_faces`"
@inline function purge_corners!(s::Seams{J}, del_faces) where{J}
	filter!(((c, _),) -> !insorted(face(c), del_faces), s.detached)
	return s
end
"stat renaming corners in the `Seams` structure"
@inline function corner_renames(s::Seams{J}) where{J}
	# for renaming, we need to be sorted!
	sort!(s)
	detached = sizehint!(Tuple{Int,Corner{J}}[], length(s.detached))
	unlinked = sizehint!(Tuple{Int,Corner{J}}[], length(s.unlinked))
	return (; detached, unlinked)
end
@inline function if_searchsorted(f, v, x; by=identity)
	i = searchsorted(v, x; by)
	isempty(i) && return
	f(first(i))
	return # type-stability
end
@inline function rename_corner!(s::Seams{J}, t::CornerTable{J}, renames,
	(c1, c2)::Pair{Corner{J},Corner{J}}) where{J}
	if isisolated(fan(t, c1))
		# detached vertices no longer have fans
		if_searchsorted(s.detached, (c1, Vertex(zero(J))); by=first) do i
			push!(renames.detached, (i, c2))
		end
	end
	if_searchsorted(s.unlinked, c1) do j
		push!(renames.unlinked, (j, c2))
	end
end
@inline function apply_renames!(s::Seams, renames)
	for (i, c2) in renames.detached
		s.detached[i] = (c2, s.detached[i][2])
	end
	for (j, c2) in renames.unlinked
		s.unlinked[j] = c2
	end
	sort!(s)
end
"iterator returning (c, v2, v3) for all unlinked vertices"
@inline unlinked_edges(s::Seams{J}) where{J} =
	(let (c2, c3) = next_prev(c)
		(c, getvertex(s, c2), getvertex(s, c3)) end
		for c in s.unlinked)

#««2 Step 1. Initialization and allocation.
# Naming scheme:
# ┌────────────┬───────────────────┐
# │ Field      │  Verbs            │
# ├────────────┼───────────────────┤
# │opposite    │ link, unlink      │
# │fan, anyfan │ attach, detach    │
# │storage     │ alloc, free       │
# │(all)       │ append, delete    │
# └────────────┴───────────────────┘
# Call graph:
# append_faces!
# ├─ alloc_faces!
# ├┬ link_edges_edgesort!
# │├┬ keyed_corners
# ││└─ for_canon_edges
# │└┬ link_corners!
# │ └─ opposites!
# └┬ attach_faces!
#  └─ attach_vertex!
"""    alloc_vertices!(t, points)

Appends `points` as isolated vertices.
Returns the range of allocated vertices."""
function alloc_vertices!(t::CornerTable{J}, points) where{J}
	old_nv = nvertices(t)
	append!(t.site, points)
	new_nv = nvertices(t)
	resize!(t.anyfan, nvertices(t))
	fill!(@view(t.anyfan[old_nv+1:new_nv]), Fan(zero(J)))
	return reinterpret(Vertex{J}, J(old_nv+1):J(new_nv))
end
"""    alloc_faces!(t, n, attributes)

Extends face storage for  `n` new faces, filling with detached corners."""
@inline function alloc_faces!(t::CornerTable{J}, n, attributes...) where{J}
	old_nc = ncorners(t)
	old_nf = nfaces(t)
	attr_idx = alloc_attributes!(t, n, attributes...)
	grow_nfaces!(t, old_nf + n, attr_idx)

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
	@inbounds for (u1, u2, u3) in triangles
		v1, v2, v3 = Vertex(u1), Vertex(u2), Vertex(u3)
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
@inline edge_key(u::Vertex{Int32}, v::Vertex{Int32}) =
	UInt64(UInt32(Integer(u))) << 32 | UInt64(UInt32(Integer(v)))
# TODO: is it a good idea to use the same trick for (Int64,Int64)->Int128?
@inline edge_key(u::Vertex, v::Vertex) = (Integer(u), Integer(v))

"""    KeyedCorners

Groups corners by subsets matching the same edge,
by computing a short key for each edge.
Currently supports corners from up to two distinct sources
(detached corners stored in a seams, and newly allocated corners).

TODO: in case this is needed elsewhere, we can always split this into
two structures by defining a separate `ConcatVector`.
"""
struct KeyedCorners{K,U,V}
	keys::Vector{K}
	corners1::U
	corners2::V
end
@inline Base.isempty(kc::KeyedCorners) = isempty(kc.keys)
@inline Base.length(kc::KeyedCorners) = length(kc.keys)
Base.@propagate_inbounds function getcorner(kc::KeyedCorners, i::Integer)
	n1 = length(kc.corners1)
	return i ≤ n1 ? kc.corners1[i] : kc.corners2[i - n1]
end

"""    keyed_corners(t, start, triangles, seams)

Builds a `KeyedCorners` struct matching each corner with the opposite edge:
 - a range starting from `start`, matched with the edges from `triangles`,
 - the corner-edge match from `t` and `seams`.
"""
function keyed_corners(t::CornerTable{J}, start::Corner{J}, triangles,
		seams::Seams{J}) where{J}
	v0 = Vertex(zero(J))
	n1 = length(triangles)
	n2 = length(seams.unlinked)
	keys = sizehint!(typeof(edge_key(v0, v0))[], 3*n1 + n2)
	for_canon_edges(triangles) do vmin, vmax, _, _
		push!(keys, edge_key(vmin, vmax))
	end
#  	cv_corners = sizehint!(Corner{J}[], n2)
	for (c, v2, v3) in unlinked_edges(seams)
		push!(keys, v2 ≤ v3 ? edge_key(v2, v3) : edge_key(v3, v2))
#  		push!(cv_corners, c)
	end

	return KeyedCorners(keys,
		reinterpret(Corner{J}, J(Integer(start)+1):J(Integer(start)+3*n1)),
		seams.unlinked)
end
"""    link_corners!(t, keyed_corners)

Given a `KeyedCorners` struct identifying corners sharing the same edge,
links the `opposite` cycles in the table."""
function link_corners!(t::CornerTable, kc::KeyedCorners)
	isempty(kc) && return
	perm = sortperm(kc.keys)
	for range in constant_runs(kc.keys, perm)
		indices = @view(perm[range]) # indices of matched corners
		opposites!(t, (getcorner(kc, i) for i in indices))
	end
	return t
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
		start::Corner{J} = Corner(zero(J)), seams = Seams{J}()) where{J}
	kc = keyed_corners(t, start, triangles, seams)
	link_corners!(t, kc)
end
#««3 Vertex-sorting algorithm
# (Expected to be the faster method for building a new table)
"""    EdgesByVmin

Groups together all edges sharing the same `vmin`,
allowing per-vmin iteration."""
struct EdgesByVmin{J}
	edgecount::Vector{J}
	vmax::Vector{Vertex{J}}
	corner::Vector{Corner{J}}
	# temporary, used only for building
	vmin::Vector{Vertex{J}}
	cursor::Vector{J}
end

"""    vmins_vertices
Collects all vertices appearing in both `triangles` and `seams.detached`."""
@inline function vmins_vertices(::Type{J}, triangles, seams::Seams) where{J}
	vertices = sizehint!(Vertex{J}[],
		3*length(triangles) + length(seams.detached))
	for (v1, v2, v3) in triangles
		push!(vertices, Vertex(J(v1)), Vertex(J(v2)), Vertex(J(v3)))
	end
	for (_, v) in seams.detached
		push!(vertices, v)
	end
	return uniquesort!(vertices)
end

@inline vmin_index(ev::EdgesByVmin{J}, v::Vertex) where{J} =
	J(searchsortedfirst(ev.vmin, v))

@inline function add_edge!(ev::EdgesByVmin{J},
	vmin::Vertex{J}, vmax::Vertex{J}, rev::Bool, c::Corner{J}) where{J}
	i = vmin_index(ev, vmin)
	ni = ev.cursor[i] + one(J); ev.cursor[i] = ni
	ev.vmax[ni] = rev ? -vmax : vmax
	ev.corner[ni] = c
end

"""    edges_by_vmin(t, triangles, start, seams)

Reads incoming edges (from `triangles`, aligned with corners from `start`;
and from `seams`), and yields views sharing the same `vmin`."""
function edges_by_vmin(t::CornerTable{J}, triangles,
		start::Corner{J} = Corner(zero(J)), seams = Seams{J}()) where{J}

	# build the (deduplicated) set of all vertices to be attached
	vmins = vmins_vertices(J, triangles, seams)
	n = 3*length(triangles) + length(seams.unlinked)

	ev = EdgesByVmin{J}(
		zeros(J, length(vmins)), # edgecount
		Vector{Vertex{J}}(undef, n), # vmax
		Vector{Corner{J}}(undef, n), # corner
		vmins,
		Vector{J}(undef, length(vmins)), # cursor
	)

	# count how many edges from each min-vertex
	for_canon_edges(triangles) do vmin, _, _, _
		@inbounds ev.edgecount[vmin_index(ev, vmin)]+= J(1)
	end

	for (c, v2, v3) in unlinked_edges(seams)
		@inbounds ev.edgecount[vmin_index(ev, min(v2, v3))]+= J(1)
	end
	cumsum!(ev.edgecount, ev.edgecount)

	# collect vmax targets, and corresponding corners, from each min-vertex
	if n > 0
		ev.cursor[1] = zero(J)
		@view(ev.cursor[2:end]).= @view(ev.edgecount[1:end-1])
	end
	for_canon_edges(triangles) do vmin, vmax, rev, j
		add_edge!(ev, vmin, vmax, rev,  start + j)
	end

	for (c, v2, v3) in unlinked_edges(seams)
		vmin, vmax, rev = v2 > v3 ? (v3, v2, true) : (v2, v3, false)
		add_edge!(ev, vmin, vmax, rev, c)
	end

	return ev
end

function Base.iterate(ev::EdgesByVmin{J}, i = 1) where{J}
	i > length(ev.edgecount) && return nothing
	s = isone(i) ? one(J) : @inbounds ev.edgecount[i-1] + one(J)
	range = s:ev.edgecount[i]
	return ((@view(ev.vmax[range]), @view(ev.corner[range])), i+1)
end
# TODO, split this huge function in two
"""    link_edges_vertexsort!(t, triangles)

Given a list of triangle of vertex indices,
builds the edge and fan connectivity of the table. Returns the table.

Complexity is linear in the number of *pre-existing* vertices of the table.
Don't use this for adding a few triangles to a big table!"""
function link_edges_vertexsort!(t::CornerTable{J},
		triangles::AbstractVector{NTuple{3,J}}, start::Corner{J} = Corner(zero(J)),
		seams::Seams{J} = Seams{J}()) where{J}
	nvertices(t) == 0 && return t

	perm = sizehint!(Int[], 16)
	for (vmax_list, corner_list) in edges_by_vmin(t, triangles, start, seams)
		isempty(vmax_list) && continue
		resize!(perm, length(vmax_list))
		sortperm!(perm, vmax_list; by = abs)
		for range in constant_runs(@view(vmax_list[perm]); by = abs)
			opposites!(t, @view(corner_list[@view(perm[range])]))
		end
	end
	return t
end
#««2 Step 3. Attaching the fans
"""    attach_faces!(t, triangles, [start], [seams])

Attaches all vertices from the list of triangles,
and optionally re-attaches all (corner, vertex) pairs from the seams."""
@inline function attach_faces!(t::CornerTable{J}, triangles,
		start = Corner(J(0)), seams = Seams{J}()) where{J}
	for (c, v) in seams.detached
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
"""    append_faces!(t, triangles, attributes...; seams, method)

Appends new faces to `t`, building edge and fan connectivity.
If passed `seams`, rebuilds data from previously detached faces.

`attributes...` may be either one or two arguments:
 - a single attribute (repeated to match the triangles),
 - an iterator of `Attr{J}` indices (pointing into the existing attributes
   table),
 - or the 2 arguments `indices, attributes`, where the first one is a list
   of indices pointing into the second ones, and the second one will be
   appending into the existing attributes.
"""
function append_faces!(t::CornerTable{J}, triangles,
		attributes...; seams::Seams{J} = Seams{J}(), method = nothing) where{J}
	# This iterator will be run at least twice, we might as well allocate it:
	triangles = maybe_collect(NTuple{3,J},
		((J(Integer(v1)), J(Integer(v2)), J(Integer(v3)))
		for (v1,v2,v3) in triangles))
	old_nf = nfaces(t)
	alloc_faces!(t, length(triangles), attributes...)

	start = Corner(J(3*old_nf))
	if isnothing(method)
		# vertex method is faster for building a new table;
		# edge method is better for updating an existing one:
		method = length(triangles) > 32 ? :vertex : :edge
	end
	if method == :vertex
		link_edges_vertexsort!(t, triangles, start, seams)
	elseif method == :edge
		link_edges_edgesort!(t, triangles, start, seams)
	else
		_throw_argerror("unknown face stitching method: ", method)
	end

	attach_faces!(t, triangles, start, seams)
	return t
end
@inline _attr_type(a) = typeof(a)
@inline _attr_type(indices, attributes) = eltype(attributes)
"""    CornerTable{J}(points, triangles, attributes...)

Builds a `CornerTable` structure from the geometric `points`,
with triangular faces as triples of indices in `points`,
and `attributes` being either a single attribute (repeated for all faces)
or two arguments (indices and attribute list).

If `points` is a `Vector` then it will be owned by the `CornerTable`,
and possibly mutated; the caller should pass a copy
if they want to retain the original vector. (I ♡ Rust.)"""
@inline function CornerTable{J}(points, triangles, attributes...;
		method = :vertex) where{J}
	A = _attr_type(attributes...)
	t = CornerTable{J, eltype(points), A}(undef, 0, 0, 0)
	alloc_vertices!(t, points)
	append_faces!(t, maybe_collect(NTuple{3,J}, triangles), attributes...;
		method)
	return t
end
@inline CornerTable(etc...; kw...) = CornerTable{Int32}(etc...; kw...)
#««1 Update functions
#««2 Step 1. Detaching the fans.
""""    move_fan!(t, src => dest)

Updates a fan's index, and all references to it.
Overwrites pre-existing data attached to `dest`."""
function move_fan!(t::CornerTable, (src, dest)::Pair{<:Fan,<:Fan})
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

Returns a `Seams` containing the detached (corner, vertex) pairs."""
function detach_vertices!(t::CornerTable{J}, del_vertices) where{J}
	# collect dirty fans and corners, using `fans` + `star` iterators.
	# this uses `anyfan`, `fan`, `nextfan`, `firstcorner`, `opposite`
	# and releases `fan`, `anyfan`.
	nd = try_length(del_vertices)
	dirty_fans = try_sizehint!(Fan{J}[], nd)
	seams = try_sizehint!(Seams{J}(), nd)
	for v in del_vertices
		for k in fans(t, v)
			push!(dirty_fans, k)
			for c in star(t, k)
				push!(seams.detached, (c, v))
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
	return seams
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
Overwrites pre-existing data attached to `dest`."""
function move_face!(t::CornerTable, (src, dest)::Pair{<:Face,<:Face})
	src == dest && return
	for_corners(src, dest) do c_src, c_dest
		move_corner!(t, c_src => c_dest)
	end
	attr!(t, dest, attr(t, src))
	return nothing # type-stability
end
"""    unlink_faces!(t, del_faces, seams)

Unlinks radial `opposite` cycles from the edges of `del_faces`.
Compacts the table by swapping with the end positions.
Returns the list of corners touched by the face deletions.

Assumes `del_faces` is already a uniquesorted vector."""
function unlink_faces!(t::CornerTable{J}, del_faces, seams) where{J}
	isempty(del_faces) && return
	
	# `seams` contains all the corners from the detached vertices,
	# including those which were in the detached faces!
	# we will only reattach those which were not:
	purge_corners!(seams, del_faces)

	for f in del_faces
		for_corners(f) do c
			for c1 in radial(t, c)
				insorted(face(c1), del_faces) || push!(seams.unlinked, c1)
			end
		end
		unlink_face!(t, f)
	end
end
#««2 Step 3: deallocation
"""    free_faces!(t, del_faces, seams)

Removes the unlinked `del_faces`, updating corner indices by swapping
with the end of the array. Also updates the corner indices in `seams`."""
function free_faces!(t::CornerTable{J}, del_faces, seams) where{J}
	isempty(del_faces) && return seams
	# Compact the corner table while maintaining the (corner -> vertex)
	# relation in `seams`; to keep the `seams` vector
	# sorted, the corner substitutions are first collected in a vector,
	# then applied as a batch after the search.
	renames = corner_renames(seams)
	nf = compact_indices!(del_faces, nfaces(t)) do keep_f, del_f
		for_corners(keep_f, del_f) do c_src, c_dest
			rename_corner!(seams, t, renames, c_src => c_dest)
		end
		move_face!(t, keep_f => del_f)
	end
	shrink_nfaces!(t, nf)
	# Apply the substitution to `seams`, maintaining the order.
	apply_renames!(seams, renames)
end
"""    free_vertices!(t, del_vertices)

Deallocates the passed unique-sorted `del_vertices` by tail-swapping.
Assumes the vertices are already isolated.

Returns the map of vertex renaming, sorted by old vertex,
as a `Vector{NTuple{2,Vertex{J}}`.
"""
function free_vertices!(t::CornerTable{J},
		del_vertices::AbstractVector{Vertex{J}}) where{J}
	renamed = sizehint!(NTuple{2,Vertex{J}}[], length(del_vertices))
	isempty(del_vertices) && return renamed
	nv = compact_indices!(del_vertices, nvertices(t)) do keep_v, del_v
		move_vertex!(t, keep_v => del_v)
		push!(renamed, (keep_v, del_v))
	end
	nvertices!(t, nv)
	return sort!(renamed; by=first)
end
#««2 User interface: `replace_faces`
"""    replace_faces!(t, del_faces, add_triangles, [new_attrs])

Replaces `del_faces` (face ids) with `add_triangles` (vertex triples).
Complexity is output-sensitive."""
function replace_faces!(t::CornerTable{J}, del_faces, add_triangles,
		new_attrs) where{J}
	isempty(del_faces) && isempty(add_triangles) && return t
	del_faces = uniquesort!(maybe_collect(Face{J}, del_faces))
	del_vertices = Iterators.flatten((
		face_vertices(t, del_faces),
		(Vertex(J(Integer(v))) for tri in add_triangles for v in tri),
	))
	seams = detach_vertices!(t, del_vertices)
	unlink_faces!(t, del_faces, seams)
	free_faces!(t, del_faces, seams)
	return append_faces!(t, add_triangles, new_attrs; seams, method=:edge)
end

#««1 Concatenation
#««2 Raw concatenation
"""    ConsecutiveRanges
Partition of `1:n` in consecutive ranges.
Supports searching for the range containing a given integer in `1:n`:."""
struct ConsecutiveRanges{J} <: AbstractVector{UnitRange{J}}
	lastindex::Vector{J}
end
@inline ConsecutiveRanges{J}() where{J} = ConsecutiveRanges{J}(J[])
@inline Base.size(r::ConsecutiveRanges) = (length(r.lastindex),)
Base.@propagate_inbounds function Base.getindex(r::ConsecutiveRanges{J},
		i::Integer) where{J}
	@boundscheck checkbounds(r.lastindex, i)
	start = isone(i) ? one(J) : @inbounds r.lastindex[i-1] + 1
	return start:@inbounds(r.lastindex[i])
end
"""    push!(consecutive_ranges, n::Integer)
Appends a range of length `n` at the end."""
@inline function Base.push!(r::ConsecutiveRanges{J}, n::Integer) where{J}
	offset = isempty(r.lastindex) ? zero(J) : last(r.lastindex)
	push!(r.lastindex, J(offset + n))
	return r
end

"""    which_contains(consecutive_ranges, x)

Returns the unique `i` such that `x ∈ r[i]`."""
@inline function which_contains(r::ConsecutiveRanges{J}, x) where{J}
	@boundscheck(one(J) ≤ Integer(x) ≤ last(r.lastindex)) ||
		throw(BoundsError(r, x))
	return J(searchsortedfirst(r.lastindex, J(Integer(x))))
end

function Base.cat(tables::CornerTable{J,P,A}...) where{J,P,A}
	out_v = sum(nvertices(t) for t in tables)
	out_f = sum(nfaces(t) for t in tables)
	out_k = sum(nfans(t) for t in tables)

	out = CornerTable{J,P,A}(undef, out_v, out_f, out_k)
	last_attr = Vector{J}(undef, length(tables))
	sizehint!(out.attributes, sum(length(t.attributes) for t in tables))

	offset_v = 0
	offset_c = 0
	offset_k = 0
	offset_f = 0
	offset_a = 0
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
			out.firstcorner[offset_k+i] = Corner(J(c < 0 ? c - offset_c :
				c + offset_c))
		end
		@inbounds @view(out.vertex[offset_k+1:offset_k+tk]) .=
			t.vertex .+ Ref(Vertex(J(offset_v)))

		@inbounds for f in 1:tf
			out.attr[offset_f + f] = t.attr[f] + offset_a
		end
		append!(out.attributes, t.attributes)

		offset_v+= tv
		offset_c+= tc
		offset_k+= tk
		offset_f+= tf
		offset_a+= length(t.attributes)
		last_attr[idx] = offset_a
	end
	return (out, ConsecutiveRanges(last_attr))
end
#««2 `merge_vertices`: vertex deduplication
"""    move_vertex!(t, src => dest)
Updates a vertex's index, including all references to it.
Overwrites pre-existing data attached to `dest`."""
function move_vertex!(t::CornerTable, (src, dest)::Pair{<:Vertex,<:Vertex})
	src == dest && return
	site!(t, dest, site(t, src))
	k0 = anyfan(t, src)
	anyfan!(t, dest, k0)
	for k in fans(t, dest)
		vertex!(t, k, dest)
	end
end
"""    merge_vertices!(t, relation)

Given a `relation` (iterator over pairs of vertex indices),
merges all equivalent indices (over the symmetric, transitive closure),
in time proportional to the number of merged vertices.

Returns `nothing` if no merge occurred,
or `(names, target)`, where `names` is the sorted list of modified vertices
and `target[i]` is the new position of `names[i]`.
"""
function merge_vertices!(t::CornerTable{J}, relation) where{J}
	# using the equivalence relation, compute the vertex collapse:
	eqv = try_equivalence_structure(J,
		((Vertex(J(Integer(u))), Vertex(J(Integer(v)))) for (u, v) in relation))
	isnothing(eqv) && return nothing
	
	map_vertex(v) = representative(eqv, v)

	# collect all faces incident to merged vertices
	del_faces = sizehint!(Face{J}[], 6*length(elements(eqv)))
	for v in elements(eqv)
		for k in fans(t, v)
			for c in star(t, k)
				push!(del_faces, face(c))
			end
		end
	end
	uniquesort!(del_faces)

	add_triangles = sizehint!(NTuple{3,Vertex{J}}[], length(del_faces))
	add_attrs = sizehint!(Attr{J}[], length(del_faces))
	for f in del_faces
		c = lastcorner(f)
		v1 = map_vertex(apex(t, c-2))
		v2 = map_vertex(apex(t, c-1))
		v1 == v2 && continue
		v3 = map_vertex(apex(t, c))
		(v2 == v3 || v3 == v1) && continue
		push!(add_triangles, (v1, v2, v3))
		push!(add_attrs, attr(t, f))
	end

	replace_faces!(t, del_faces, add_triangles, add_attrs)

	# this builds a list of only the *deleted* vertices, i.e. those that
	# are not the least member of their classes:
	del_vertices = [elements(eqv)[i] for i in eachindex(elements(eqv))
		if representative_index(eqv, i) ≠ i]
	renamed_vertices = free_vertices!(t, del_vertices)

	# updates the renaming list of merged vertex with the effects of the
	# compaction:
	target = Vector{Vertex{J}}(undef, length(elements(eqv)))
	for i in eachindex(elements(eqv))
		r = elements(eqv)[representative_index(eqv, i)]
		range = searchsorted(renamed_vertices, (r, Vertex(zero(J))); by=first)
		target[i] = isempty(range) ? r : renamed_vertices[first(range)][2]
	end
	return (elements(eqv), target)
end
#««1 End
#»»1
end
