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
using ..EquivalenceStructures: EquivalenceStructures, constant_runs

# For a mesh with `n` vertices, `c` connected components, and genus `g`,
# we will find
#  * 2n - 4c + 4g faces,
#  * 6n - 12c + 12g half-edges,
#  * 3n - 6c + 6g edges.
#««1 Sizehint trick
@inline _try_length(itr, ::Union{Base.HasLength,Base.HasShape}) = length(itr)
@inline _try_length(itr, _) = missing
@inline try_length(itr) = _try_length(itr, Base.IteratorSize(itr))
@inline try_sizehint!(v, ::Missing) = v
@inline try_sizehint!(v, n::Integer) = sizehint!(v, n)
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
@inline function Face(c::Corner)
	n = Integer(c)
	return Face(fld1(n, oftype(n, 3)))
end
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

@inline CornerTable{J,P}(::UndefInitializer, nv, nf, nk, attr) where{J,P} =
	CornerTable{J,P,typeof(attr)}(
		Vector{P}(undef, nv), Vector{Fan{J}}(undef, nv),
		Vector{Corner{J}}(undef, 3nf), Vector{Fan{J}}(undef, 3nf),
		Vector{Fan{J}}(undef, nk), Vector{Corner{J}}(undef, nk),
			Vector{Vertex{J}}(undef, nk), attr)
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
@inline function nfaces!(t::CornerTable, n)
	f = indextype(t)(n)
	m = oftype(f, 3)*f
	resize!(t.opposite, m)
	resize!(t.fan, m)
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

#««2 Star-like walking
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
#««2 Star iterator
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

#««1 Building a corner table
#««2 Initialization
"""    init_fantable

Initializes a fan table, filling only the non-combinatorial info,
that is, the list of sites and attributes."""
@inline function init_fantable(::Type{CornerTable{J,P}}, points, nf,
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

"""    for_canon_edges(faces) do (vmin, vmax, reversed, j) ... end

Iterates the provided function  over all canonicalized edges
of the set of faces.

For each edge, `f` is called with inputs: `vmin` = its minimal vertex,
`vmax` = its maximal vertex, `reversed::Bool` = where these swapped?,
`j` = corner index."""
@inline function for_canon_edges(f, faces)
	j = 0
	@inbounds for (v1, v2, v3) in faces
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

@inline collect_faces(::Type{J},
	faces::AbstractVector{NTuple{3,J}}) where{J<:Integer} = faces
@inline collect_faces(::Type{J}, faces) where{J} =
	collect_faces(J, collect(NTuple{3,J}, faces))

#««2 Edge-sorting algorithm
# for two Int32, we pack in a single Int64, for simpler sorting:
@inline edge_key(u::Int32, v::Int32) =
	UInt64(UInt32(u)) << 32 | UInt64(UInt32(v))
# TODO: is it a good idea to use the same trick for (Int64,Int64)->Int128?
@inline edge_key(u::Integer, v::Integer) = (u, v)

"""    canon_edge_keys(faces)

Sorted list of canonical edges of all faces."""
@inline function canon_edge_keys(::Type{J},
		faces::AbstractVector{NTuple{3,J}}) where{J<:Integer}
	nf = length(faces)
	v0 = zero(J)
	edges = sizehint!(typeof(edge_key(v0, v0))[], 3*nf)
	for_canon_edges(faces) do vmin, vmax, _, _
		push!(edges, edge_key(vmin, vmax))
	end
	return edges
end

"""    connect_edges!(t, points, faces, [attrs])

Assuming `points` are geometric sites,
`faces` are deduplicated triples of indices into `points`,
and `attrs` is an iterator aligned with `faces`,
returns the built `CornerTable`.

Uses a global sort of all canonicalized vertices.
"""
function connect_edges_edgesort!(t::CornerTable{J}, faces) where{J}
	# Step 1: sort edges by vertex pair
	faces = collect_faces(J, faces)
	edges = canon_edge_keys(J, faces)
	perm = sortperm(edges)
	# Step 2: identify matched edges, building edge connectivity
	for range in constant_runs(edges, perm)
		opposites!(t, (Corner(J(perm[j])) for j in range))
	end
	# Step 3: build fans
	return attach_vertices!(t, faces)
end

#««2 Vertex-sorting algorithm
# (Expected to be the faster method!)
function connect_edges_vertexsort!(t::CornerTable{J}, faces) where{J}
	nv, nc = nvertices(t), ncorners(t)
	nv == 0 && return t
	faces = collect_faces(J, faces)

	# Step 1: count number of edges attached to each min-vertex
	edgecount = zeros(J, nv)
	for_canon_edges(faces) do vmin, _, _, _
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
	for_canon_edges(faces) do vmin, vmax, rev, j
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
	return attach_vertices!(t, faces)
end
#««2 Attaching vertices
"""    attach_vertices!(t, vertices)

Given a partially-built corner table `t`, where the per-corner data
and `site` are built, and a flat vector of vertices in the same order
as the corners, attach the vertices to the table (by creating
the per-fan data). Returns the table.
"""
@inline attach_vertices!(t::CornerTable{J}, 
		faces::AbstractVector{NTuple{3,J}}) where{J} =
	attach_vertices!(t, reinterpret(Vertex{J}, faces))
function attach_vertices!(t::CornerTable{J},
		vertices::AbstractVector{Vertex{J}}) where{J}
	for c0 in map(Corner{J}, 1:ncorners(t))
		isisolated(fan(t, c0)) || continue
		first_corner, closedfan = fan_start(t, c0)
		# at this point, either we walked a complete closed fan,
		# or first_c is the first corner of the fan
		v = vertices[Integer(c0)]
		k = pushfan!(t, closedfan ? first_corner : -first_corner, v)

		# mark all the corners in this fan as belonging to it
		for c in star(t, first_corner)
			fan!(t, c, k)
		end
	end
	return t
end
#««2 API methods
@inline CornerTable{J,P}(points, faces, attrs = NothingVector();
		method = :vertex) where{J,P} =
	rebuild_faces!(init_fantable(CornerTable{J,P}, points, 0, attrs),
		collect_faces(J, faces); method)
@inline CornerTable{J}(points, faces, attrs=NothingVector(); kw...) where{J} =
	CornerTable{J,eltype(points)}(points, faces, attrs; kw...)
@inline CornerTable(points, faces, attrs = NothingVector(); kw...) =
	CornerTable{Int32}(points, faces, attrs; kw...)
#««1 Dirty vertex/face deletion
#««2 Corner deletion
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
		if abs(fc) == src
			firstcorner!(t, k, flipsign(dest, fc))
		end
	end
	return nothing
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
"""    rebuild_faces!(t, newfaces, [attr]; method)

Rebuilds `t` to match the list of triangle faces provided.
"""
function rebuild_faces!(t::CornerTable{J}, newfaces, attr = t.attr;
		method = :vertex) where{J}
	nf = length(newfaces)
	nfaces!(t, nf)
	fill!(t.anyfan, Fan(zero(J)))
	fill!(t.fan, Fan(zero(J))) # not reset to [], so we refill with 0
	nfans!(t, 0)

	if method == :vertex
		connect_edges_vertexsort!(t, newfaces)
	elseif method == :edge
		connect_edges_edgesort!(t, newfaces)
	else
		_throw_argerror("unknown face stitching method: ", method)
	end
	if attr === t.attr
		return t
	else
		return typeof(t)(t.site, t.anyfan, t.opposite, t.fan,
			t.nextfan, t.firstcorner, t.vertex, attr)
	end
end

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
	return rebuild_faces!(t, newfaces, t.attr[fmap_inv]), vmap
end
#««2 Face replacement
"""    replace_faces!(t, removed_faces, new_faces, new_attrs)

Given an iterator of removed face indices,
a vector of new faces, and new attributes, replaces the faces,
rebuilding topology in O(F+V) time.

Deleting the same face twice is allowed (and harmless)."""
function replace_faces!(t::CornerTable{J}, del_faces, add_faces,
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
	return rebuild_faces!(t, faces, append!(t.attr[kept], new_attrs))
end
#««1 End
#»»1
end
