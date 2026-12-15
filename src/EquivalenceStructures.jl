"""    EquivalenceStructures

Compute transitive closure of a relation given by undirected pairs.

Also compute `LevelStructures`, which integrate integer differences.

This is parametrized by an integer type `T`, since `Int32` is,
in practice, about 5x faster (even on a 64-bit test machine) than `Int`.
"""
module EquivalenceStructures

"""    uniquenames([J = Int32,] list; [maplen = length(list)])

Returns a pair `(names, class)`, where `names  = unique(sort(list))`,
and  `class[i]` is the index of the name of the `i`-th element of the list.
In particular, this should satisfy `isequal(names[idx], list)`.

The `class` list will stop at `maplen` if this is provided.
(This is used in `SnapRounding.hotpixels`).
"""
uniquenames(list; kw...) = uniquenames(Int32, list; kw...)
function uniquenames(J::Type{<:Integer}, list; maplen = length(list))
	0 ≤ maplen ≤ length(list) || throw(ArgumentError("invalid map length"))
	isempty(list) && return (empty(list), J[])
	perm = sortperm(list)
	names = sizehint!(similar(list, 0), length(list))
	idx = Vector{J}(undef, maplen)
	# x: last seen element; y: its index.
	# TODO: write in-place in `perm`
	# no, bad idea, following cycles is worse than reallocating
	@inbounds begin
		i = perm[1]
		last_seen = list[i]
		push!(names, last_seen)
		(perm[1] ≤ maplen) && (idx[perm[1]] = one(J))
		for i in Iterators.drop(perm, 1)
			v = list[i]
			if !isequal(last_seen, v) # this is a new element
				 last_seen = v
				 push!(names, v)
			end
			if i ≤ maplen
				idx[i] = J(length(names))
			end
		end
	end
	(names, idx)
end

"""    AbstractUnionFind

Supertype for union-find-like algorithms: `UnionFind`, `LevelStructure`.
Implements the parent tree, encoded as a vector `u.parent`.
"""
abstract type AbstractUnionFind end

"""    root(s, i)
Follows the `parent` links upwards to the root of the forest. """
function root(u::AbstractUnionFind, i)
	while true
		j = u.parent[i]
		(i == j) && return j
		i = j
	end
end
"""    root_compress!(u, i)

Follows the `parent` links upwards and shortens the path
by path halving (merging consecutive links).

"""
function root_compress!(u::AbstractUnionFind, i)
	while true
		j = u.parent[i]
		(i == j) && return j
		k = u.parent[j]
		u.parent[i] = k
		i = k
	end
end

"""    representatives(u)

All the root representatives (not sorted or uniqued). """
representatives(u::AbstractUnionFind) =
	root.(Ref(u), u.parent)

"""    UnionFind{J}
Incrementally merges equivalence classes, using a forest of parent indices.
Parametrized by an index type `J`, since `Int32` will probably be faster
than `Int64` (about 5x faster on a test machine).
This implements union by size.

[Tarjan (1975)](https://doi.org/10.1145/321879.321884) gives the
amortized bound for union with path compression.
[Tarjan and van Leeuwen (1984)](https://doi.org/10.1145/62.2160)
analyze one-pass variants, including path halving.
"""
struct UnionFind{J} <: AbstractUnionFind
	parent::Vector{J}
	treesize::Vector{J}
	UnionFind(n::J) where{J<:Integer} = (@assert(n ≥ 0);
		new{J}(collect(one(J):n), ones(J, n)))
end

"""    connect!

Connects points `i` and `j`, merging components if needed;
returns the structure.
"""
function connect!(u::UnionFind, i, j)
	x = root_compress!(u, i)
	y = root_compress!(u, j)
	(x == y) && return u
	if u.treesize[x] < u.treesize[y]
		x, y = y, x
	end
	u.parent[y] = x
	u.treesize[x]+= u.treesize[y]
	u
end

struct LevelStructure{J,L} <: AbstractUnionFind
	parent::Vector{J}
	treesize::Vector{J}
	level::Vector{L}
	# TODO: allow more flexibility in the payload type
	LevelStructure{J, L}(n::Integer) where {J<:Integer, L} = (@assert n ≥ 0;
		new{J, L}(collect(one(J):J(n)), ones(J, n), zeros(L, n)))
end
LevelStructure{J}(n::Integer) where {J<:Integer} = LevelStructure{J, J}(n)
LevelStructure(n::J) where {J<:Integer} = LevelStructure{J, J}(n)

"""    root_and_level(u, i)
Pair `(root, level)`, where `root` is the root of i,
and `level` is the level of `i` minus the `root` level."""
function root_and_level(u::LevelStructure, i)
	r = eltype(u.parent)(i)
	d = zero(eltype(u.level))
	while u.parent[r] ≠ r
		d+= u.level[r]
		r = u.parent[r]
	end
	# Compress the path, preserving the potential
	l = d
	while i ≠ r
		j = u.parent[i]
		step = u.level[i]
		u.parent[i] = r
		u.level[i] = l
		i = j
		l-= step
	end
	return (r, d)
end

root_compress!(u::LevelStructure, i) = first(root_and_level(u, i))

"""   root!(u::LevelStructure)

Puts the level structure in standard form: each entry now has as its parent
the first, lowest-level entry in the equivalence class. Returns `u`.
"""
function root!(u::LevelStructure{J}) where{J}
	n = J(length(u.parent))
	@inbounds for i in one(J):n
		root_and_level(u, i)
#  		r, l = root_and_level(u, i)
#  		u.parent[i] = r; u.level[i] = l
	end
	# store here the lowest level in each class:
	best = zeros(J, n)
	@inbounds for i in one(J):n
		r = u.parent[i]
		j = best[r]
		if iszero(j) || u.level[i] < u.level[j]
			best[r] = i
		end
	end
	# save the base level for each class, before updating
#  	base = [ iszero(i) ? zero(eltype(u.level)) : u.level[i] for i in best]
	fill!(u.treesize, zero(J))
	@inbounds for i in one(J):n
		r = u.parent[i]
		p = best[r]
		u.parent[i] = p
		u.treesize[p]+= one(J)
		if i ≠ p
			u.level[i]-= u.level[p]
		end
	end
	@inbounds for p in best
		if !iszero(p)
			u.level[p] = zero(eltype(u.level))
		end
	end
	u
end

"""   try_connect!(u, i1, i2, δ)
Sets `level[i2] == level[i1] + δ`; returns `true` if consistent."""
function try_connect!(u::LevelStructure, i1, i2, δ)
	r1, d1 = root_and_level(u, i1) # l(i1) = l(r1) + d1
	r2, d2 = root_and_level(u, i2) # l(i2) = l(r2) + d2
	if r1 == r2 # both already have the same root
		return d2 - d1 == δ
	end
	# Convert the offset before changing the forest. An inexact
	# conversion must leave the two components separate.
	if u.treesize[r1] < u.treesize[r2]
		u.level[r1] = d2 - d1 - δ
		u.parent[r1] = r2; u.treesize[r2]+= u.treesize[r1]
	else
		u.level[r2] = d1 - d2 + δ
		u.parent[r2] = r1; u.treesize[r1]+= u.treesize[r2]
	end
	return true
end

"""   connect!(u, i1, i2, δ)
Sets `level[i2] == level[i1] + δ`; throws `ArgumentError` if inconsistent."""
function connect!(u::LevelStructure, i1, i2, δ)
	try_connect!(u, i1, i2, δ) || throw(ArgumentError(
		"inconsistent level difference between $i1 and $i2"))
	return u
end

"""   lowest_representatives(relation, elements)

Given a unique+sorted vector `labels` and a list of relations
(as pairs of elements of `labels`), returns the list of
least member of each class, as a list aligned with `labels`.
"""
function lowest_representatives(relation, labels)
	n = length(labels)
	u = UnionFind(n)
	for (x, y) in relation
		i, j = searchsortedfirst.(Ref(labels), (x, y))
		(i ≤ n && isequal(labels[i], x)) || throw(KeyError(x))
		(j ≤ n && isequal(labels[j], y)) || throw(KeyError(y))
		connect!(u, i, j)
	end
	r = representatives(u)
	firstindex = fill(n+1, n)
	for (i, c) in pairs(r)
		firstindex[c] = min(firstindex[c], i)
	end
	return labels[firstindex[r]]
end
"""    EquivalenceStructure

Equivalence structure for arbitrary (sortable) objects. Useful methods:
 - `elements(s)`: (unique+sorted) list of all elements.
 - `equivalent(s, x, y)`: boolean equivalence test.
 - `class(s, x)`: list of all elements equivalent to `x`.
 - `classes(s)`: iterator over all equivalence classes.
 - `representative(s, x)`: same as `first(class(s, x))`.
""" 
struct EquivalenceStructure{J,V}
	elements::V
	class_idx::Vector{J}
	class::Vector{Vector{J}}
end
@inline elements(s::EquivalenceStructure) = s.elements
@inline classes(s::EquivalenceStructure) = (s.elements[c] for c ∈ s.class)
"Either the position of an element in the list, or `nothing`."
@inline function index(s::EquivalenceStructure, x)
	i = searchsortedfirst(elements(s), x)
	i > length(elements(s)) && return nothing
	return isequal(s.elements[i], x) ? i : nothing
end
"Class index of an element in the list, or throws `KeyError`."
@inline function class_index(s::EquivalenceStructure, x)
	i = index(s, x)
	isnothing(i) && throw(KeyError(x))
	return s.class_idx[i]
end
"Equivalence test for two elements."
@inline function equivalent(s::EquivalenceStructure, x, y)
	i, j = index.(Ref(s), (x, y))
	!isnothing(i) && !isnothing(j) && s.class_idx[i] == s.class_idx[j]
end
"The whole class of an element."
class(s::EquivalenceStructure, x) = s.elements[s.class[class_index(s, x)]]
"A canonical representative of the class of an element."
representative(s::EquivalenceStructure, x) =
	s.elements[first(s.class[class_index(s, x)])]

"""    Representatives
An iterator over representatives of classes in an `EquivalenceStructure`."""
struct Representatives{J,V}
	eqv::EquivalenceStructure{J,V}
end
@inline representatives(s::EquivalenceStructure) = Representatives(s)
@inline Base.keys(r::Representatives) = elements(r.eqv)
@inline Base.length(r::Representatives) = length(keys(r))
@inline Base.values(r::Representatives) =
	(r.eqv.elements[first(r.eqv.class[i])] for i ∈ r.eqv.class_idx)
@inline Base.pairs(r::Representatives) = r
@inline Base.getindex(r::Representatives, x) = representative(r.eqv, x)
@inline Base.eltype(::Type{Representatives{J,V}}) where{J,V} =
	Pair{eltype(V), eltype(V)}
function Base.iterate(r::Representatives, i = 1)
	i > length(r) && return nothing
	s = r.eqv
	x = s.elements[i]
	return (x => s.elements[first(s.class[s.class_idx[i]])], i+1)
end

"""    equivalence_structure(n, relation)

Builds classes on `1:n` from the given `relation` (an iterator over
connected pairs (i,j)), including singleton elements.
"""
function equivalence_structure(n::Integer, relation)
	J = typeof(n)
	u = UnionFind(n)
	for (x, y) in relation
		connect!(u, x, y)
	end
	classes = Vector{J}[]
	class_idx = Vector{J}(undef, n)
	# the roots are already known at this point, we can set up the list of
	# classes:
	@inbounds for i in one(n):n
		if u.parent[i] == i
			push!(classes, J[])
			class_idx[i] = J(length(classes))
		end
	end
	@inbounds for i in one(n):n
		c = class_idx[root(u, i)]
		class_idx[i] = c
		push!(classes[c], i)
	end
	return EquivalenceStructure(Base.OneTo(n), class_idx, classes)
end
"""    equivalence_structure(relation)
Builds classes including only the elements which appear
anywhere in the relation.
"""
equivalence_structure(relation) = equivalence_structure(Int32, relation)
function equivalence_structure(J::Type{<:Integer}, relation)
	rel_flat = collect(Iterators.flatten(relation))
	names, idx = uniquenames(J, rel_flat)
	eqv = equivalence_structure(J(length(names)), Iterators.partition(idx, 2))
	return EquivalenceStructure(names, eqv.class_idx, eqv.class)
end

"""    lowest_representatives(relation)

Consumes the `relation`, returns sorted distinct elements
and, in a matching list, the least class member for each element."""
function lowest_representatives(relation)
	eqv = equivalence_structure(relation)
	return elements(eqv), collect(values(representatives(eqv)))
end

end # module EquivalenceStructures

