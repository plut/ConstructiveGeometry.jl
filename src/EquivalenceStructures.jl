"""    EquivalenceStructures

Compute transitive closure of a relation given by undirected pairs.

Also compute `LevelStructures`, which integrate integer differences.

This is parametrized by an integer type `T`, since `Int32` is,
in practice, about 5x faster (even on a 64-bit test machine) than `Int`.
"""
module EquivalenceStructures

export EquivalenceStructure, equivalence_structure
export elements, class, classes, equivalent, representative, representatives
export LevelStructure, connect!, root!

"""    uniquenames(list)

Returns a pair `(names, class)`, where `names  = unique(sort(list))`,
and  `class[i]` is the index of the name of the `i`-th element of the list.
In particular, this should satisfy `isequal(names[idx], list)`.
"""
function uniquenames(list)
	isempty(list) && return (empty(list), Int[])
	perm = sortperm(list)
	# x: last seen element; y: its index.
	# TODO: write in-place in `perm`
	# no, bad idea, following cycles is worse than reallocating
	x = list[perm[1]]
	names = push!(similar(list, 0), x)
	idx = similar(perm)
	idx[perm[1]] = j = 1
	for i in 2:length(perm)
		k = perm[i]; y = list[k]
		if !isequal(x, y) # this is a new element
			 x = y
			 push!(names,x)
			 j += 1
		end
		idx[k] = j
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
Base.union!(u::UnionFind, i, j) = connect!(u, i, j)

"""    LevelStructure{J,L}(n)

Build a forest of `n` elements with index type `J` and level differences
of type `L`. For example, `LevelStructure{UInt32,Int64}(n)` keeps
four-byte parent indices and allows negative differences. The one-type
constructor uses the same type for both.
"""
struct LevelStructure{J,L} <: AbstractUnionFind
	parent::Vector{J}
	treesize::Vector{J}
	level::Vector{L}
	LevelStructure{J,L}(n::Integer) where{J<:Integer,L} = (@assert n ≥ 0;
		new{J,L}(collect(one(J):J(n)), ones(J, n), zeros(L, n)))
end
LevelStructure{J}(n::Integer) where {J<:Integer} = LevelStructure{J, J}(n)
LevelStructure(n::J) where {J<:Integer} = LevelStructure{J, J}(n)
Base.eltype(::Type{<:LevelStructure{J}}) where{J} = J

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
function root!(u::LevelStructure)
	n = eltype(u.parent)(length(u.parent))
	@inbounds for i in one(n):n
		root_and_level(u, i)
	end
	# store here the lowest level in each class:
	best = zeros(eltype(u.parent), n)
	for i in one(n):n
		r = u.parent[i]
		j = best[r]
		if iszero(j) || u.level[i] < u.level[j]
			best[r] = i
		end
	end
	# save the base level for each class, before updating
	base = [ iszero(i) ? zero(eltype(u.level)) : u.level[i] for i in best]
	fill!(u.treesize, zero(eltype(u.treesize)))
	for i in one(n):n
		r = u.parent[i]
		p = best[r]
		u.parent[i] = p
		u.level[i]-= base[r]
		u.treesize[p]+= 1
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

# Return the position of the least member for each label.
function lowest_indices(n, relation, transitive)
	least = collect(1:n)
	if transitive
		for (i, j) in relation
			a, b = minmax(i, j)
			least[b] = min(least[b], a)
		end
		return least
	end
	u = UnionFind(n)
	for (i, j) in relation
		connect!(u, i, j)
	end
	for i in eachindex(least)
		r = root_compress!(u, i)
		u.parent[i] = r
		least[r] = min(least[r], i)
	end
	return map!(r -> least[r], u.parent, u.parent)
end

"""   lowest_representatives(relation, labels; transitive=false)

Given a unique+sorted vector `labels` and a list of relations
(as pairs of elements of `labels`), returns the list of
least member of each class, as a list aligned with `labels`.

By default the pairs generate the equivalence classes by transitive
closure. Set `transitive=true` when every member is already paired
with its class minimum (in either order). A single pass then suffices.
Both modes consume the relation once and retain isolated labels.
"""
function lowest_representatives(relation, labels; transitive=false)
	issorted(labels) || throw(ArgumentError("labels must be sorted"))
	function labelindex(x)
		i = searchsortedfirst(labels, x)
		i ≤ length(labels) && isequal(labels[i], x) || throw(KeyError(x))
		return i
	end
	indices = ((labelindex(x), labelindex(y)) for (x, y) in relation)
	return labels[lowest_indices(length(labels), indices, transitive)]
end
"""    EquivalenceStructure

Equivalence structure for arbitrary (sortable) objects. Useful methods:
 - `elements(s)`: (unique+sorted) list of all elements.
 - `equivalent(s, x, y)`: boolean equivalence test.
 - `class(s, x)`: list of all elements equivalent to `x`.
 - `classes(s)`: iterator over all equivalence classes.
 - `representative(s, x)`: same as `first(class(s, x))`.
""" 
struct EquivalenceStructure{V}
	elements::V
	class_idx::Vector{Int}
	class::Vector{Vector{Int}}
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
@inline class_idx(s::EquivalenceStructure, x) = class_index(s, x)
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
struct Representatives{V}
	eqv::EquivalenceStructure{V}
end
@inline representatives(s::EquivalenceStructure) = Representatives(s)
@inline Base.keys(r::Representatives) = elements(r.eqv)
@inline Base.length(r::Representatives) = length(keys(r))
@inline Base.values(r::Representatives) =
	(r.eqv.elements[first(r.eqv.class[i])] for i ∈ r.eqv.class_idx)
@inline Base.pairs(r::Representatives) = r
@inline Base.getindex(r::Representatives, x) = representative(r.eqv, x)
@inline Base.eltype(::Type{Representatives{V}}) where{V} =
	Pair{eltype(V), eltype(V)}
function Base.iterate(r::Representatives, i = 1)
	i > length(r) && return nothing
	s = r.eqv
	x = s.elements[i]
	return (x => s.elements[first(s.class[s.class_idx[i]])], i+1)
end

"""    equivalence_structure_flat(n, rel_flat)
`n` is the number of labels on which we build;
`rel_flat` is a flat list of pairs: r[1] ~ r[2], r[3] ~ r[4] etc.
(its length must be even, or we throw `ArgumentError`).
Returns the built `EquivalenceStructure`.
The flat sequence is consumed once and may be an iterator.
"""
function equivalence_structure_flat(n::Integer, rel_flat)
	u = UnionFind(n)
	p = iterate(rel_flat)
	while !isnothing(p)
		i, state = p
		p = iterate(rel_flat, state)
		isnothing(p) && throw(ArgumentError("Relation must contain pairs"))
		j, state = p
		connect!(u, i, j)
		p = iterate(rel_flat, state)
	end
	classes = Vector{Int}[]
	class_idx = Vector{Int}(undef, n)
	# the roots can already be known at this point; set up the list of classes:
	for i in one(n):n
		if u.parent[i] == i
			push!(classes, Int[])
			class_idx[i] = length(classes)
		end
	end
	for i in one(n):n
		c = class_idx[root(u, i)] # this is defined!
		class_idx[i] = c
		push!(classes[c], i)
	end
	return EquivalenceStructure(Base.OneTo(n), class_idx, classes)
end
"""    equivalence_structure(n, relation)

Builds classes on `1:n` from the given `relation`,
including singleton elements.
"""
equivalence_structure(n::Integer, relation) =
	equivalence_structure_flat(n, Iterators.flatten(relation))
"""    equivalence_structure(relation)
Builds classes including only the elements which appear
anywhere in the relation.
"""
function equivalence_structure(relation)
	names, idx = uniquenames(collect(Iterators.flatten(relation)))
	eqv = equivalence_structure_flat(length(names), idx)
	return EquivalenceStructure(names, eqv.class_idx, eqv.class)
end

"""    lowest_representatives(relation; transitive=false)

Consumes the `relation`, returns sorted distinct elements
and, in a matching list, the least class member for each element.
The `transitive` keyword has the same meaning as in the two-argument
method."""
function lowest_representatives(relation; transitive=false)
	labels, idx = uniquenames(collect(Iterators.flatten(relation)))
	iseven(length(idx)) || throw(ArgumentError("Relation must contain pairs"))
	indices = ((idx[i], idx[i+1]) for i in 1:2:length(idx))
	return labels, labels[lowest_indices(length(labels), indices, transitive)]
end

end # module EquivalenceStructures

