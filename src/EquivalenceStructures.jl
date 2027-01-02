isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
"""    EquivalenceStructures

Compute transitive closure of a relation given by undirected pairs.

Also compute `LevelStructures`, which integrate integer differences.

This is parametrized by an integer type `J`, since `Int32` is,
in practice, about 5x faster (even on a 64-bit test machine) than `Int`.

Interface:

"""
module EquivalenceStructures
using ..BasicGeometry: _throw_argerror
using ..BasicGeometry.StaticZero
#««1 Generic functions
#««2 uniquesort!
"""    uniquesort!(list; by=identity)

Equivalent to unique!(sort!(list))."""
function uniquesort!(list; by=identity)
	sort!(list; by)
	isempty(list) && return list
	start = firstindex(list)
	previous = by(list[start])
	@inbounds for j in (start+1):lastindex(list)
		current = by(list[j])
		isequal(current, previous) && continue
		# start a new section:
		start+= 1
		list[start] = list[j]
		previous = current
	end
	return resize!(list, start + 1 - firstindex(list))
end
#««2 `constant_runs`
"""    ConstantRuns

An iterator over the constant runs of a vector."""
struct ConstantRuns{F,V<:AbstractVector}
	f::F
	v::V
end
Base.IteratorSize(::Type{<:ConstantRuns}) = Base.SizeUnknown()
Base.eltype(::Type{<:ConstantRuns}) = UnitRange{Int}

@inline function Base.iterate(cr::ConstantRuns, i::Int = firstindex(cr.v))
	n = lastindex(cr.v)
	i > n && return nothing
	@inbounds begin
		x = cr.f(cr.v[i])
		j = i
		while j < n && cr.f(cr.v[j+1]) == x
			j+= 1
		end
		return (i:j, j+1)
	end
end
"""    constant_runs(v; by=f)

Iterates over the constant runs of indices of `v`, as ranges."""
@inline constant_runs(v; by=identity) = ConstantRuns(by, v)
@inline constant_runs(v, perm::AbstractVector{<:Integer}; kw...) =
	constant_runs(@view(v[perm]); kw...)

#««2 `uniquenames`
"""    uniquenames([J = Int32,] list; [maplen = length(list)])

Returns a pair `(names, class)`, where `names  = unique(sort(list))`,
and  `class[i]` is the index of the name of the `i`-th element of the list.
In particular, this should satisfy `isequal(names[class], list)`.

In other words: this factorizes the `list` as a surjection `class` to ⟦1,m⟧,
followed by an (increasing) injection into the set of `names`.

The `class` list will stop at `maplen` if this argument is provided.
(This feature is used in `SnapRounding.hotpixels`)."""
uniquenames(list; kw...) = uniquenames(Int32, list; kw...)
function uniquenames(J::Type{<:Integer}, list; maplen = length(list))
	Base.require_one_based_indexing(list)
	@assert(0 ≤ maplen ≤ length(list), "Invalid map length")
	isempty(list) && return (empty(list), J[])
	perm = sortperm(list)
	names = sizehint!(similar(list, 0), length(list))
	idx = Vector{J}(undef, maplen)
	# x: last seen element; y: its index.
	# We could write in-place in `perm`, but this would be a bad idea:
	# namely, following cycles is worse than the extra allocation.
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
	return (names, idx)
end
#««1 `AbstractUnionFind`
"""    AbstractUnionFind{J}

Connects equivalence classes of elements, while optionally integrating
a function `f` on equivalent elements.

User interface:
 - `connect!(u, i)`

Concrete subtypes interface:
 - `getparent(u, i)`, `setparent!(u, i, j, recount)`;
 - `getlevel(u, i)`, `setlevel!(u, i)`;
 - `choose_root(u, r1, r2)`.

Level type should be additive, i.e. implement `+`, `-` and `zero`.

[Tarjan (1975)](https://doi.org/10.1145/321879.321884) gives the
amortized bound for union with path compression.
[Tarjan and van Leeuwen (1984)](https://doi.org/10.1145/62.2160)
analyze one-pass variants, including path halving."""
abstract type AbstractUnionFind{J<:Integer} end

@inline indextype(::AbstractUnionFind{J}) where{J<:Integer} = J
@inline leveltype(::AbstractUnionFind) = SZero
# default accessors: (the simplest case happens to be `MinUnionFind`)
@inline Base.checkbounds(u::AbstractUnionFind, i) = checkbounds(u.parent, i)
@inline Base.eachindex(u::AbstractUnionFind{J}) where{J<:Integer} =
	map(J, eachindex(u.parent))
Base.@propagate_inbounds getparent(u::AbstractUnionFind, i) = u.parent[i]
"""    setparent!(u, i, j, recount);

`recount` to be set only if `i` was *not* in `j`'s tree before."""
Base.@propagate_inbounds setparent!(u::AbstractUnionFind, i, j, _) =
	u.parent[i] = j
"`true` if `r1` is the root to use, `false` if it is `r2`"
@inline choose_root(u::AbstractUnionFind, r1, r2) = r1 ≤ r2
# by default, no level:
"level(i) - level(parent(i))"
@inline getlevel(::AbstractUnionFind, _) = Zero
@inline setlevel!(::AbstractUnionFind, _, ::SZero) = Zero

#««2 Reading the data structure
# FIXME: we have three algorithms:
#  - do-nothing root computation,
#  - path-halving root computation,
#  - single-pass, full path compression.
# Which ones are actually needed?
"""    root_level(s, i)
Follows the `parent` links upwards to the root of the forest.
Returns the found root, and the potential difference V(i) - V(root)"""
function root_level(u::AbstractUnionFind, i)
	@boundscheck checkbounds(u, i)
	i = indextype(u)(i) # type-stability in loop
	l = zero(leveltype(u))
	@inbounds while true
		j = getparent(u, i)
		(i == j) && return (j, l)
		k = getparent(u, j)
		li, lj = getlevel(u, i), getlevel(u, j)
		# compress the chain i->j->k:
		lij = li + lj
		setparent!(u, i, k, false)
		setlevel!(u, i, lij)
		l+= lij
		i = k
	end
end

"""    root(u, i)

Returns the root of the elements linked to `i`."""
Base.@propagate_inbounds root(u::AbstractUnionFind, i) = first(root_level(u, i))

"""    representatives(u)

All the root representatives (not sorted or uniqued). """
representatives(u::AbstractUnionFind) =
	(@inbounds(root(u, i)) for i in eachindex(u))

"""    compress!(u, i)

Fully compresses the path from `i` to its root."""
function compress!(u::AbstractUnionFind, i)
	@boundscheck checkbounds(u, i)
	# first compute the root potential:
	r = indextype(u)(i)
	level = zero(leveltype(u)) # invariant: V(i) - V(r) = level
	@inbounds while getparent(u, r) ≠ r
		level+= getlevel(u, r)
		r = getparent(u, r)
	end
	# then compress the path, preserving the potential:
	@inbounds while i ≠ r
		j, dl = getparent(u, i), getlevel(u, i)
		setparent!(u, i, r, false)
		setlevel!(u, i, level)
		i = j
		level-= dl
	end
end

@inline function compress!(u::AbstractUnionFind)
	for i in eachindex(u)
		@inbounds compress!(u, i)
	end
end

#««2 Editing the data structure: `connect!`
"""    try_connect!(u, i1, i2, δ = Zero)

Connects `i1` to `i2` and sets `V(i2) = V(i1) + δ`;
returns `true` if consistent."""
function try_connect!(u::AbstractUnionFind, i1, i2, δ = Zero)
	δ = leveltype(u)(δ)
	@boundscheck checkbounds(u, i1)
	@boundscheck checkbounds(u, i2)
	@inbounds begin
		r1, l1 = root_level(u, i1) # V(i1) = V(r1) + l1
		r2, l2 = root_level(u, i2) # V(i2) = V(r2) + l2
		# Invariant to preserve: δ = V(i2)-V(i1) = V(r2)+l2-V(r1)-l1
		dl = l2 - l1
		if r1 == r2 # both already have the same root
			return δ == dl
		end
		# merge into the larger branch
		if choose_root(u, r1, r2)
			setparent!(u, r2, r1, true)
			setlevel!(u, r2, δ - dl)
		else
			setparent!(u, r1, r2, true)
			setlevel!(u, r1, dl - δ)
		end
	end
	return true
end

"""   connect!(u, i1, i2, δ = Zero)
Sets `level[i2] == level[i1] + δ`; throws `ArgumentError` if inconsistent."""
@inline connect!(u::AbstractUnionFind, i1, i2, δ = Zero) =
	try_connect!(u, i1, i2, δ) ? u :
		_throw_argerror("inconsistent level difference between ", i1, " and ", i2)

#««1 Concrete subtypes
#««2 `MinUnionFind`: min-index merging; and `compact_map`:
"""    MinUnionFind{J} <: AbstractUnionFind{J}

Incrementally computes equivalence classes on indices of type `J`;
the representative of each class will be its min index."""
struct MinUnionFind{J<:Integer} <: AbstractUnionFind{J}
	parent::Vector{J}
	@inline MinUnionFind{J}(n::Integer) where{J} =
		(@assert n ≥ 0; new{J}(collect(J, 1:n)))
end
@inline MinUnionFind(n::Integer) = MinUnionFind{typeof(n)}(n)
# this uses all the default impls from `AbstractUnionFind`!
#««2 `UnionFind`: tree-size merging
"""    UnionFind{J} <: AbstractUnionFind{J}

Incrementally computes equivalence classes on indices of type `J`,
using tree-size-based merging."""
struct UnionFind{J<:Integer} <: AbstractUnionFind{J}
	parent::Vector{J}
	treesize::Vector{J}
	@inline UnionFind{J}(n) where{J<:Integer} =
		(@assert n ≥ 0; new{J}(collect(J, 1:n), ones(J, n)))
end
@inline UnionFind(n::Integer) = UnionFind{typeof(n)}(n)
Base.@propagate_inbounds function setparent!(u::UnionFind, i, j, recount::Bool)
	u.parent[i] = j
	recount && (u.treesize[j]+= u.treesize[i])
end
Base.@propagate_inbounds choose_root(u::UnionFind, r1, r2) =
	u.treesize[r1] ≥ u.treesize[r2]
#««2 `LevelStructure`: integrates a level function
"""    LevelStructure{J,L} <: AbstractUnionFind{J}

Incrementally merges elements while also integrating a "level" function
on each connected component.

More precisely, the caller supplies a (simply connected) graph and a 1-cochain
(defined by the difference of its value along each edge),
and this structure integrates that 1-cochain to a 0-cochain."""
struct LevelStructure{J<:Integer,L} <: AbstractUnionFind{J}
	# We could have an `AbstractUnionFind` as a subfield;
	# however, for now, integrating it here is simpler:
	parent::Vector{J}
	treesize::Vector{J}
	level::Vector{L}
	@inline LevelStructure{J,L}(n, v = zeros(L, n)) where{J<:Integer, L} =
		(@assert n ≥ 0; new{J,L}(collect(J, 1:n), ones(J, n), v))
end
@inline LevelStructure{J}(n, v::AbstractVector{L}) where{J,L} =
	LevelStructure{J,L}(n, v)
@inline LevelStructure(n::Integer, v) = LevelStructure{typeof(n)}(n, v)
@inline leveltype(::LevelStructure{<:Any,L}) where{L} = L
Base.@propagate_inbounds function setparent!(u::LevelStructure, i, j,
		recount::Bool)
	u.parent[i] = j
	recount && (u.treesize[j]+= u.treesize[i])
end
Base.@propagate_inbounds getlevel(u::LevelStructure, i) = u.level[i]
Base.@propagate_inbounds setlevel!(u::LevelStructure, i, x) = (u.level[i] = x)
Base.@propagate_inbounds choose_root(u::LevelStructure, r1, r2) =
	u.treesize[r1] ≥ u.treesize[r2]

# FIXME: we *might* need to keep this one, with the min-level merge!
#  """   root!(u::LevelStructure)
#  
#  Puts the level structure in standard form: each entry now has as its parent
#  the first, lowest-level entry in the equivalence class. Returns `u`.
#  """
#  function root!(u::LevelStructure{J}) where{J}
#  	n = J(length(u.parent))
#  	@inbounds for i in one(J):n
#  		root_and_level(u, i)
#  #  		r, l = root_and_level(u, i)
#  #  		u.parent[i] = r; u.level[i] = l
#  	end
#  	# store here the lowest level in each class:
#  	best = zeros(J, n)
#  	@inbounds for i in one(J):n
#  		r = u.parent[i]
#  		j = best[r]
#  		if iszero(j) || u.level[i] < u.level[j]
#  			best[r] = i
#  		end
#  	end
#  	# save the base level for each class, before updating
#  #  	base = [ iszero(i) ? zero(eltype(u.level)) : u.level[i] for i in best]
#  	fill!(u.treesize, zero(J))
#  	@inbounds for i in one(J):n
#  		r = u.parent[i]
#  		p = best[r]
#  		u.parent[i] = p
#  		u.treesize[p]+= one(J)
#  		if i ≠ p
#  			u.level[i]-= u.level[p]
#  		end
#  	end
#  	@inbounds for p in best
#  		if !iszero(p)
#  			u.level[p] = zero(eltype(u.level))
#  		end
#  	end
#  	u
#  end

#««1 Applications: `quotient_map`, `least_repr`
#««2 `_root_map` and variants
"""    _root_map(shortcut, compact, [J=Int32], n, relation)

Computes a map of representatives for the symmetric transitive closure
of `relation`.

If `shortcut::Val{true}` and `relation` merges no elements
(i.e. all pairs lie on the diagonal), returns `(n, nothing)`.

If `compact::Val{false}`, then the representative for each class
is its smallest element. If `compact::Val{true}`, then the representatives
are compacted to an interval `1:m`.

In both cases, return `m, repr`, where `repr` is the root map."""
@inline _root_map(shortcut, compact, etc...) =
	_root_map(shortcut, compact, Int32, etc...)
function _root_map(shortcut, compact, ::Type{J}, n::Integer, relation) where{J}
	u = MinUnionFind{J}(n)
	merged = false
	for (i, j) in relation
		x = root(u, J(i))
		y = root(u, J(j))
		x == y && continue
		connect!(u, x, y)
		merged = true
	end
	# if we are allowed to take the shortcut, use it:
	(shortcut isa Val{true}) && !merged && return (Int(n), nothing)

	repr = Vector{J}(undef, n)
	m = 0
	@inbounds for i in 1:n
		# we know that the representative for each class is its smallest
		# member, so each new class is signalled by the appearance of its root:
		r = root(u, i)
		if r == i # this is a root element; mark a new class:
			m+= 1
			repr[i] = (compact isa Val{true}) ? J(m) : J(i)
		else
			repr[i] = repr[r]
		end
	end
	return (m, repr)
end

"""    quotient_map([J = Int32,] n, relation)

Given `relation`, an iterator of pairs of equivalent elements of `1:n`,
computes its transitive, symmetric closure, and returns a pair `(m, f)`,
where `m` is the number of classes and `f` is the  quotient map `1:n` -> `1:m`.

`relation` is provided as an iterator of pairs of equivalent elements."""
@inline quotient_map(etc...) = _root_map(Val(false), Val(true), etc...)

"""    try_quotient_map([J = Int32,] n, relation)

Computes the transitive closure.
If no elements were merged, returns (n, `nothing`);
otherwise, returns the same values as `quotient_map(J, n, relation)`."""
@inline try_quotient_map(etc...) = _root_map(Val(true), Val(true), etc...)

"""    least_repr([J = Int32,] n, relation)

Given `relation`, an iterator of pairs of equivalent elements of `1:n`,
computes its transitive, symmetric closure, and returns a pair `(m, f)`,
where `m` is the number of classes and `f` maps each index
to the smallest member of its class."""
@inline least_repr(etc...) = _root_map(Val(false), Val(false), etc...)

"""    try_least_repr([J = Int32,] n, relation)

Computes the transitive closure, similarly to `least_repr`.
If `relation` merges no element (i.e. if all pairs lie on the diagonal),
returns `(n, nothing)`."""
@inline try_least_repr(etc...) = _root_map(Val(true), Val(false), etc...)

#««2 `EquivalenceStructure`
"""    EquivalenceStructure{J<:Integer,V}

Equivalence structure for arbitrary (sortable) objects,
including when the objects are sparse."""
struct EquivalenceStructure{J<:Integer,V}
	# `elements`: unique sorted list of elements in the relation
	# `repr`: maps indices of `elements` to the index of
	# the smallest element in the class.
	elements::Vector{V}
	repr_index::Vector{J}
	nclasses::Int
end
@inline elements(eqv::EquivalenceStructure) = eqv.elements
@inline nclasses(eqv::EquivalenceStructure) = eqv.nclasses
"""    representative_index(eqv, i)

`j` such that `representative(eqv, element[i]) = element[j]."""
@inline representative_index(eqv::EquivalenceStructure, i) = eqv.repr_index[i]
@inline Base.isempty(eqv::EquivalenceStructure) = isempty(elements(eqv))

"""    try_equivalence_structure([J = Int32,] relation)

Builds a sparse equivalence structure given by the pairs in `relation`.
Returns `nothing` if `relation` is empty or merges no elements
(i.e. entirely in the diagonal)."""
try_equivalence_structure(relation) = try_equivalence_structure(Int32, relation)
function try_equivalence_structure(::Type{J}, relation) where{J<:Integer}
	rel_flat = [x for pair in relation for x in pair]
	isempty(rel_flat) && return nothing
	# first factor out the type of the elements;
	# that is, given the relation R ⊂ X²,
	# build a bijection U = ⟦1,n⟧ ≈ X and the corresponding relation R' ⊂ U².
	# Here, `elements` is U ≈ X, and `partition(idx, 2)` is R'.
	elements, idx = uniquenames(J, rel_flat)
	# Now compute the least representatives for each class in R':
	nclasses, repr_index = try_least_repr(J, length(elements),
		Iterators.partition(idx, 2))
	isnothing(repr_index) && return nothing
	return EquivalenceStructure{J,eltype(elements)}(elements, repr_index,
		nclasses)
end
"""    representative(eqv::EquivalenceStructure, x)

Returns the smallest element of the class of `x`,
or `x` itself if it does not belong to the relation."""
@inline function representative(eqv::EquivalenceStructure, x)
	i = searchsorted(eqv.elements, x)
	isempty(i) && return x
	return eqv.elements[eqv.repr_index[first(i)]]
end
""""Iterator over `(element, representative)` pairs for non-root elements."""
@inline substitutions(s::EquivalenceStructure) =
	((s.elements[i] => s.elements[s.root_idx[i]])
	 for i in eachindex(s.elements) if s.root_idx[i] ≠ i)

#  """   lowest_representatives(relation, elements)
#  
#  Given a unique+sorted vector `labels` and a list of relations
#  (as pairs of elements of `labels`), returns the list of
#  least member of each class, as a list aligned with `labels`.
#  """
#  function lowest_representatives(relation, labels)
#  	n = length(labels)
#  	u = UnionFind(n)
#  	for (x, y) in relation
#  		i, j = searchsortedfirst.(Ref(labels), (x, y))
#  		(i ≤ n && isequal(labels[i], x)) || throw(KeyError(x))
#  		(j ≤ n && isequal(labels[j], y)) || throw(KeyError(y))
#  		connect!(u, i, j)
#  	end
#  	r = representatives(u)
#  	firstindex = fill(n+1, n)
#  	for (i, c) in pairs(r)
#  		firstindex[c] = min(firstindex[c], i)
#  	end
#  	return labels[firstindex[r]]
#  end
#»»1
#««1 `EquivalenceStructure` -- old code, kept in case we find a use for it
#  """    EquivalenceStructure
#  
#  Equivalence structure for arbitrary (sortable) objects. Useful methods:
#   - `elements(s)`: (unique+sorted) list of all elements.
#   - `equivalent(s, x, y)`: boolean equivalence test.
#   - `class(s, x)`: list of all elements equivalent to `x`.
#   - `classes(s)`: iterator over all equivalence classes.
#   - `representative(s, x)`: same as `first(class(s, x))`.
#  """ 
#  struct EquivalenceStructure{J,V}
#  	elements::V
#  	class_idx::Vector{J}
#  	class::Vector{Vector{J}}
#  end
#  @inline elements(s::EquivalenceStructure) = s.elements
#  @inline classes(s::EquivalenceStructure) = (s.elements[c] for c ∈ s.class)
#  "Either the position of an element in the list, or `nothing`."
#  @inline function index(s::EquivalenceStructure, x)
#  	i = searchsortedfirst(elements(s), x)
#  	i > length(elements(s)) && return nothing
#  	return isequal(s.elements[i], x) ? i : nothing
#  end
#  "Class index of an element in the list, or throws `KeyError`."
#  @inline function class_index(s::EquivalenceStructure, x)
#  	i = index(s, x)
#  	isnothing(i) && throw(KeyError(x))
#  	return s.class_idx[i]
#  end
#  "Equivalence test for two elements."
#  @inline function equivalent(s::EquivalenceStructure, x, y)
#  	i, j = index.(Ref(s), (x, y))
#  	!isnothing(i) && !isnothing(j) && s.class_idx[i] == s.class_idx[j]
#  end
#  "The whole class of an element, as a `Vector`."
#  class(s::EquivalenceStructure, x) = s.elements[s.class[class_index(s, x)]]
#  "A canonical representative of the class of an element."
#  representative(s::EquivalenceStructure, x) =
#  	s.elements[first(s.class[class_index(s, x)])]
#  
#  """    Representatives
#  An iterator over representatives of classes in an `EquivalenceStructure`."""
#  struct Representatives{J,V}
#  	eqv::EquivalenceStructure{J,V}
#  end
#  @inline representatives(s::EquivalenceStructure) = Representatives(s)
#  @inline Base.keys(r::Representatives) = elements(r.eqv)
#  @inline Base.length(r::Representatives) = length(keys(r))
#  @inline Base.values(r::Representatives) =
#  	(r.eqv.elements[first(r.eqv.class[i])] for i ∈ r.eqv.class_idx)
#  @inline Base.pairs(r::Representatives) = r
#  @inline Base.getindex(r::Representatives, x) = representative(r.eqv, x)
#  @inline Base.eltype(::Type{Representatives{J,V}}) where{J,V} =
#  	Pair{eltype(V), eltype(V)}
#  function Base.iterate(r::Representatives, i = 1)
#  	i > length(r) && return nothing
#  	s = r.eqv
#  	x = s.elements[i]
#  	return (x => s.elements[first(s.class[s.class_idx[i]])], i+1)
#  end
#  
#  """    equivalence_structure(n, relation)
#  
#  Builds classes on `1:n` from the given `relation` (an iterator over
#  connected pairs (i,j)), including singleton elements.
#  Returns an `EquivalenceStructure` struct.
#  """
#  function equivalence_structure(n::Integer, relation)
#  	J = typeof(n)
#  	u = UnionFind(n)
#  	for (x, y) in relation
#  		connect!(u, x, y)
#  	end
#  	classes = Vector{J}[]
#  	class_idx = Vector{J}(undef, n)
#  	# the roots are already known at this point, we can set up the list of
#  	# classes:
#  	@inbounds for i in one(n):n
#  		if u.parent[i] == i
#  			push!(classes, J[])
#  			class_idx[i] = J(length(classes))
#  		end
#  	end
#  	@inbounds for i in one(n):n
#  		c = class_idx[root(u, i)]
#  		class_idx[i] = c
#  		push!(classes[c], i)
#  	end
#  	return EquivalenceStructure(Base.OneTo(n), class_idx, classes)
#  end
#  """    equivalence_structure(relation)
#  Builds classes including only the elements which appear
#  anywhere in the relation.
#  """
#  equivalence_structure(relation) = equivalence_structure(Int32, relation)
#  function equivalence_structure(J::Type{<:Integer}, relation)
#  	rel_flat = collect(Iterators.flatten(relation))
#  	names, idx = uniquenames(J, rel_flat)
#  	eqv = equivalence_structure(J(length(names)), Iterators.partition(idx, 2))
#  	return EquivalenceStructure(names, eqv.class_idx, eqv.class)
#  end
#  
#  """    lowest_representatives(relation)
#  
#  Consumes the `relation`, returns sorted distinct elements
#  and, in a matching list, the least class member for each element."""
#  function lowest_representatives(relation)
#  	eqv = equivalence_structure(relation)
#  	return elements(eqv), collect(values(representatives(eqv)))
#  end

#»»1
#»»1
end # module EquivalenceStructures

