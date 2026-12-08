"""
    SpatialSorting

This module provides a way to compute intersections among a set of boxes.
The following functions are provided (not exported):

 * `intersections(boxes)`: returns the set of all indexes of
   intersecting pairs of boxes in   the list.
 * `t = tree(boxes)`: returns a bounded volume hierarchy
   computed from the given boxes.
 * `search(tree, box)`: returns the vector of indices of those `boxes`
   which intersect the `box` parameter.
 * `duplicates(points, ε)`: returns the set of all indexes of pairs of
   ε-duplicate points.
 * `inclusions(points, boxes, ε)`

The `tree` function has an average-time quasi-linear complexity
(w.r.to the number of boxes), while `search(tree, box)` is quasi-constant.

The `boxes` may be of any type, as long as the following operations exist:
 - `SpatialSorting.position(box)`: converts the box to a point
   (`AbstractVector`) representing the position of the box
   (e.g. the box center, or any affine transformation thereof);
 - `Base.merge(box1, box2)`: (any superset of) the union of the two boxes;
 - `SpatialSorting.intersects(box1, box2)`: returns true iff intersection is not empty (default is `!isempty(box1 ∩ box2)`).
"""
module SpatialSorting
using StaticArrays

"""    Box{P}

A closed axis-aligned bounding box (AABB), delimited by points of type `P`.
"""
struct Box{P}
	min::P
	max::P
	@inline Box{P}(min, max) where{P} = new{P}(min, max)
	@inline Box(min, max) = Box{typeof(min)}(min, max)
end
@inline Base.eltype(::Type{Box{P}}) where{P} = P
@inline Base.eltype(b::Box) = eltype(typeof(b))
@inline Base.min(b::Box) = b.min
@inline Base.max(b::Box) = b.max
@inline Base.in(x::AbstractVector, b::Box) = all(min(b) .≤ x .≤ max(b))
@inline Base.isempty(b::Box) = any(min(b) .> max(b))
@inline Base.intersect(a::Box, b::Box) =
	Box(max.(a.min, b.min), min.(a.max, b.max))
@inline Base.merge(a::Box, b::Box) = Box(min.(a.min, b.min), max.(a.max, b.max))
@inline position(b::Box) = b.min + b.max
@inline intersects(a::Box, b::Box) = all(eachindex(a.min)) do i
	a.min[i] ≤ a.max[i] && b.min[i] ≤ b.max[i] &&
	a.min[i] ≤ b.max[i] && b.min[i] ≤ a.max[i]
end
@inline Base.issubset(a::Box, b::Box) = isempty(a) ||
	(all(min(a) .≥ min(b)) && all(max(a) .≤ max(b)))

"""    bounding_box(points)
"""
function bounding_box(points)
	P = eltype(points)
	if isempty(points)
		return Box(zero(P) .+ one(eltype(P)), zero(P))
	end
	lo = hi = @inbounds first(points)
	@inbounds for p in Iterators.drop(points, 1)
		lo = min.(lo, p)
		hi = max.(hi, p)
	end
	return Box(lo, hi)
end
# faster `argmax`.
@inline _argmax_fast(v) = argmax(v)
@inline _argmax_fast(v::StaticVector{2}) = v[1] < v[2] ? 2 : 1
@inline _argmax_fast(v::StaticVector{3}) =
	v[1] < v[2] ? (v[2] < v[3] ? 3 : 2) : (v[1] < v[3] ? 3 : 1)
@inline function largest_spread_coord(points)
	lo = hi = @inbounds first(points)
	@inbounds for p in Iterators.drop(points, 1)
		lo = min.(lo, p)
		hi = max.(hi, p)
	end
	return _argmax_fast(hi - lo)
end

"""   BoxTree{J,B}

A tree describing a bounded volume hierarchy, using boxes of type `B`
and indices of type `J`.

The hierarchy is represented using a complete binary tree:
inner node `k` contains its children `2k` and `2k+1`.
If the boxes associated to two inner nodes do not intersect,
then neither can any of their children. In addition, the tree is balanced.

In addition, a `leaf` table stores the leaf permutation.
"""
struct BoxTree{J<:Integer,B}
	box::Vector{B}
	leaf::Vector{J} # permutation of the leaves
	firstleaf::Int # precomputation: last level is incomplete
	@inline function BoxTree{J,B}(::UndefInitializer, n) where{J<:Integer,B}
		@assert(n ≥ 0, "Invalid leaf count")
		m = n < 2 ? n : prevpow(2, n-1) << 1
		new{J,B}(Vector{B}(undef, max(0, 2n-1)), collect(one(J):J(n)), m)
	end
end
@inline nleaves(t::BoxTree{J}) where{J} = J(length(t.leaf))

"Maps index into heap to original index"
@inline function to_leaf(t::BoxTree, i::Integer)
	d = t.firstleaf
	return t.leaf[i ≥ d ? i - d + 1 : i - d + 1 + nleaves(t)]
end

"""    SpatialSorting.tree(boxes; position)
Builds a tree representing the spatial disposition of the boxes.
"""
tree(boxes; kw...) = tree(Int32, boxes; kw...)
function tree(::Type{J}, boxes; position = position) where{J<:Integer}
	Base.require_one_based_indexing(boxes)
	n = length(boxes)
	n ≤ typemax(J) || throw(OverflowError("number of boxes ($n) exceeds typemax($J)"))
	tree = BoxTree{J,eltype(boxes)}(undef, n)
	iszero(n) && return tree

	# Number of leaves in the left branch of a complete binary tree with n leaves.
	# https://oeis.org/A006165
	@inline function leftcount(n::Integer)
		m = prevpow(2, n-1)
		min(m, n - (m >> 1))
	end
	# counts the number of leaves in the subtree below node `i`
	@inline function subtree_nleaves(i::Int)
		# number of levels between `i` and the leaves:
		levels = leading_zeros(i) - leading_zeros(tree.firstleaf)
		# the subtree starts as (i<<levels), and should be (1<<levels) wide;
		start = i << levels
		span = 1 << levels
		# but leaves after lastleaf (=2n-1) should be *raised* by one level,
		# i.e. replaced by their *parent*. This is the count of leaves at bottom:
		bottom = clamp(2*n - start, 0, span)
		return (span >> 1) + (bottom >> 1)
	end

	if n > 1
		# `interval[k]` is the range of leaves accessed by inner node `k`
		points = position.(boxes)
		start = 1
		@inbounds for i in 1:(n-1)
			# at the start of a new level, the subtree restarts from the left:
			ispow2(i) && (start = 1)
			nleaves = subtree_nleaves(i)
			subtree = view(tree.leaf, start:(start+nleaves-1))
			axis = largest_spread_coord(view(points, subtree))
			partialsort!(subtree, leftcount(length(subtree)); by=i->points[i][axis])
			start+= nleaves
		end
	end
	@inbounds for i in n:2n-1
		tree.box[i] = boxes[to_leaf(tree, i)]
	end
	@inbounds for i in n-1:-1:1
		tree.box[i] = merge(tree.box[2i], tree.box[2i+1])
	end
	return tree
end

"""    search!(found, tree, box, todo)

Fills `found` with the indices in `tree` which intersect `box`.
`todo` is an optional already-allocated stack; it is left empty.
"""
function search!(found::Vector{J}, tree::BoxTree{J}, box,
		todo = sizehint!(Int[], 64)) where{J<:Integer}
	@assert(found !== todo, "found, todo must be distinct buffers")
	empty!(found)
	empty!(todo)
	n = nleaves(tree)
	iszero(n) && return found
	push!(todo, one(J))
	while !isempty(todo)
		i = pop!(todo)
		while intersects(tree.box[i], box)
			if i ≥ n # this is a leaf:
				push!(found, to_leaf(tree, i))
				break
			else # this is an inner node. we descend left, pushing right on the stack
				push!(todo, 2i+1)
				i = 2i
			end
		end
	end
	return found
end
"""    SpatialSorting.search(tree, box)
Returns a vector of all indices of leaves which intersect the `box`."""
search(tree::BoxTree{J}, box) where{J<:Integer} = search!(J[], tree, box)

"""    SpatialSorting.intersections([T = Int32,] boxes)
The set of all non-empty intersection of the boxes,
as a `Vector` of pairs of unordered indices.
Complexity is quasi-linear in the number of boxes,
but also depends on the number of intersecting pairs. """
intersections(boxes) = intersections(Int32, boxes)
function intersections(::Type{J}, boxes) where{J<:Integer}
	result = NTuple{2,J}[]
	n = length(boxes)
	n < 2 && return result
	t = tree(J, boxes)
	todo = sizehint!(NTuple{2,Int}[], 128)
	@inline check!(i, j) =
		@inbounds intersects(t.box[i], t.box[j]) && push!(todo, (i, j))
	@inbounds for root in 1:n-1
		check!(2root, 2root+1)
		while !isempty(todo)
			a, b = pop!(todo)
			if a < n
				if b < n
					check!(2a, 2b)
					check!(2a+1, 2b)
					check!(2a+1, 2b+1)
					check!(2a, 2b+1)
				else
					check!(2a, b)
					check!(2a+1, b)
				end
			elseif b < n
				check!(a, 2b)
				check!(a, 2b+1)
			else
				push!(result, minmax(to_leaf(t, a), to_leaf(t, b)))
			end
		end
	end
	return result
end

"""   SpatialSorting.duplicates(points, ε)
The pairs of indices (i,j) such that ‖p[i]-p[j]‖∞ ≤ ε.
"""
duplicates(points, ε = false) = duplicates(Int32, points)
function duplicates(::Type{J}, points, ε = false) where{J<:Integer}
	# FIXME: do we need Float64 there?
	T = promote_type(eltype(eltype(points)), eltype(ε))
	εT = T(ε)
	boxes = [let q = T.(p); Box(q, q .+ εT) end for p in points]
	return intersections(J, boxes)
end

"""    SpatialSorting.inclusions(points, boxes, ε)
Indices (i, j) such that `point[i] ∈ box[j]`.
"""
inclusions(boxes, points, ε = false) = inclusions(Int32, points, ε)
function inclusions(::Type{J}, points, boxes, ε) where{J<:Integer}
	result = NTuple{2,J}[]
	(isempty(points) || isempty(boxes)) && return result
	T = promote_type(eltype(eltype(boxes)), eltype(eltype(points)), typeof(ε))
	t = tree(J, boxes)
	εT = T(ε)
	found = J[]
	todo = sizehint!(Int[], 64)
	@inbounds for (i, p) in pairs(points)
		pT = T.(p)
		for j in search!(found, t, Box(pT .- εT, pT .+ εT), todo)
			push!(result, (J(i), j))
		end
	end
	return result
end

function print_tree(io::IO, t::BoxTree, i=1)
	iszero(nleaves(t)) && return
	print(io, " "^ndigits(i, base=2))
	if i < nleaves(t)
		println(io, "node(", i, "):", t.box[i])
		print_tree(io, t, 2i)
		print_tree(io, t, 2i+1)
	else
		println(io, i, " -> leaf ", to_leaf(t, i))
	end
end
print_tree(t::BoxTree) = print_tree(stdout, t)
Base.show(io::IO, ::MIME"text/plain", t::BoxTree) = print_tree(io, t)
end # module SpatialSorting
