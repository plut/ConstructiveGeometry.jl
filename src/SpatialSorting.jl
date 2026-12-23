isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
"""
    SpatialSorting

This module provides a way to compute intersections among a set of boxes.
The following functions are provided (not exported):

 * `intersections(boxes)`: an iterator over all pairs of indices
   of intersecting boxes; only sorted pairs `(i,j)` with `i < j`.
 * `t = tree(boxes; position)`: returns a bounded volume hierarchy
   computed from the given boxes.
 * `search(tree, box)`: returns an iterator over indices of those `boxes`
   which intersect the `box` parameter.
 * `duplicates(points, ε)`: iterates over all indexes of pairs of
   ε-duplicate points.
 * `inclusions(points, boxes, ε)`

The `tree` function has an average-time quasi-linear complexity
(w.r.to the number of boxes), while `search(tree, box)` is quasi-constant.

The `boxes` may be of any type, as long as the following operations exist:
 - `SpatialSorting.center(box)`: converts the box to a point
   (`AbstractVector`) representing the position of the box
   (e.g. the box center, or any affine transformation thereof);
 - `Base.merge(box1, box2)`: (any superset of) the union of the two boxes;
 - `SpatialSorting.intersects(box1, box2)`: returns true iff intersection is not empty (default is `!isempty(box1 ∩ box2)`).
"""
module SpatialSorting
using StaticArrays
using ..BasicGeometry: verify, istolerance

"non-allocating version of `Base.partialsort!`."
Base.@propagate_inbounds function partialqsort!(array, k; by::F) where{F}
	lo, hi = firstindex(array), lastindex(array)
	while lo < hi
		mid = (lo + hi) >>> 1
		a, b, c = by(array[lo]), by(array[mid]), by(array[hi])
		pivot = max(min(a, b), min(max(a, b), c)) # median of 3
		i, j = lo, hi
		while i ≤ j
			while by(array[i]) < pivot; i+=1 end
			while by(array[j]) > pivot; j-= 1 end
			if i ≤ j
				array[i], array[j] = array[j], array[i]
				i+= 1
				j-= 1
			end
		end
		if k ≤ j
			hi = j
		elseif k ≥ i
			lo = i
		else
			return
		end
	end
end

"Same as `Base.permute!`, except it leaves the permutation untouched."
@inline function stable_permute!(array, perm::AbstractVector{<:Signed};
		getperm::F = Base.getindex) where{F}
	@inbounds for start in eachindex(array, perm)
		# follow the permutation cycle starting at `start`, unless it is
		# already visited (which is marked with a minus sign):
		perm[start] < 0 && continue
		i = start; save = array[start]
		while true # follow the cycle
			next = abs(getperm(perm, i))
			perm[i] = -perm[i] # mark as visited
			next == start && break
			array[i] = array[next]
			i = next
		end
		array[i] = save
	end
	perm.= .- perm
end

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
@inline center(b::Box) = b.min + b.max
#  @inline intersects(a::Box, b::Box) = all(eachindex(a.min)) do i
#  	a.min[i] ≤ a.max[i] && b.min[i] ≤ b.max[i] &&
#  	a.min[i] ≤ b.max[i] && b.min[i] ≤ a.max[i]
#  end
@inline function intersects(a::Box, b::Box)
	@inbounds for i in eachindex(a.min)
		(a.min[i] ≤ a.max[i] && b.min[i] ≤ b.max[i] &&
		a.min[i] ≤ b.max[i] && b.min[i] ≤ a.max[i]) || return false
	end
	return true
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
	n = length(points)
	step = max(1, n >>> 5) # sample up to ~64 points for O(1) axis selection on large subtrees
	@inbounds for i in (1+step):step:n
		p = points[i]
		lo = min.(lo, p)
		hi = max.(hi, p)
	end
	return _argmax_fast(hi - lo)
end

"""   BoxTree

A tree describing a bounded volume hierarchy.

The hierarchy is represented using a complete binary tree:
inner node `k` contains its children `2k` and `2k+1`.
If the boxes associated to two inner nodes do not intersect,
then neither can any of their children. In addition, the tree is balanced.

In addition, a `leaf` table stores the leaf permutation.

The first `n-1` indices hold inner nodes, then the last `n` indices
hold the leaves.
"""
struct BoxTree{X<:AbstractVector{<:Integer}, Y}
	perm::X # permutation of the leaves
	box::Y
	firstleaf::Int # precomputation: last level is incomplete
	@inline BoxTree(perm::AbstractVector{<:Integer}, box::AbstractVector) =
		new{typeof(perm),typeof(box)}(perm, box, firstleaf(length(perm)))
end
@inline firstleaf(n::Int) = n < 2 ? n : prevpow(2, n-1) << 1
@inline indextype(::Type{<:BoxTree{V}}) where{V} = eltype(V)
@inline indextype(t::BoxTree) = indextype(typeof(t))
@inline nleaves(t::BoxTree) = indextype(t)(length(t.perm))

"Maps index into heap to original index"
@inline function to_leaf(t::BoxTree, i::Integer)
	d = t.firstleaf
	return t.perm[i ≥ d ? i - d + 1 : i - d + 1 + nleaves(t)]
end

#  "counts the number of leaves in the subtree below node `i`."
"counts the number of leaves in a tree with `n` nodes, below node `i`."
@inline function subtree_nleaves(t::BoxTree, i::Int)
	n = nleaves(t)
	# number of levels between `i` and the leaves:
	height = leading_zeros(i) - leading_zeros(t.firstleaf)
	# the subtree starts as (i<<height), and should be (1<<height) wide;
	start = i << height
	span = 1 << height
	# but leaves after lastleaf (=2n-1) should be *raised* by one level,
	# i.e. replaced by their *parent*. This is the count of leaves at bottom:
	bottom = clamp(2*n - start, 0, span)
	return (span >> 1) + (bottom >> 1)
end
"""Number of leaves in the left branch of a complete binary tree with n leaves.
https://oeis.org/A006165"""
@inline function leftcount(n::Integer)
	m = prevpow(2, n-1)
	min(m, n - (m >> 1))
end

"""    SpatialSorting.tree(boxes; position)
Builds a tree representing the spatial disposition of the boxes.
"""
tree(boxes; kw...) = tree(Int32, boxes; kw...)
function tree(J::Type{<:Integer}, itr; position::F = center) where{F}
	# `src` is an indexable, known-sixe version of `itr`,
	# avoiding allocation if at all possible:
	if Base.IteratorSize(itr) isa Base.SizeUnknown || !applicable(getindex,itr,1)
		src = collect(itr)
	else
		src = itr
	end
	n = length(src)
	n ≤ typemax(J) ||
		throw(OverflowError("number of boxes ($n) exceeds typemax($J)"))
	boxes = similar(src, max(0, 2n-1))
	tree = BoxTree(collect(J(1):J(n)), boxes)
	if n ≤ 1
		(n == 1) && (@inbounds boxes[1] = src[1])
		return tree
	end
	points = position.(src)
	start = 1
	@inbounds for i in 1:(n-1)
		# at the start of a new level, the subtree restarts from the left:
		ispow2(i) && (start = 1)
		nleaves = subtree_nleaves(tree, i)
		subtree = view(tree.perm, start:(start+nleaves-1))
		axis = largest_spread_coord(view(points, subtree))
		@inbounds partialqsort!(subtree, leftcount(length(subtree));
			by=let axis=axis, points=points; i->points[i][axis] end)
		start+= nleaves
	end
	# rearrange the leaves in the order matching the computed permutation
	# i.e. leaves[i] = orig[to_leaf(tree, n-1+i)]
	@inbounds for i in 1:n
		boxes[n - 1 + i] = src[to_leaf(tree, n - 1 + i)]
	end

	# Merge boxes bottom-up
	# Note that this is O(n) since we already know the tree, whereas using
	# this instead of `largest_spread_coord` would be O(n log n).
	@inbounds for i in n-1:-1:1
		boxes[i] = merge(boxes[2i], boxes[2i+1])
	end
	return tree
end

"""    BoxIntersections{S,B1,B2}
An iterator over all the intersections between one or two `BoxTree` structures.
The boolean parameter `S` makes it ignore all intersections in the diagonal
(i.e. when intersecting a struct with itself)."""
struct BoxIntersections{S,B1,B2}
	left::B1
	right::B2
	stack::Vector{NTuple{2,Int}}
end
Base.IteratorSize(::Type{<:BoxIntersections}) = Base.SizeUnknown()
Base.eltype(::Type{<:BoxIntersections{S,B1,B2}}) where{S,B1,B2} =
	Tuple{indextype(B1),indextype(B2)}

@inline intersections(t::BoxTree; stack = NTuple{2,Int}[]) =
	BoxIntersections{true,typeof(t),typeof(t)}(t, t, stack)
@inline intersections(t1::BoxTree, t2::BoxTree; stack = NTuple{2,Int}[]) =
	BoxIntersections{false,typeof(t1),typeof(t2)}(t1, t2, stack)

Base.@propagate_inbounds intersects(pairs::BoxIntersections, i, j) =
	intersects(pairs.left.box[i], pairs.right.box[j])
Base.@propagate_inbounds check!(pairs::BoxIntersections, i, j) =
	intersects(pairs, i, j) && push!(pairs.stack, (i, j))
function Base.iterate(inter::BoxIntersections{S}) where{S}
	empty!(inter.stack)
	if !S && (nleaves(inter.left) > 0) && (nleaves(inter.right) > 0)
		@inbounds check!(inter, 1, 1)
	end
	return iterate(inter, 1)
end
function Base.iterate(inter::BoxIntersections{S}, root) where{S}
	# if self-intersection: search for two intersecting leaves with last
	# common ancestor `root`; one must be left, the other right.
	# This forces `root ∈ 1:n-1`.
	# if not self-intersection: `root` is ignored.
	m, n = nleaves(inter.left), nleaves(inter.right)
	while true
		if !isempty(inter.stack)
			i, j = pop!(inter.stack)
		elseif S && root < m
			i, j = 2root, 2root+1
			root+= 1
			@inbounds intersects(inter, i, j) || continue
		else
			# empty stack:
			# if this is a self-intersection, *or* if we visited all n-1 inner
			# nodes, then we are finished.
			return nothing
		end
		while true
			if i < m
				if j < n
					# check the descendent inter, if possible
					@inbounds check!(inter, 2i+1, 2j)
					@inbounds check!(inter, 2i, 2j+1)
					@inbounds check!(inter, 2i+1, 2j+1)
					i, j = 2i, 2j
				else
					@inbounds check!(inter, 2i+1, j)
					i = 2i
				end
			elseif j < n
				@inbounds check!(inter, i, 2j+1)
				j = 2j
			else
				u, v = to_leaf(inter.left, i),to_leaf(inter.right, j)
				return (S ? minmax(u, v) : (u, v)), root
			end
			@inbounds intersects(inter, i, j) || break
		end
	end
end

"""    SpatialSorting.search(tree, box)
Iterator over all indices of leaves which intersect the given box."""
function search(tree::BoxTree, box; stack = NTuple{2,Int}[])
	bonsai = BoxTree(SVector{1}(true), SVector{1}(box))
	# don't use broadcasting `first.(...)`, which would allocate:
	Iterators.map(first, intersections(tree, bonsai; stack))
end

"""    search!(found, tree, box, stack = Int[])

Collect the result of `search` in a reusable vector of leaf indices.
Use a separate temporary `stack` for node numbers."""
function search!(found, tree::BoxTree, box, stack = Int[])
	# FIXME: turn this into an iterator.
	found === stack && throw(ArgumentError("search buffers must differ"))
	empty!(found)
	empty!(stack)
	n = nleaves(tree)
	iszero(n) && return found
	i = 1
	@inbounds while true
		if intersects(tree.box[i], box)
			if i ≥ n
				push!(found, to_leaf(tree, i))
			else
				push!(stack, 2i+1)
				i = 2i
				continue
			end
		end
		isempty(stack) && break
		i = pop!(stack)
	end
	return found
end

"""    SpatialSorting.intersections([T = Int32,] boxes)
The set of all non-empty intersection of the boxes,
as an iterator over pairs of unordered indices.
Complexity is quasi-linear in the number of boxes,
but also depends on the number of intersecting pairs. """
@inline intersections(boxes; kw...) = intersections(Int32, boxes; kw...)
@inline intersections(J::Type{<:Integer}, boxes; stack=NTuple{2,Int}[], kw...)=
	intersections(tree(J, boxes; kw...); stack)

@inline intersections(boxes1, boxes2; kw...) =
	intersections(Int32, boxes1, boxes2; kw...)
@inline intersections(J::Type{<:Integer}, boxes1, boxes2;
		stack=NTuple{2,Int}[], pos1 = center, pos2 = center)=
	intersections(tree(J, boxes1; position = pos1),
		tree(J, boxes2; position = pos2); stack)

@inline pointtree(J::Type{<:Integer}, points, ε=zero(eltype(eltype(points))))=
	tree(J, (let q = typeof(ε).(p); Box(q, q .+ ε) end for p in points);
		position = min)
"""   SpatialSorting.duplicates(points, ε)
The pairs of indices (i,j) such that ‖p[i]-p[j]‖∞ ≤ ε.
"""
duplicates(points, ε = false) = duplicates(Int32, points, ε)
function duplicates(::Type{J}, points, ε = false) where{J<:Integer}
	ε = verify(istolerance, ε)
	T = promote_type(eltype(eltype(points)), eltype(ε))
	return intersections(pointtree(J, points, T(ε)))
end

"""    SpatialSorting.inclusions(points, boxes, ε)
Indices (i, j) such that `point[i] ∈ box[j]`.
"""
inclusions(points, boxes, ε = false) = inclusions(Int32, points, boxes, ε)
function inclusions(::Type{J}, points, boxes, ε) where{J<:Integer}
	ε = verify(istolerance, ε)
	T = promote_type(eltype(eltype(eltype(boxes))),
		eltype(eltype(points)), typeof(ε))
	εT = T(ε)
	tree1 = pointtree(J, points, εT)
	tree2 = tree(J, (Box(T.(b.min), T.(b.max) .+ εT) for b in boxes))
	return intersections(tree1, tree2)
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
