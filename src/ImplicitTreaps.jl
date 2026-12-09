"""    ImplicitTreaps

"""
module ImplicitTreaps
using Random
using Accessors

export ImplicitTreap

struct TreapNode{J<:Integer,P<:Unsigned}
	left::J
	right::J
	size::J # size of subtree below this node, including self
	priority::P
end

@inline TreapNode{J,P}(priority::P) where{J<:Integer,P<:Unsigned} =
	TreapNode{J,P}(zero(J), zero(J), one(J), priority)
@inline TreapNode{J}(priority) where{J<:Integer} =
	TreapNode{J,typeof(priority)}(priority)

"""    ImplicitTreap{T,J,P,R}

Implicit treap storing values of type `T`, indexed by integers of type `J`,
with priority of type `P` and RNG of type `R`.

ImplicitTreaps, or randomized binary search trees, are self-balancing
binary search trees, supporting the following operations:

| operation | meaning | complexity |
| --- | --- | --- |
| `getindex`, `setindex!` | (vector operations) | `O(log n)` |
| `for v in tree` | (iteration) | `O(n)` |
| `insert!(tree, i, value)` | inserts one value | `O(log n)` |
| `deleteat!(tree, i)` | deletes one value | `O(log n)` |
| `deleteat!(tree, range)` | deletes one consecutive range | `O(r+log n)`|
| `searchrange(tree, cmp)` | comparator-based search | `O(log n)` |
| `splice!(tree, range, repl)` | replaces with subtree | `O(r+s+log n)`|

"""
mutable struct ImplicitTreap{T,J<:Integer,P<:Unsigned,R<:AbstractRNG} <: AbstractVector{T}
	values::Vector{T}
	nodes::Vector{TreapNode{J,P}}
	free::Vector{J} # stack of recycled indices, available for reuse
	root::J
	rng::R
	stack::Vector{J} # used for tree-traversal algorithms, not long-term
end
@inline indextype(::ImplicitTreap{T,J}) where{T,J} = J
@inline nodetype(t::ImplicitTreap) = eltype(t.nodes)
@inline ImplicitTreap{T,J}(; rng::AbstractRNG=Xoshiro(0)) where{T,J<:Integer}=
	ImplicitTreap{T,J,unsigned(J),typeof(rng)}(T[],
		TreapNode{J,unsigned(J)}[], J[], zero(J), rng, sizehint!(J[], 64))
@inline ImplicitTreap{T}(; kw...) where{T} = ImplicitTreap{T,Int32}(; kw...)

@inline ImplicitTreap{T}(values; kw...) where{T} =
	ImplicitTreap{T,Int32}(values; kw...)
@inline ImplicitTreap(values; kw...) =
	ImplicitTreap{eltype(values)}(values; kw...)

@inline subtreesize(t::ImplicitTreap, i) =
	iszero(i) ? zero(indextype(t)) : @inbounds t.nodes[i].size
@inline Base.rand(t::ImplicitTreap{T,J,P}) where{T,J,P} = rand(t.rng, P)
Base.size(t::ImplicitTreap) = (Int(subtreesize(t, t.root)),)
Base.IndexStyle(::Type{<:ImplicitTreap}) = IndexLinear()

"""    node_at(t, k)
Node index at rank `k`."""
function node_at(t::ImplicitTreap, k)
	@boundscheck checkbounds(t, k)
	rem = indextype(t)(k)
	i = t.root
	@inbounds while !iszero(i)
		n = t.nodes[i]
		left_end = subtreesize(t, n.left) + one(indextype(t))
		if rem == left_end
			return i
		elseif rem < left_end
			i = n.left
		else
			rem-= left_end
			i = n.right
		end
	end
	throw(BoundsError(t, k))
end

@inline Base.getindex(t::ImplicitTreap, i::Int) =
	@inbounds t.values[node_at(t, i)]
@inline function Base.setindex!(t::ImplicitTreap, x, i::Int)
	j = node_at(t, i)
	@inbounds t.values[j] = eltype(t)(x)
	return x
end

function Base.iterate(t::ImplicitTreap)
	empty!(t.stack)
	i = t.root
	@inbounds while !iszero(i)
		push!(t.stack, i)
		i = t.nodes[i].left
	end
	return iterate(t, nothing)
end
function Base.iterate(t::ImplicitTreap, ::Nothing)
	isempty(t.stack) && return nothing
	@inbounds begin
		i = pop!(t.stack)
		n = t.nodes[i]
		r = n.right
		while !iszero(r)
			push!(t.stack, r)
			r = t.nodes[r].left
		end
		return (t.values[i], nothing)
	end
end
@inline function Base.empty!(t::ImplicitTreap)
	empty!(t.nodes)
	empty!(t.free)
	empty!(t.stack)
	empty!(t.values)
	t.root = zero(indextype(t))
	return t
end

@inline function recount!(t::ImplicitTreap, i)
	J = indextype(t)
	@inbounds begin
		n = t.nodes[i]
		w = one(J) + subtreesize(t, n.left) + subtreesize(t, n.right)
		@inbounds (n = t.nodes[i]; @reset n.size = w; t.nodes[i] = n)
#  		t.nodes[i] = @set n.size = w
	end
	return J(i)
end

"Sets i.left = child, returns i."
@inline function setleft!(t::ImplicitTreap, i, child)
#  	@inbounds t.nodes[i] = @set t.nodes[i].left = child
	@inbounds (n = t.nodes[i]; @reset n.left = child; t.nodes[i] = n)
	return recount!(t, i)
end
"Sets i.right = child, returns i."
@inline function setright!(t::ImplicitTreap, i, child)
#  	@inbounds t.nodes[i] = @set t.nodes[i].right = child
	@inbounds (n = t.nodes[i]; @reset n.right = child; t.nodes[i] = n)
	return recount!(t, i)
end

"""    alloc_node!(t, v)

Creates a node; does not link it to the tree."""
function alloc_node!(t::ImplicitTreap, value)
	node = nodetype(t)(rand(t))
	if !isempty(t.free)
		i = pop!(t.free)
		@inbounds t.nodes[i] = node
		@inbounds t.values[i] = value
		return i
	end
	# we will never ever have 2^31 nodes — this would melt the computer
	# @assert(length(t.nodes) < typemax(J))
	push!(t.nodes, node)
	push!(t.values, value)
	return indextype(t)(length(t.nodes))
end

"""    free_subtree!(t, i)

Returns `i`, and all its descendents, to the `free` pool."""
function free_subtree!(t::ImplicitTreap, i)
	iszero(i) && return
	@inbounds begin
		sizehint!(t.free, length(t.free) + Int(t.nodes[i].size))
		push!(t.free, i)
		done = length(t.free)
		# we use `free` itself as a stack to mark the nodes to be freed;
		# nodes up to `done` have been treated:
		while done ≤ length(t.free)
			n = t.nodes[t.free[done]]
			!iszero(n.left) && push!(t.free, n.left)
			!iszero(n.right) && push!(t.free, n.right)
			done+= 1
		end
	end
end



"""    split!(t, i, k)

Splits the subtree rooted at `root` into two subtrees, with the left one
having weight `w`."""
function split!(t::ImplicitTreap, root, w)
	J = indextype(t)
	i = J(root)
	rem = J(w)
	empty!(t.stack)
	# Descend to the split point, i.e. the leaf having `rem` nodes to its left
	# We use the **sign** on the stack to mark the direction we went.
	@inbounds while !iszero(i)
		n = t.nodes[i]
		lsize = subtreesize(t, n.left)
		if rem ≤ lsize
			push!(t.stack, -i) # left: sign -1
			i = n.left
		else
			push!(t.stack, i)
			rem-= (lsize + one(J))
			i = n.right
		end
	end
	# Build both subtrees by reattaching the cut edges to the appropriate
	# subtree.
	a, b = zero(J), zero(J)
	@inbounds for step in Iterators.reverse(t.stack)
		if step < zero(J) # go left
			b = setleft!(t, -step, b)
		else
			a = setright!(t, step, a)
		end
	end
	return (a, b)
end

"Merge subtrees `left` and `right` (all items in `left` precede `right`),
preserving max-heap priority."
function merge!(t::ImplicitTreap, left, right)
	J = indextype(t)
	a, b = J(left), J(right)
	empty!(t.stack)
	@inbounds while !iszero(a) && !iszero(b)
		na, nb = t.nodes[a], t.nodes[b]
    if na.priority > nb.priority || (na.priority == nb.priority && a > b)
			push!(t.stack, a)
			a = na.right
		else
			push!(t.stack, -b)
			b = nb.left
		end
	end
	res = iszero(a) ? b : a
	@inbounds for step in Iterators.reverse(t.stack)
		if step < zero(J)
			res = setleft!(t, -step, res)
		else
			res = setright!(t, step, res)
		end
	end
	return res
end

"""    build_treap!(t, values)

Creates a new (unattached) treap from the (sorted) list of `values`,
and returns the new root."""
function build_treap!(t::ImplicitTreap, values)
	# entries of `values` are already sorted, so each newly inserted value
	# will go to the right of all previously inserted values.
	#
	# `stack` holds the right border of the current treap, sorted from root
	# to leaves (= decreasing priority). 
  empty!(t.stack)
  @inbounds for v in values
    new_i = alloc_node!(t, v)
    new_p = t.nodes[new_i].priority
    child = zero(indextype(t))
		# since we insert in order, our new node will be inserted along the
		# right boundary (`spine`) of the tree;
		# more precisely, its parent will be the lowest node with higher
		# priority, and its child will be the highest node with lower
		# priority.
		# note that the traversal is sequential, because `stack` is small: we
		# don't need dichotomy here.
    while !isempty(t.stack)
      parent_i = last(t.stack)
      parent_p = t.nodes[parent_i].priority
      (parent_p > new_p || (parent_p == new_p && parent_i > new_i)) && break
      child = recount!(t, pop!(t.stack))
    end
    if !iszero(child)
			setleft!(t, new_i, child)
    end
    if !isempty(t.stack)
			setright!(t, last(t.stack), new_i)
    end
    push!(t.stack, new_i)
  end
  root = zero(indextype(t))
	@inbounds for p in Iterators.reverse(t.stack)
		root = recount!(t, p)
	end
  return root
end

function Base.splice!(t::ImplicitTreap, r::UnitRange{<:Integer},
		replacement = ())
  lo, hi = Int(first(r)), Int(last(r))
  n = length(t)
  (1 ≤ lo ≤ n + 1 && lo - 1 ≤ hi ≤ n) || throw(BoundsError(t, r))

  left, rest = split!(t, t.root, indextype(t)(lo - 1))
  mid, right = split!(t, rest, indextype(t)(hi - lo + 1))
  free_subtree!(t, mid)

  fresh = build_treap!(t, replacement)
  t.root = merge!(t, merge!(t, left, fresh), right)
  return t
end

function ImplicitTreap{T,J}(values; kw...) where{T,J}
	t = ImplicitTreap{T,J}(; kw...)
	t.root = build_treap!(t, values)
	return t
end

Base.insert!(t::ImplicitTreap, i::Integer, v) = (splice!(t, i:(i - 1), (v,)); t)
Base.deleteat!(t::ImplicitTreap, i::Integer) = (splice!(t, i:i); t)
Base.deleteat!(t::ImplicitTreap, r::UnitRange{<:Integer}) = (splice!(t, r); t)
Base.push!(t::ImplicitTreap, v) = insert!(t, length(t) + 1, v)
Base.pop!(t::ImplicitTreap) = (v = t[end]; deleteat!(t, length(t)); v)
Base.pushfirst!(t::ImplicitTreap, v) = insert!(t, 1, v)
Base.popfirst!(t::ImplicitTreap) = (v = t[1]; deleteat!(t, 1); v)

"""    searchrange(t::ImplicitTreap, cmp) -> UnitRange{Int}

Given a monotone test function `cmp` on the elements of `t`,
returns the continous range of indices on which `cmp` is zero.

If no element matches, returns an empty insertion range `pos:(pos - 1)`,
where `pos` is the 1-based rank where matching elements would be inserted.
(This is the same return value as `Base.searchsorted`).
"""
function searchrange(t::ImplicitTreap, cmp)
  # Lower bound: first index where cmp(t[idx]) ≥ 0
  lo = 1
  i = t.root
  @inbounds while !iszero(i)
    n = t.nodes[i]
    if cmp(t.values[i]) < 0
			lsize = Int(subtreesize(t, n.left))
      lo += lsize + 1
      i = n.right
    else
      i = n.left
    end
  end

  # Upper bound: first index where cmp(t[idx]) > 0, minus 1
  hi = 0
  i = t.root
  @inbounds while !iszero(i)
    n = t.nodes[i]
    if cmp(t.values[i]) ≤ 0
			lsize = Int(subtreesize(t, n.left))
      hi += lsize + 1
      i = n.right
    else
      i = n.left
    end
  end

  return lo:hi
end

end # module ImplicitTreaps
