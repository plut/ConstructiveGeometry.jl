# TODO: iterative recount!, split!, merge!. 
"""    ImplicitTreaps

Sorted sets, with variable comparator function.
The caller maintains the order.
"""
module ImplicitTreaps
using Accessors

struct TreapNode{T,J<:Integer,P<:Unsigned}
	value::T
	left::J
	right::J
	size::J # count of leaves below this node
	priority::P
end

@inline TreapNode{T,J,P}(value, priority::P) where{T,J<:Integer,P<:Unsigned} =
	TreapNode{T,J,P}(T(value), zero(J), zero(J), one(J), priority)
@inline TreapNode{T,J}(value, priority) where{T,J<:Integer} =
	TreapNode{T,J,typeof(priority)}(value, priority)

"""    ImplicitTreap{T,J,P,R}

Implicit treap storing values of type `T`, indexed by integers of type `J`,
with priority of type `P` and RNG of type `R`.

Supports:
 - indexing, edition: O(log n);
 - splicing r -> k items: O(log n + r + k log(k+1));
 - iteration: O(n).
"""
mutable struct ImplicitTreap{T,J<:Integer,P<:Unsigned,R<:AbstractRNG} <: AbstractVector{T}
	nodes::Vector{TreapNode{T,J,P}}
	free::Vector{J} # stack of recycled indices, available for reuse
	root::J
	rng::R
end
@inline indextype(::ImplicitTreap{T,J}) where{T,J} = J
@inline nodetype(t::ImplicitTreap) = eltype(t.nodes)
@inline ImplicitTreap{T,J}(; rng::AbstractRNG=Xoshiro(0)) where{T,J<:Integer} =
	ImplicitTreap{T,J,unsigned(J),typeof(rng)}(TreapNode{T,J,unsigned(J)}[],
		J[], zero(J), rng)
@inline ImplicitTreap{T}(; kw...) where{T} = ImplicitTreap{T,Int32}(; kw...)

@inline subtreesize(t::ImplicitTreap, i) =
	iszero(i) ? zero(indextype(t)) : @inbounds t.nodes[i].size
@inline Base.rand(t::ImplicitTreap{T,J,P}) where{T,J,P} = rand(t.rng, P)
Base.size(t::ImplicitTreap) = (Int(subtreesize(t, t.root)),)

"""    node_at(t, k)
Node index at rank `k`."""
function node_at(t::ImplicitTreap, k)
	@boundscheck checkbounds(t, k)
	rem = indextpe(t)(k)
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
	@inbounds t.nodes[node_at(t, i)].value
@inline function Base.setindex!(t::ImplicitTreap, i::Int, x)
	j = node_at(t, i)
	@inbounds begin
		n = t.nodes[j]
		@reset n.value = x
		t.nodes[j] = n
	end
	return x
end
@inline function Base.empty!(t::ImplicitTreap)
	empty!(t.nodes)
	empty!(t.free)
	t.root = zero(indextype(t))
	return t
end

@inline function recount!(t::ImplicitTreap, i)
	@inbounds begin
		n = t.nodes[i]
		# FIXME: recursion
		s = one(eltype(t.free)) + subtreesize(t, n.left) + subtreesize(t, n.right)
		# FIXME: eliminate one step?
		@reset n.size = s
		t.nodes[i] = n
	end
	return i # FIXME: s?
end

"""    split!(t, i, k)

Splits the subtree rooted at `i` into two subtrees, with the left one
having weight `k`."""
function split!(t::ImplicitTreap, i, k)
	iszero(i) && return (i, i)
	@inbounds begin
		n = t.nodes[i]
		lsize = subtreesize(t, n.left)
		if k ≤ lsize
			a, b = split!(t, n.left, k) # FIXME: recursion!
			@reset n.left = b; t.nodes[i] = n
			return (a, recount!(t, i))
		else
			a, b = split!(t, n.right, k - lsize - one(lsize)) # FIXME here also
			@reset n.right = a; t.nodes[i] = n
			return (recount!(t, i), b)
		end
	end
end

"Merge subtrees `a` and `b` (all items in `a` precede `b`),
preserving max-heap priority."
function merge!(t::ImplicitTreap, a, b)
  iszero(a) && return b
  iszero(b) && return a
  @inbounds begin
    na = t.nodes[a]
    nb = t.nodes[b]
    if na.priority > nb.priority || (na.priority == nb.priority && a > b)
			# FIXME: recursion!
      @reset na.right = merge!(t, na.right, b); t.nodes[a] = na
      return recount!(t, a)
    else
      @reset nb.left = merge!(t, a, nb.left); t.nodes[b] = nb
      return recount!(t, b)
    end
  end
end

"""    alloc_node!(t, v)

Creates a node; does not link it to the tree."""
function alloc_node!(t::ImplicitTreap, value)
	node = nodetype(t)(value, rand(t))
	if !isempty(t.free)
		i = pop!(t.free)
		@inbounds t.nodes[i] = node
	end
	# we will never ever have 2^31 nodes — this would melt the computer
	# @assert(length(t.nodes) < typemax(J))
	push!(t.nodes, node)
	return indextype(t)(length(t.nodes))
end

"""    free_subtree!(t, i)

Returns `i`, and all its descendents, to the `free` pool."""
function free_subtree!(t::ImplicitTreap, i)
	iszero(i) && return
	@inbounds begin
		sizehint!(t.free, length(t.free) + Int(t.nodes[i].size))
		push!(t.free, i)
		done = length(t.free) + 1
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

function append_sorted!(t::ImplicitTreap{T, J}, values, spine::Vector{J} = J[]) where {T, J}
	# entries of `values` are already sorted, so each newly inserted value
	# will go to the right of all previously inserted values.
	#
	# `spine` holds the right border of the current treap, sorted from root
	# to leaves (= decreasing priority). 
  empty!(spine)
  @inbounds for v in values
    new_i = alloc_node!(t, v)
    new_p = t.nodes[new_i].priority
    last_popped = zero(indextype(t))
		# since we insert in order, our new node will be insert along the
		# right boundary (`spine`) of the tree;
		# more precisely, its parent will be the lowest node with higher
		# priority, and its child will be the highest node with lower
		# priority.
		# note that the traversal is sequential, because `spine` is small: we
		# don't need dichotomy here.
    while !isempty(spine)
      parent_i = spine[end]
      parent_p = t.nodes[parent_i].priority
      (parent_p > new_p || (parent_p == new_p && parent_i > new_i)) && break
      child = recount!(t, pop!(spine))
    end
    if !iszero(child)
      n = t.nodes[new_i]
      @reset n.left = child
      t.nodes[new_i] = n
    end
    if !isempty(spine)
      parent_i = spine[end]
      parent_n = t.nodes[parent_i]
      @reset parent_n.right = new_i
      t.nodes[parent_i] = parent_n
    end
    push!(spine, new_i)
  end
  root = zero(indextype(t))
  while !isempty(spine)
    root = recount!(t, pop!(spine))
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

  fresh = append_sorted!(t, replacement)
  t.root = merge!(t, merge!(t, left, fresh), right)
  return t
end

function ImplicitTreap{T,J}(values; kw...) where{T,J}
	t = ImplicitTreap{T,J}(; kw...)
	t.root = append_sorted!(t, values)
	return t
end

Base.insert!(t::ImplicitTreap, i::Integer, v) = (splice!(t, i:(i - 1), (v,)); t)
Base.deleteat!(t::ImplicitTreap, i::Integer) = (splice!(t, i:i); t)
Base.deleteat!(t::ImplicitTreap, r::UnitRange{<:Integer}) = (splice!(t, r); t)
Base.push!(t::ImplicitTreap, v) = insert!(t, length(t) + 1, v)
Base.pop!(t::ImplicitTreap) = (v = t[end]; deleteat!(t, length(t)); v)
Base.pushfirst!(t::ImplicitTreap, v) = insert!(t, 1, v)
Base.popfirst!(t::ImplicitTreap) = (v = t[1]; deleteat!(t, 1); v)

"""    search_range(t::ImplicitTreap, cmp) -> UnitRange{Int}

Given a monotone test function `cmp` on the elements of `t`,
returns the continous range of indices on which `cmp` is zero.

If no element matches, returns an empty insertion range `pos:(pos - 1)` where
`pos` is the 1-based rank where matching elements would be inserted.

FIXME: is this searchsorted?
"""
function search_range(t::ImplicitTreap, cmp)
  # Lower bound: first index where cmp(t[idx]) ≥ 0
  lo = 1
  i = t.root
  @inbounds while !iszero(i)
    n = t.nodes[i]
    lsize = Int(subtreesize(t, n.left))
    if cmp(n.value) < 0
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
    lsize = Int(subtreesize(t, n.left))
    if cmp(n.value) ≤ 0
      hi += lsize + 1
      i = n.right
    else
      i = n.left
    end
  end

  return lo:hi
end

end # module ImplicitTreaps
