"""
	Predicates

Describe a Boolean operation by what it does at one point. Each operand
supplies one bit saying whether the point is inside. A union accepts any
true bit. A difference accepts points inside the stock and outside the cutter.

- `any`, `all` and `exclusion` express union, intersection and difference.
- An `AbstractPredicate` declares the number of inputs it expects.
- `TruthTable` stores the answer for every pattern of input bits.
- `compose` expresses a nested operation in terms of its leaves.
- `can_prune` checks whether crossing a boundary leaves the answer the same
  for every common choice of the unknown bits.
"""
module Predicates

export AbstractPredicate, arity, TruthTable, compose, compose_predicate,
	can_prune, exclusion

"""
	Predicates.AbstractPredicate

A Boolean rule with a fixed number of operands. For a point whose
memberships are `bits`, `p(bits)::Bool` says whether the result contains
that point. For example, a two-input exclusive-or reads
`bits[1] ⊻ bits[2]`.

A subtype supplies a pure call on a read-only `AbstractVector{Bool}`
and its operand count through `Predicates.arity(p)`. The default reads
the `arity` field. Boolean construction and composition check this count.
`TruthTable`, `OpaquePredicate` and `ComposedPredicate` use this interface.
`boolean` and `compose` also accept ordinary callables such as `any`.
"""
abstract type AbstractPredicate end

"""Return the number of ordered membership bits the predicate expects."""
arity(p::AbstractPredicate) = p.arity

@inline require_arity(expected, n) = expected == n ||
	throw(ArgumentError("predicate expects $expected operands, got $n"))
check_arity(p, n) = nothing
check_arity(p::AbstractPredicate, n) = require_arity(arity(p), n)

# Packed truth tables ««1
const MAX_TABLE_INPUTS = 8

"""
	TableInputs(row, arity)

Read the `arity` input bits that identify one truth-table row. Input 1 is
the least significant bit. With three operands, row 5 (binary 101) reads
as `[true, false, true]`.
"""
struct TableInputs <: AbstractVector{Bool}
	row::Int
	arity::Int
end
Base.size(x::TableInputs) = (x.arity,)
Base.IndexStyle(::Type{TableInputs}) = IndexLinear()
@inline function Base.getindex(x::TableInputs, i::Int)
	@boundscheck checkbounds(x, i)
	return isodd(x.row>>(i-1))
end

# Pack consecutive entries starting at a zero-based offset into one word.
function packword(values, offset, count)
	word = zero(UInt64)
	for i in 0:count-1
		word |= UInt64(values[firstindex(values)+offset+i]) << i
	end
	return word
end

"""
	TruthTable(values::AbstractVector{Bool})
	TruthTable(f, n)

A predicate on n memberships, given its 2^n outputs. Operand 1 is the low
bit, so the first four entries correspond to neither, A only, B only, both.
The table owns its packed bits. Up to six inputs fit in one UInt64, seven
in two words and eight in four. Larger explicit tables use an immutable buffer.
The second form calls a pure function once per row in increasing mask order,
giving it a read-only vector of n memberships. Both constructors return a table.
"""
struct TruthTable{T} <: AbstractPredicate
	arity::Int
	bits::T
	function TruthTable(values::AbstractVector{Bool})
		len = length(values)
		ispow2(len) || throw(ArgumentError("a truth table needs a power of two entries"))
		n = trailing_zeros(len)
		if n ≤ 6
			return new{UInt64}(n, packword(values, 0, len))
		elseif n ≤ MAX_TABLE_INPUTS
			words = ntuple(j->packword(values, 64*(j-1), 64), len>>6)
			return new{typeof(words)}(n, words)
		end
		bytes = zeros(UInt8, len>>3)
		for (j, b) in enumerate(values)
			i = j-1
			bytes[1+(i>>3)] |= UInt8(b) << (i&7)
		end
		# An immutable byte buffer, accessed only through codeunit.
		return new{String}(n, String(bytes))
	end
end

function TruthTable(f, n::Int)
	0 ≤ n < 8sizeof(Int)-1 || throw(ArgumentError("the truth table size must fit in Int"))
	check_arity(f, n)
	return TruthTable([f(TableInputs(row, n))::Bool for row in 0:(1<<n)-1])
end

@inline tablebit(p::TruthTable{UInt64}, i) = isodd(p.bits>>i)
@inline tablebit(p::TruthTable{<:Tuple}, i) = isodd(p.bits[1+(i>>6)]>>(i&63))
@inline tablebit(p::TruthTable{String}, i) =
	isodd(codeunit(p.bits, 1+(i>>3))>>(i&7))

@inline function (p::TruthTable)(bits)
	check_arity(p, length(bits))
	row = 0
	for (j, b) in enumerate(bits)
		row |= Int(b::Bool) << (j-1)
	end
	return tablebit(p, row)
end

function canonical_table(p::TruthTable{UInt64})
	n = p.arity
	n < 2 && return p
	last = UInt64(1) << ((1<<n)-1)
	p.bits == last && return all
	p.bits == ((last | (last-1)) & ~UInt64(1)) && return any
	p.bits == 2 && return exclusion
	return p
end
# The first six input bits address rows inside a word. Higher input bits
# select the word. For the byte buffer the corresponding split is at three.
chunks(p::TruthTable{UInt64}) = (p.bits,)
chunks(p::TruthTable{<:Tuple}) = p.bits
chunks(p::TruthTable{String}) = codeunits(p.bits)
function canonical_table(p::TruthTable)
	words = chunks(p)
	full = typemax(eltype(words))
	if first(words) == 2 && all(iszero, Iterators.drop(words, 1))
		return exclusion
	elseif first(words) == full-1 && all(i->words[i]==full, 2:length(words))
		return any
	elseif last(words) == (full>>1)+1 && all(i->iszero(words[i]), 1:length(words)-1)
		return all
	end
	return p
end

# Bit r of INPUT_ROW_MASKS[k] is set when input k is true on row r.
# For k = 1 these are rows 1, 3, 5, … (the rows are numbered from zero).
const INPUT_ROW_MASKS = (
	0xaaaaaaaaaaaaaaaa, 0xcccccccccccccccc, 0xf0f0f0f0f0f0f0f0,
	0xff00ff00ff00ff00, 0xffff0000ffff0000, 0xffffffff00000000)

# Compare rows for each common completion of the unknown bits. Normalize
# the known low bits by shifts inside a word. The upper known bits choose
# which two words to compare, leaving the upper unknown bits identical.
function prune_words(words, before, after)
	a = b = known = 0
	rows = typemax(UInt64)
	for k in eachindex(before)
		before[k] === nothing && continue
		known |= 1<<(k-1)
		a |= Int(before[k])<<(k-1)
		b |= Int(after[k])<<(k-1)
		k ≤ 6 && (rows &= ~INPUT_ROW_MASKS[k])
	end
	for w in 0:length(words)-1
		iszero(w & (known>>6)) || continue
		left = words[1+(w | (a>>6))] >> (a&63)
		right = words[1+(w | (b>>6))] >> (b&63)
		iszero((left ⊻ right) & rows) || return false
	end
	return true
end

# Compare pairs of rows that differ only at input i, either in the same
# storage chunk or at corresponding positions in different chunks.
function table_depends(p::TruthTable, i)
	words = chunks(p)
	step = 1<<(i-1)
	width = 8sizeof(eltype(words))
	if step < width
		mask = ~INPUT_ROW_MASKS[i] % eltype(words)
		return any(w->!iszero((w ⊻ (w>>step)) & mask), words)
	end
	stride = step ÷ width
	for j in 1:2stride:length(words), k in j:j+stride-1
		words[k] != words[k+stride] && return true
	end
	return false
end


@inline not_bit(x) = !only(x)
"""
	exclusion(bits) -> Bool

Membership in the first operand minus the union of all later operands.
For a nonempty tuple or vector of Boolean memberships, the rule is

	exclusion(x) = x[1] && !any(x[2:end])

For example, `exclusion((true, false, false))` keeps the point, while
`exclusion((true, false, true))` removes it. With one operand it returns
that operand’s bit. An empty input raises `ArgumentError`.
"""
@inline function exclusion(bits)
	check_arity(exclusion, length(bits))
	return first(bits) && !any(i -> bits[i], 2:length(bits))
end
check_arity(::typeof(exclusion), n) = n > 0 ||
	throw(ArgumentError("exclusion needs a first operand"))

"""
	positive_binary(op,neg_a,neg_b)

Express union, intersection or difference on two possibly complemented
inputs as an operation on the positive inputs. Return (operation, swap,
negate_result). For opposite signs, order a difference minuend first.
Geometry uses this order to preserve material ownership at coincident faces.
"""
function positive_binary(op, neg_a, neg_b)
	if op === exclusion
		op = all
		neg_b = !neg_b
	end
	if neg_a == neg_b
		dual = op === any ? all : any
		return (neg_a ? dual : op), false, neg_a
	end
	negative = op === any
	return exclusion, xor(neg_a, negative), negative
end

# Read-only Boolean inputs ««1
"""
	IndexedBits(bits, indices)
	IndexedBits(bits)

Give a predicate read-only access to its operands' membership bits at one
point. The local input at position `i` is `bits[indices[i]]`. For example,
with leaves `(A, B, C)`, the difference `C ∖ B` reads inputs `(3, 2)`.

	x = IndexedBits((false, false, true), (3, 2))
	exclusion(x)  # true because the point is inside C and outside B

The one-argument form keeps the original order. It gives a user predicate
an `AbstractVector{Bool}` even when the bits come from a tuple or a
completed partial assignment. Both forms read the bits without copying them.
"""
struct IndexedBits{B, I} <: AbstractVector{Bool}
	bits::B
	indices::I
end
IndexedBits(bits) = IndexedBits(bits, Base.OneTo(length(bits)))
IndexedBits(bits::IndexedBits) = bits
Base.size(v::IndexedBits) = (length(v.indices),)
Base.IndexStyle(::Type{<:IndexedBits}) = IndexLinear()
@inline Base.getindex(v::IndexedBits, i::Int) = v.bits[v.indices[i]]::Bool

"""
	OpaquePredicate(predicate, arity)

Call a user's Boolean rule directly on a read-only vector of `arity`
memberships. This is how a wide rule such as `x -> count(x) == 3` can
run without first enumerating its truth table.
"""
struct OpaquePredicate{P} <: AbstractPredicate
	predicate::P
	arity::Int
end
@inline function (p::OpaquePredicate)(bits)
	check_arity(p, length(bits))
	return p.predicate(IndexedBits(bits))::Bool
end

"""
	ComposedPredicate(predicate, selectors, arity)

Evaluate a nested Boolean rule from the memberships of `arity` leaves.
Each selector supplies one input to `predicate`, in order. It can read
a leaf or evaluate a child on selected leaves. Several children may
read the same leaf. See `Predicates.compose` for the substitution rule.
"""
struct ComposedPredicate{P, S} <: AbstractPredicate
	predicate::P
	selectors::S
	arity::Int
end
# Erase the concrete type at a nested operation so the compiler sees the
# local operation's types independently of its depth in the expression.
struct NestedPredicate
	child::ComposedPredicate
end
"""
	ChildBits(bits, selectors)

The inputs of a composed predicate. Reading input `i` evaluates
`selectors[i]` on the leaf memberships in `bits`. For `(A ∖ B) ∪ C`,
the union reads the result of the difference followed by the bit for C.
"""
struct ChildBits{B, S} <: AbstractVector{Bool}
	bits::B
	selectors::S
end
Base.size(v::ChildBits) = (length(v.selectors),)
Base.IndexStyle(::Type{<:ChildBits}) = IndexLinear()
@inline evaluate_child(p::ComposedPredicate, bits) =
	p.predicate(ChildBits(bits, p.selectors))::Bool
@inline select_bit(bits, i::Integer) = bits[i]::Bool
@inline select_bit(bits, s::Tuple) = s[1](IndexedBits(bits, s[2]))::Bool
@inline select_bit(bits, s::NestedPredicate) =
	evaluate_child(s.child, bits)::Bool
@inline Base.getindex(v::ChildBits, i::Int) =
	select_bit(v.bits, v.selectors[i])
@inline function (p::ComposedPredicate)(bits)
	check_arity(p, length(bits))
	return evaluate_child(p, bits)
end

# Preparing predicates ««1
"""
	predicate_for(p,n)

Prepare a pure predicate on n ordered Bool inputs. Common set operations
retain their specialized functions. A user callable accepts a read-only
AbstractVector{Bool}. Up to six inputs are tabulated once at construction.
"""
function predicate_for(p, n::Int)
	n ≥ 0 || throw(ArgumentError("negative operand count"))
	check_arity(p, n)
	p isa TruthTable && return canonical_table(p)
	(p === any || p === all || p === exclusion ||
		p isa Union{OpaquePredicate, ComposedPredicate}) && return p
	n > 6 && return OpaquePredicate(p, n)
	return canonical_table(TruthTable(p, n))
end

function composed(p, selectors, n)
	# Keep selector types available for dispatch without specializing the
	# evaluation loop on the length of a many-way operation.
	S = Union{unique(typeof.(selectors))...}
	return ComposedPredicate(p, Vector{S}(selectors), n)
end

remap_selector(i::Integer, ids, n) = ids[i]
remap_selector(s::Tuple, ids, n) = (s[1], ids[s[2]])
remap_selector(s::NestedPredicate, ids, n) =
	NestedPredicate(remap_leaves(s.child, ids, n))

# Place nested operations in the outer operand coordinates once. A shared
# prefix (the usual case when appending a leaf) already has the right indices.
function remap_leaves(p::ComposedPredicate, ids, n)
	all(i->ids[i]==i, eachindex(ids)) && return p
	selectors = [remap_selector(s, ids, n) for s in p.selectors]
	return composed(p.predicate, selectors, n)
end
function prepare_selector(i::Integer, n)
	1 ≤ i ≤ n || throw(ArgumentError("operand index $i outside 1:$n"))
	return Int32(i)
end
function prepare_selector((p, indices)::Tuple, n)
	ids = [prepare_selector(i, n) for i in indices]
	p = predicate_for(p, length(ids))
	p isa ComposedPredicate && return NestedPredicate(remap_leaves(p, ids, n))
	return (p, ids)
end

"""
	Predicates.compose(p, specs, n::Int)

Substitute a child rule into each input of the top-level predicate `p`.
The return value is a predicate `f` on the membership bits of `n` leaves.
With `m = length(specs)`, its defining equation is

	f(x) = p([s₁(x), …, sₘ(x)])       # x has n Boolean entries

- `p` is a pure callable from a read-only `AbstractVector{Bool}` of length
  `m` to `Bool`. Examples include `any`, `all` and a callable `TruthTable`.
- `specs` is an ordered tuple or vector with one entry per input of `p`.
  An integer `i` defines `s(x) = x[i]`. A tuple `(q, ids)` defines
  `s(x) = q([x[i] for i in ids])`. The child `q` is a predicate on
  `length(ids)` bits. Its indices can be a tuple, vector or range.
- `n` is the nonnegative number of leaf inputs. Indices are one-based
  and must lie in `1:n`. Order and repetitions matter. Children may share
  leaves and some leaves may be unused.

For example, `Predicates.compose(all, ((any, (1, 2)), 3), 3)` gives
`f(x) = (x[1] || x[2]) && x[3]`. The lists in the equation specify the
values passed to the predicates. Evaluation can use views or a truth table.
The result owns its index lists and can itself serve as a child predicate.
Matching unions or intersections covering all leaves simplify to `any`
or `all`. Mixed compositions on at most eight leaves can be tabulated.
"""
function compose(p, specs, n::Int)
	n ≥ 0 || throw(ArgumentError("negative operand count"))
	n ≤ typemax(Int32) || throw(OverflowError("too many CSG leaves"))
	p = predicate_for(p, length(specs))
	if length(specs) == n && all(i -> specs[i] isa Integer &&
			specs[i] == i, 1:n)
		return p
	end
	selectors = [prepare_selector(s, n) for s in specs]
	if (p === any || p === all) &&
			all(s -> s isa Integer || (s isa Tuple && s[1] === p), selectors)
		covered = falses(n)
		for s in selectors
			if s isa Integer
				covered[s] = true
			else
				for i in s[2]
					covered[i] = true
				end
			end
		end
		all(covered) && return p
	end
	combined = composed(p, selectors, n)
	n > MAX_TABLE_INPUTS && return combined
	return canonical_table(TruthTable(combined, n))
end

# The former public name refers to the same generic function.
const compose_predicate = compose

# Partial assignments ««1
# To see what changed between two solids, use
#     intersect(highlight(:red, old), highlight(:green, new))
# The viewer subtracts the common part from each highlight. This shows
# old \ new in red and new \ old in green. XOR alone loses the distinction
# between removed and added material. Each predicate still returns one Bool.
#
# If we ever need both pieces of a cut (A \ B and A ∩ B), their predicates
# could share one refinement and the same membership queries. Prune a patch
# only when every result is unchanged across it for all common completions.
# For up to eight outputs, pack the resolved results in one UInt8 per side.
# before & ~after selects the outputs that keep the patch's orientation,
# after & ~before those that reverse it.

function prune_changed(p, before, after, complete)
	complete || return false
	return (p(IndexedBits(before))::Bool) == (p(IndexedBits(after))::Bool)
end
function prune_changed(p::OpaquePredicate, before, after, complete)
	complete && return prune_changed(p.predicate, before, after, true)
	return can_prune(p.predicate, before, after)::Bool
end
prune_changed(::typeof(any), a, b, complete) =
	any(x->x===true, a) == any(x->x===true, b)
prune_changed(::typeof(all), a, b, complete) =
	any(x->x===false, a) == any(x->x===false, b)

prune_changed(p::TruthTable{UInt64}, a, b, complete) =
	prune_words(chunks(p), a, b)
prune_changed(p::TruthTable{<:Tuple}, a, b, complete) =
	prune_words(chunks(p), a, b)
# Unknown positions agree on the two sides. A completion can satisfy
# exclusion exactly when no known bit contradicts its single true row.
possible_exclusion(a) =
	first(a) !== false && !any(i -> a[i] === true, 2:length(a))
prune_changed(::typeof(exclusion), a, b, complete) =
	possible_exclusion(a) == possible_exclusion(b)

"""
	can_prune(p,before,after)

Prove that p is equal on both sides for every common completion. The two
vectors or tuples hold Bool memberships, with nothing at precisely the same
unknown positions. Return false when the available information is insufficient.

A wide callable may specialize `can_prune(p::MyRule,before,after)::Bool`.
The renderer passes its original rule and two validated, partial assignments
to this method. Treat both assignments as read-only. The default waits for
complete memberships when a changed assignment still has unknowns.
"""
function can_prune(p, before, after)
	n = length(before)
	require_arity(n, length(after))
	check_arity(p, n)
	complete = identical = true
	for (a, b) in zip(before, after)
		if a === nothing && b === nothing
			complete = false
		elseif !(a isa Bool && b isa Bool)
			throw(ArgumentError("partial assignments need matching unknown positions and Bool entries"))
		end
		identical &= a === b
	end
	return identical || prune_changed(p, before, after, complete)
end

"""
	depends_on(p,i,n)

Return false only when an operand can be removed without changing the
predicate on any assignment. An explicit table answers exactly.
"""
function depends_on(p, i, n)
	1 ≤ i ≤ n || throw(ArgumentError("operand index $i outside 1:$n"))
	check_arity(p, n)
	return table_depends(p, i)
end
table_depends(p, i) = true

"""
	restrict_support(p,n)

Prepare p and return its predicate and ordered indices of relevant operands.
The smaller predicate reads just those inputs, with all omitted inputs fixed
to false. A constant table has zero inputs. Opaque rules keep all operands.
"""
function restrict_support(p, n)
	p = predicate_for(p, n)
	p isa TruthTable || return p, Base.OneTo(n)
	used = [i for i in 1:n if table_depends(p, i)]
	length(used) == n && return p, Base.OneTo(n)
	mask = 0
	for i in used
		mask |= 1<<(i-1)
	end
	values = falses(1<<length(used))
	row = 0
	for i in eachindex(values)
		values[i] = tablebit(p, row)
		# Advance in binary order on the kept bits alone.
		row = (row-mask) & mask
	end
	return canonical_table(TruthTable(values)), used
end

# Evaluation with binary set operations ««1
"""
Evaluate a flat bounded predicate using an external backend that only exposes
binary union (0), intersection (1) and difference (2). Each input has already
been meshed once. For mixed predicates retain only occupied membership cells:
a cell is split by the next operand, and the previously uncovered part of that
operand starts a new cell. This fallback never enumerates the full truth table.
"""
function binary_boolean(op, is_empty, p, inputs, empty_region)
	isempty(inputs) && return empty_region
	p === any && return reduce((a, b)->op(0, a, b), inputs)
	p === all && return reduce((a, b)->op(1, a, b), inputs)
	p === exclusion && return foldl((a, b) -> op(2, a, b), inputs)
	cells = Tuple{BitVector, eltype(inputs)}[]
	for (i, input) in pairs(inputs)
		is_empty(input) && continue
		next = empty(cells)
		uncovered = input
		for (bits, region) in cells
			both = op(1, region, input)
			if is_empty(both)
				push!(next, (bits, region))
				continue
			end
			rest = op(2, region, input)
			is_empty(rest) || push!(next, (bits, rest))
			member = copy(bits); member[i] = true
			push!(next, (member, both))
			is_empty(uncovered) || (uncovered = op(2, uncovered, region))
		end
		if !is_empty(uncovered)
			member = falses(length(inputs)); member[i] = true
			push!(next, (member, uncovered))
		end
		cells = next
	end
	result = empty_region
	for (bits, region) in cells
		p(bits) || continue
		result = is_empty(result) ? region : op(0, result, region)
	end
	return result
end

end # module
