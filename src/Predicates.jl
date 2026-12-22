isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
isdefined(@__MODULE__, :NamedIndices) || include("NamedIndices.jl")
# FIXME: an older version of this file, with a different API,
# was in commit 4b2aac8.
# This version is better! align other files as needed.
"""    Predicates

Generic Boolean functions on several inputs;
used for simplifying boolean CSG operations."""
module Predicates
using StaticArrays

using ..BasicGeometry: _throw_argerror, _throw_dimmismatch, ArrayVec,
	uniquesort!
using ..NamedIndices: @NamedIndex
@NamedIndex Wire w
@NamedIndex GateId g
public Circuit, Transitions, compose, evaluate

# a trivial helper, mainly for readability
hasbit(word, position) = isodd(word >> (position - 1))
#««1 `StaticBitVector`
const WORD_BITS = 8 * sizeof(UInt)
const WORD_MASK = WORD_BITS - 1
const WORD_SHIFT = trailing_zeros(WORD_BITS)
"""    StaticBitVector{B,K}

An immutable, stack-allocated vector of `B` bits,
packed into `K = cld(B, 64)` words."""
struct StaticBitVector{B,K} <: StaticVector{B,Bool}
	words::NTuple{K,UInt}
	StaticBitVector{B,K}(words::NTuple{K,Unsigned}) where{B,K} =
		(@assert cld(B, WORD_BITS) == K; new{B,K}(NTuple{K,UInt}(words)))
end
StaticBitVector{B}(words::NTuple{K,Unsigned}) where{B,K} =
	StaticBitVector{B,K}(words)
StaticBitVector{B}(words::Unsigned...) where{B} = StaticBitVector{B}(words)

@inline function _from_bits(::Type{StaticBitVector{B}}, itr) where{B}
	words = ntuple(_ -> zero(UInt), Val(cld(B, WORD_BITS)))
	count = 0
	for (i, x) in enumerate(itr)
		count = i; count > B && break
		j = i - 1
		n = 1 + (j >> WORD_SHIFT)
		w = words[n] | (UInt(Bool(x)) << (j & WORD_MASK))
		words = Base.setindex(words, w, n)
	end
#  	@assert(count == B, "must take $B parameters")
	count ≠ B && _throw_argerror("must take ", B, " parameters, found ", count)
	return StaticBitVector{B}(words)
end
StaticBitVector{B}(itr) where {B} = _from_bits(StaticBitVector{B}, itr)
StaticBitVector{B}(a::AbstractArray) where {B} =
	_from_bits(StaticBitVector{B}, a)
StaticBitVector{B}(gen::Base.Generator) where {B} =
	_from_bits(StaticBitVector{B}, gen)
StaticBitVector{B}(t::Tuple) where {B} = _from_bits(StaticBitVector{B}, t)

@inline function Base.getindex(a::StaticBitVector, i::Int)
	@boundscheck checkbounds(a, i)
	j = i - 1
	w = @inbounds a.words[1 + (j >> WORD_SHIFT)]
	@inbounds return isodd(w >> (j & WORD_MASK))
end

#««2 `Transition` type
module Transitions
@enum Transition::UInt8 begin
	Zero = 0b00
	Fall = 0b01
	Rise = 0b10
	One  = 0b11
end
export Transition
Transition(b::Bool) = b ? One : Zero
Base.zero(::Type{Transition}) = Zero
Base.one(::Type{Transition}) = One

Base.:(&)(a::Transition, b::Transition) = Transition(UInt8(a) & UInt8(b))
Base.:(|)(a::Transition, b::Transition) = Transition(UInt8(a) | UInt8(b))
Base.:(⊻)(a::Transition, b::Transition) = Transition(UInt8(a) ⊻ UInt8(b))
Base.:(~)(a::Transition) = One ⊻ a
end
using .Transitions
#««2 Evaluation
function pack_bits(bits)
	row = 0
#  	count = 0
	# FIXME: we probably don't need to check for arity, but verify that!
	for (j, b) in enumerate(bits)
#  		count = j
		row|= Int(Bool(b)) << (j-1)
	end
#  	_check_arity(arity, count)
	return row
end

pack_bits(bits::StaticBitVector{B}) where{B} =
	(@assert(B ≤ WORD_BITS); return UInt(@inbounds bits.words[1]))
"""    bit_eval(t::StaticBitVector, inputs)

Evaluates the truth table, given an iterator of either `Bool` or `Transition`
inputs."""
@inline bit_eval(t::StaticBitVector, bits) = bit_eval(eltype(bits), t, bits)
@inline bit_eval(::Type{Bool}, t::StaticBitVector, bits) =
	t[1 + pack_bits(bits)]

@inline function bit_eval(::Type{Transition}, t::StaticBitVector, bits)
	row0 = row1 = 0
	for (j, b) in enumerate(bits)
		u = UInt8(b)
		row0|= Int(hasbit(u, 1)) << (j-1)
		row1|= Int(hasbit(u, 2)) << (j-1)
	end
	bit0 = UInt8(t[1 + row0])
	bit1 = (row0 == row1) ? bit0 : UInt8(t[1 + row1])
	return Transition(bit0 | (bit1 << 1))
end


#Short-circuiting Boolean evaluation
"""    foldl_until(init, op, itr; stop = nothing)
Folds `itr`'s values, using the `op` operator, lazily returning `stop` if found.
"""
@inline function foldl_until(init, op, itr; stop = nothing)
	acc = init
	for x in itr
		acc == stop && break
		acc = op(acc, x)
	end
	return acc
end

#««1 Boolean circuits
#««2 Design
# Representing arbitrary predicates is done via a circuit
# where the gates are `TruthTables`.
# The circuit is described in the following way:
#  - a list of gates, encoded homogeneously as truth tables;
#  - a list of numeric labels of wires, where wires 1:N are the inputs,
#    and wire N+i is the output of the i-th gate;
#  - a global list of gate inputs (all of them concatenated in
#    the same vector);
# Operations:
#  - during mesh evaluation: each patch is classified wrt all the *other*
#    inputs; its role in the output depends on the boolean derivative of
#    f at this value.
#  - TODO: handle the special case of coincident triangles!!
#  - predicate composition with deduplication
#  TODO: we need TruthTable to handle predicates with *up to N* values.
#««2 `Gate` type
module Ops
@enum Op::UInt8 begin
	And = 0x8 # 0b1000: x₁ ∧ x₂
	Or  = 0xe # 0b1110: x₁ ∨ x₂
	Xor = 0x6 # 0b0110: x₁ ⊕ x₂
	Inhibit = 0x2 # 0b0010: x₁ ∧ ¬x₂
end
end # module Ops
"""    Gate{B,K,V}

A single gate, encoded either in a `StaticBitVector{B,K}`,
or as an associative function."""
struct Gate{B,K,V<:AbstractVector{Wire{Int}}}
	assoc::Bool
	lut::StaticBitVector{B,K}
	inputs::V # length(inputs) is the arity
end
isassoc(gate::Gate) = gate.assoc
arity(gate::Gate) = length(gate.inputs)
"identity of the associative operator, if any."
assoc_op(gate) = Ops.Op(gate.lut.words[1])

@inline evaluate(gate::Gate, wires::AbstractVector{T}) where{T} =
	evaluate(T, gate, wires)
function evaluate(::Type{T}, gate::Gate, wires) where{T}
	inputs = (wires[i] for i in gate.inputs)
	!isassoc(gate) && return bit_eval(T, gate.lut, inputs)

	w = assoc_op(gate)
	w == Ops.And && return foldl_until(one(T), &, inputs; stop = zero(T))
	w == Ops.Or  && return foldl_until(zero(T), |, inputs; stop = one(T))
	w == Ops.Xor && return foldl_until(zero(T), ⊻, inputs; stop = nothing)
	# a\b\c = a&~b&~c = ~(~a|b|c)
	w == Ops.Inhibit && return ~foldl_until(~first(inputs), |,
		Iterators.drop(inputs, 1); stop = one(T))
	_throw_argerror("unknown boolean associative function: ", w)
end
"""    canonicalize(gate); canonicalize!(gate)

If the gate is associative, reorder its inputs in ascending order.
This simplifies identification of identical gates when composing."""
function canonicalize!(gate::Gate)
	if isassoc(gate)
		if assoc_op(gate) == Ops.Inhibit
			sort!(@view gate.inputs[2:end])
		else
			sort!(gate.inputs)
		end
	end
	return gate
end

@inline collect_inputs(gate::Gate) =
	Gate(gate.assoc, gate.lut, collect(gate.inputs))
@inline canonicalize(gate::Gate) = canonicalize!(collect_inputs(gate))

@inline rewire(gate::Gate, wire_map) =
	Gate(gate.assoc, gate.lut, @view wire_map[gate.inputs])

# Hashing
#
# Value-based equality and hashing, across various `AbstractVector{Int}` types:
# thus, `Gate{B,K,SubArray}` and `Gate{B,K,Vector{Int}}` can be used
# interchangeably in Dict lookups.
Base.:(==)(a::Gate, b::Gate) = (a.assoc == b.assoc) &&
	(a.lut == b.lut) && (a.inputs == b.inputs)

Base.hash(g::Gate, h::UInt) =
	hash(g.assoc, hash(g.inputs, hash(g.lut, h)))

# Another possible track (put until much later for now):
# The `inputs::V` type causes some headaches for hashing;
# we don't want to store mutable, allocated vectors as keys in a hash
# table, where they can later be modified through another mutable ref!
# Instead, we first hash gates to the `isbits` `GateKey` type,
# then use comparison to find the correct matching gate:


#««2 `Circuit` type
"""    Circuit

A representation of a predicate as a vector of gates,
with each gate having a maximum of 6 inputs.

`B` is always `1<<N`.
`K` is always `(1<<N) / WORD_BITS`.
"""
struct Circuit{N,B,K} <: AbstractVector{Gate{B,K,SubArray{Int,1,Vector{Int},Tuple{UnitRange{Int}},true}}}
	arity::Int
	assoc::BitVector
	# Representations of the gates
	lut::Vector{StaticBitVector{B,K}}
	# End of the `inputs` slice allocated to this gate:
	gate_offset::Vector{Int}
	# Maps symbolic wires to inputs of the circuit, or outputs of the gates
	inputs::Vector{Int}
	# Invariants:
	#  * ngates == length(lut) == length(assoc) == length(gate_offset)
	#  * if ngates > 0: last(gate_offset) == length(inputs)
	#  * maximum(inputs) ≤ arity + length(lut)
end
arity(net::Circuit) = net.arity
Base.size(net::Circuit) = (length(net.lut),)
nwires(net::Circuit) = arity(net) + length(net)

@inline _assoc_circuit(::Type{Circuit{N,B,K}}, marker, arity) where{N,B,K} =
	Circuit{N,B,K}(arity, trues(1),
		[StaticBitVector{B,K}(ntuple(_->UInt(marker), Val(K)))],
		Int[arity], collect(1:arity))

@inline _empty_circuit(::Circuit{N,B,K}, arity) where{N,B,K} =
	Circuit{N,B,K}(arity, trues(0), StaticBitVector{B,K}[], Int[], Int[])
@inline _wire_dict(::Circuit{N,B,K}) where{N,B,K} =
	Dict{Gate{B,K,Vector{Int}},Int}()

# Constructors (single-gate circuit): explicit function or assoc cases
Circuit{N}(etc...) where{N} =
	Circuit{N,1<<N,cld(1<<N,WORD_BITS)}(etc...)

function Circuit{N,B,K}(f::Function, arity) where {N,B,K}
	arity in 0:N || _throw_argerror("arity must be in 0:", N, ", got ", arity)
	nrows = 1 << arity
	lut = StaticBitVector{B}((i < nrows &&
		f((hasbit(i, b) for b in 1:arity)...) for i in 0:B-1))
	return Circuit{N,B,K}(arity, falses(1), [lut], [arity], collect(1:arity))
end

Circuit{N,B,K}(::typeof(all), arity) where{N,B,K} =
	_assoc_circuit(Circuit{N,B,K}, Ops.And, arity)
Circuit{N,B,K}(::typeof(any), arity) where {N,B,K} =
	_assoc_circuit(Circuit{N,B,K}, Ops.Or, arity)
Circuit{N,B,K}(::typeof(xor), arity) where {N,B,K} =
	_assoc_circuit(Circuit{N,B,K}, Ops.Xor, arity)
Circuit{N,B,K}(::typeof(setdiff), arity) where {N,B,K} =
	_assoc_circuit(Circuit{N,B,K}, Ops.Inhibit, arity)


Base.@propagate_inbounds function gate_range(net::Circuit, i::Int)
	start = isone(i) ? one(eltype(net.gate_offset)) : net.gate_offset[i - 1] + 1
	stop = net.gate_offset[i]
	return start:stop
end
Base.@propagate_inbounds function Base.getindex(net::Circuit, i::Int)
	@boundscheck checkbounds(net, i)
	@inbounds begin
		range = gate_range(net, i)
		return Gate(net.assoc[i], net.lut[i], view(net.inputs, range))
	end
end

_alloc_wires(::Type{Bool}, n) = BitVector(undef, n)
_alloc_wires(::Type{T}, n) where{T} = Vector{T}(undef, n)
"""    evaluate([T = eltype(inputs),] circuit, inputs)

Evaluates the boolean circuit.
"""
evaluate(c::Circuit, inputs; kw...)  =
	evaluate(eltype(inputs), c, inputs; kw...)
function evaluate(::Type{T}, net::Circuit, inputs;
		wires = _alloc_wires(T, nwires(net))) where{T}
	a = arity(net)
	a ≠ length(inputs) && _throw_argerror("Bad arity")
	# FIXME: unpack inputs into the wires there, check arity at the end
	view(wires, 1:a) .= inputs
	@inbounds for (i, gate) in enumerate(net)
		wires[a + i] = evaluate(gate, wires)
	end
	return last(wires)
end
#««2 Derivation
"""    derivative(circuit, index, inputs; [wires])

Evaluates the sensitivity of `circuit` at `inputs`
when input `index` transitions from `false` to `true` (`Transitions.Rise`).

Optional:
 - `wires`: an allocated `Vector{Transition}` buffer.
"""
function derivative(net::Circuit, index, inputs;
		wires::Vector{Transition} = _alloc_wires(Transition, nwires(net)))
	a = arity(net)
	a ≠ length(inputs) && _throw_argerror("Bad arity, expected ", a)
	1 ≤ index ≤ a || _throw_argerror("Variable index out of bounds: ", index)
	@inbounds for k in 1:a
		wires[k] = (k == index) ? Transitions.Rise : Transition(Bool(inputs[k]))
	end
	return evaluate(Transition, net, view(wires, 1:a); wires)
end
#««1 Composition
#««2 Associative gate flattening
@inline assoc_extend!(inputs, op, net::Circuit, wire) =
	assoc_extend_ok!(inputs, op, net, wire) || push!(inputs, wire)
@inline function assoc_extend_ok!(inputs, op, net::Circuit, wire)
	j = wire - arity(net)
	j ≤ 0 && return false
	gate = net[j]
	isassoc(gate) || return false
	assoc_op(gate) == op || return false
	append!(inputs, gate.inputs)
	return true
end
"""    flatten(net, gate)

Absorbs any children associative gates into `gate` if possible.
In all cases, returns an equivalent gate, with true `Vector` inputs.
"""
function flatten(net::Circuit, gate::Gate)
	!isassoc(gate) && return collect_inputs(gate)
	a = arity(net)
	inputs = sizehint!(Int[], length(gate.inputs))
	
	if assoc_op(gate) == Ops.Inhibit
		# Flattening first input: (x \ y) \ z = x \ y \ z
		assoc_extend!(inputs, Ops.Inhibit, net, first(gate.inputs))
		# Flattening tail: x \ (y  ∨ z) = x \ y \ z
		for wire in Iterators.drop(gate.inputs, 1)
			assoc_extend!(inputs, Ops.Or, net, wire)
		end
	else
		for wire in gate.inputs
			assoc_extend!(inputs, assoc_op(gate), net, wire)
		end
	end
	return Gate(true, gate.lut, inputs)
end
#««2 Circuit composition
"""    push_gate!(net, gate, wire_id)
Appends a single `gate` to the circuit, returning the wire id for its output.
`wire_id` is a `Dict` mapping the net's gates to their output."""
function push_gate!(net::Circuit, gate::Gate, wire_id)
	g = canonicalize!(flatten(net, gate)) # allocates!
	existing = get(wire_id, g, 0)
	!iszero(existing) && return existing

	push!(net.assoc, g.assoc)
	push!(net.lut, g.lut)
	append!(net.inputs, g.inputs)
	push!(net.gate_offset, length(net.inputs))
	
	output = nwires(net) # our new output wire
	wire_id[g] = output
	return output
end
"""    rewire!(dest, src, input_wires)
Rewires `src` into `dest`, translating the wires.
 - `input_wires`: list of `dest` labels for the input wires of `src`;
 - `wire_id`: Dict from `dest`'s canonicalized gate to their output wire id.

Optional:
 - `wire_map`: an `Int[]` buffer translating wires from `src` to `dest`.
"""
function rewire!(dest::Circuit, src::Circuit, input_wires, wire_id;
		wire_map = sizehint!(Int[], nwires(src)))
	a = arity(src)
	length(input_wires) ≠ a &&
		_throw_argerror("Expected ", a, " input wires; got ", length(input_wires))
	# Maps the wires of `src` to the destination
	resize!(wire_map, nwires(src))
	copyto!(wire_map, 1, input_wires, 1, a)

	@inbounds for (i, gate) in enumerate(src)
		g = rewire(gate, wire_map)
		wire_map[a + i] = push_gate!(dest, g, wire_id)
	end

	return last(wire_map)
end
"""    compose(outer, children, input_maps)

Builds the composed predicate, where `children` is an iterator of
predicates and `input_maps[i]` is the map from the inputs of
`children[i]` into the global inputs of the returned predicate.
"""
function compose(outer::Circuit, children, input_maps;
		new_arity = maximum(Iterators.flatten(input_maps); init = 0))

	n = length(children)
	a = arity(outer)
	n ≠ a && _throw_argerror("Expected ", a, ", got ", n)
	n ≠ length(input_maps) && _throw_argerror("Expected ", n, ", got ",
		length(input_maps))

	dest = _empty_circuit(outer, new_arity)
	wire_id = _wire_dict(dest)
	# local to global wire renaming map. We reuse the allocated buffer
	# across calls:
	wire_map = Int[]

	# rewire onto dest, first all the children, then the outer circuit:
	children_output = [rewire!(dest, child, m, wire_id; wire_map)
		for (child, m) in zip(children, input_maps)]
	rewire!(dest, outer, children_output, wire_id; wire_map)

	return dest
end
#««1 Circuit simplification
#««2 Single gate fusing
"""    thue_morse(T)

Encodes the truth table for XOR in an element of type T."""
function thue_morse(::Type{T} = UInt) where {T<:Unsigned}
	x = zero(T)
	s = one(T)
	nbits = 8 * sizeof(T)
	while s < nbits
		mask = ~zero(T) >> (nbits - s)
		x |= (~x & mask) << s
		s <<= 1
	end
	return x
end

const LUT_XOR = thue_morse(UInt)
"builds the binary words in the LUT table for `op` with arity `a`."
@inline function op_word(op, a)
	# OR has the truth table 11⋯110
	op == Ops.Or && return (k -> isone(k) ? ~UInt(1) : ~UInt(0))
	# XOR has the Prouet-Thue-Morse sequence
	op == Ops.Xor && return (k -> isodd(count_ones(k-1)) ? ~LUT_XOR : LUT_XOR)
	# INHIBIT has the sequence 0⋯010
	op == Ops.Inhibit && return (k -> isone(k) ? UInt(2) : UInt(0))
	# AND has 1, followed by 0^(a-1):
	if op == Ops.And
		target = (1 << a) - 1
		word_idx = 1 + (target >> WORD_SHIFT)
		bit_idx = target & WORD_MASK
		return (k -> k == word_idx ? (UInt(1) << bit_idx) : UInt(0))
	end
	_throw_argerror("unknown associative op: ", op)
end
@inline function _assoc_luts(::Type{StaticBitVector{B,K}}) where{B,K}
	N = trailing_zeros(B)
	lut_or  = StaticBitVector{B,K}(ntuple(op_word(Ops.Or, 0), Val(K)))
	lut_xor = StaticBitVector{B,K}(ntuple(op_word(Ops.Xor, 0), Val(K)))
	lut_inh = StaticBitVector{B,K}(ntuple(op_word(Ops.Inhibit, 1), Val(K)))
	luts_and = ntuple(a->StaticBitVector{B,K}(ntuple(op_word(Ops.And, a-1),
		Val(K))), Val(N + 1))
	return (; lut_or, lut_xor, lut_inh, luts_and)
end

@inline function gate_lut(gate::Gate{B,K}) where{B,K}
	!isassoc(gate) && return gate.lut
	a = arity(gate)
	(1 << a) > B && _throw_argerror("associative gate arity ", a,
		"exceeds LUT capacity")
	tables = _assoc_luts(StaticBitVector{B,K})
	op = assoc_op(gate)
	op == Ops.Or && return tables.lut_or
	op == Ops.Xor && return tables.lut_xor
	op == Ops.Inhibit && return tables.lut_inh
	op == Ops.And && return @inbounds tables.luts_and[1+a]
	_throw_argerror("unknown associative op: ", op)
end

# The basis of the **input** columns of any truth table,
# i.e. the pattern made by the variables xᵢ:
# (e.g. x1 = 0b01010101... = 0xaaaa...; x2 = 0b00110011.. = 0xcccc..)
const BASIS_64 = (
	0xaaaaaaaaaaaaaaaa, # -2/3 in 2-adic
	0xcccccccccccccccc, # -4/5 in 2-adic
	0xf0f0f0f0f0f0f0f0, # -16/17, etc...
	0xff00ff00ff00ff00,
	0xffff0000ffff0000,
	0xffffffff00000000,
)
# k-th word of the i-th **input** column
@inline function var_word(i, k)
	i ≤ WORD_SHIFT && return @inbounds UInt(BASIS_64[i])
	return hasbit(k-1, i - WORD_SHIFT) ? ~zero(UInt) : zero(UInt)
end
# bit-parallel LUT fusing:
@inline function eval_lut_word(lut::StaticBitVector{B,K}, x) where{B,K}
	n = length(x)
	acc = zero(UInt)
	for row in 0:(1<<n)-1
		@inbounds iszero(lut[1+row]) && continue
		term = ~zero(UInt)
		@inbounds for j in 1:n
			term&= hasbit(row, j) ? x[j] : ~x[j]
		end
		acc|= term
	end
	return acc
end

"""    merge_inputs(parent_gate, position => child_gate)

If the two gates can be fused, returns `(true, merged_gate.inputs)`.
Otherwise, returns `(false, _)`."""
function merge_inputs(parent::Gate{B,K}, (position, child))
	N = trailing_zeros(B)
	buf = ArrayVec{N,Int}()
	for w in parent.inputs
		w == position && continue
		w ∈ buf && continue
		length(buf) ≥ N && return (false, buf)
		push!(buf, w)
	end
	for w in child.inputs
		w ∈ buf && continue
		length(buf) ≥ N && return (false, buf)
		push!(buf, w)
	end
	sort!(buf)
	return (true, buf)
end
"""    absorb(parent_gate, position => child_gate)

Substitutes `child_gate` at the given input `position` of `parent_gate`,
returning the composed gate."""
function absorb(parent::Gate{B,K}, (position, child)) where{B,K}
	N = trailing_zeros(B)
	arity(parent) ≤ N || _throw_argerror("parent arity too large: ", N)
	arity(child) ≤ N || _throw_argerror("child arity too large: ", N)
	position ∉ parent.inputs &&
		_throw_argerror("unknown parent input: ", position)

	# collect and deduplicate the inputs of the fused gate:
	check, new_inputs = merge_inputs(parent, position => child)
	check || _throw_argerror("cannot merge gates")

	# map parent, child positions into `new_inputs`;
	# 0 represents the substituted (killed) wire:
	parent_positions = append!(ArrayVec{N,Int}(),
		w == position ? 0 : findfirst(==(w), new_inputs) for w in parent.inputs)
	child_positions = append!(ArrayVec{N,Int}(),
		findfirst(==(w), new_inputs) for w in child.inputs)
	
	# synthetize merged LUT
	parent_lut, child_lut = gate_lut(parent), gate_lut(child)
	active_words = cld(1 << length(new_inputs), WORD_BITS)
	# zero the unused high bits, to help with canonical gate hashing:
	n = length(new_inputs)
	word_mask = n ≥ WORD_SHIFT ? ~zero(UInt) : ((UInt(1) << (1<<n)) - 1)

	merged_words = ntuple(Val(K)) do k
		k > active_words && return zero(UInt)
		# build the k-th child input word:
		child_inputs = append!(ArrayVec{N,UInt}(),
			var_word(pos, k) for pos in child_positions)
		child_word = eval_lut_word(child_lut, child_inputs)
		# build the k-th parent input word, replacing 0 by child_word:
		parent_inputs = append!(ArrayVec{N,UInt}(),
			iszero(pos) ? child_word : var_word(pos, k)
			for pos in parent_positions)
		return eval_lut_word(parent_lut, parent_inputs) & word_mask
	end
	merged_lut = StaticBitVector{B,K}(merged_words)
	return Gate(false, merged_lut, collect(new_inputs))
end
#««2 Circuit fusing
"""    fanout_vector(net)

Computes the fanout of each wire in the circuit, as a Vector{Int},
indexed by the wire ids."""
function fanout_vector(net::Circuit)
	f = zeros(Int, nwires(net))
	for w in net.inputs
		f[w]+= 1
	end
	# protect the output wire from elimination
	!isempty(net) && (f[nwires(net)]+= 1)
	return f
end
"""    regroup_assoc_inputs(circuit, gate, collapsible, fanout, wire_id)

This helper is run before pushing the assoc `gate` onto the circuit.
It tries to regoup many small inputs into fewer larger inputs.
"""
@inline function pack_assoc_inputs(net::Circuit{N,B,K}, gate, collapsible,
		fanout::Vector{Int}, wire_id) where{N,B,K}
	a = arity(net)
	op = assoc_op(gate)
	bucket_op = (op == Ops.Inhibit) ? Ops.Or : op
	op_lut = StaticBitVector{B,K}(ntuple(_->UInt(bucket_op), Val(K)))
	
	wires = (op==Ops.Inhibit) ? @view(gate.inputs[2:end]) : @view(gate.inputs[:])
	new_inputs = Int[]
	op == Ops.Inhibit && push!(new_inputs, first(g.inputs))
	used = falses(length(wires))
	
	for i in eachindex(wires)
		used[i] && continue
		used[i] = true
		w1 = wires[i]
		# if this wire is a primary input, or is too wide,
		# it cannot be collapsed; we swallow it intact.
		if w1 ≤ a || !collapsible[w1 - a]
			push!(new_inputs, w1)
			continue
		end
		new_gate = collect_inputs(net[w1 - a])
		new_out = w1 - a
		merged_gates = false
		for j in (i+1):length(wires)
			used[j] && continue
			wj = wires[j]
			(wj ≤ a || !collapsible[wj - a]) && continue
			child_j = net[w1 - a]
			# try to build a new associative gate with w1, wj
			candidate = Gate(true, op_lut, SA[new_out, wj])
			ok1, _ = merge_inputs(candidate, new_out => new_gate)
			ok1 || continue
			step1 = absorb(candidate, new_out => new_gate)

			ok2, _ = merge_inputs(candidate, wj => child_j)
			ok2 || continue
			# the new gate is built, append it to the circuit
			# FIXME: we should include the `merge_inputs` in `absorb`.
			# Also, somehow align those names.
			# And make a multi-argument version.
			new_gate = absorb(step1, wj => child_j)

			new_out = push_gate!(net, new_gate, wire_id)
			push!(collapsible, true)
			push!(fanout, 1)

			# and mark the operation as done:
			used[j] = true
			fanout[wj]-= 1
			merged_gates = true
	end
	if !merged_gates
		push!(new_inputs, w1)
	else
		fanout[w1]-= 1
		push!(new_inputs, new_out)
	end
	return Gate(true, gate.lut, new_inputs)
end
"""    fuse_gates(circuit)

Returns a copy, with gates fused where possible.
XXX algorithm
"""
function fuse_gates(net::Circuit)
	n = length(net)
	n ≤ 1 && return deepcopy(net)
	a = arity(net)
	fanout = fanout_vector(net)
	
end

#»»1

end # module Predicates
