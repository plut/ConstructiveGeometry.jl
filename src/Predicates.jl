isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
"""    Predicates

Generic Boolean functions on several inputs;
used for simplifying boolean CSG operations."""
module Predicates
using StaticArrays
using ..BasicGeometry: _throw_argerror, _throw_dimmismatch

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
"""    bit_eval(t::StaticBitVector, ints)

Evaluates the truth table, given an iterator of `Bool` input."""
@inline bit_eval(t::StaticBitVector, bits) = t[1 + pack_bits(bits)]

#««1 Gate networks
#««2 Design
# Representing arbitrary predicates is done via a network
# where the gates are `TruthTables`.
# The networks is described in the following way:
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
const OP_AND     = UInt(0x8) # 0b1000: x₁ ∧ x₂
const OP_OR      = UInt(0xe) # 0b1110: x₁ ∨ x₂
const OP_XOR     = UInt(0x6) # 0b0110: x₁ ⊻ x₂
const OP_INHIBIT = UInt(0x2) # 0b0010: x₁ ∧ ¬x₂

"""    Gate{B,K,V}

A single gate, encoded either in a `StaticBitVector{B,K}`,
or as an associative function."""
struct Gate{B,K,V<:AbstractVector{Int}}
	assoc::Bool
	lut::StaticBitVector{B,K}
	inputs::V # length(inputs) is the arity
end
isassoc(gate::Gate) = gate.assoc
arity(gate::Gate) = length(gate.inputs)
"identity of the associative operator, if any."
assoc_op(gate) = gate.lut.words[1]

function evaluate(gate::Gate, wires::AbstractVector{Bool})
	inputs = (wires[i] for i in gate.inputs)
	!isassoc(gate) && return bit_eval(gate.lut, inputs)

	w = assoc_op(gate)
	w == OP_AND && return all(inputs)
	w == OP_OR  && return any(inputs)
	w == OP_XOR && return Base.reduce(xor, inputs; init=false)
	w == OP_INHIBIT && return first(inputs) && !any(Iterators.drop(inputs, 1))
	_throw_argerror("unknown boolean associative function: ", w)
end
"""    canonicalize(gate); canonicalize!(gate)

If the gate is associative, reorder its inputs in ascending order.
This simplifies identification of identical gates when composing."""
function canonicalize!(gate::Gate)
	if isassoc(gate)
		if assoc_op(gate) == OP_INHIBIT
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


#««2 `GateNetwork` type
"""    GateNetwork

A representation of a predicate as a vector of gates,
with each gate having a maximum of 6 inputs.

`B` is always `1<<N`.
`K` is always `(1<<N) / WORD_BITS`.
"""
struct GateNetwork{N,B,K} <: AbstractVector{Gate{B,K,SubArray{Int,1,Vector{Int},Tuple{UnitRange{Int}},true}}}
	arity::Int
	assoc::BitVector
	# Representations of the gates of the network
	lut::Vector{StaticBitVector{B,K}}
	# End of the `inputs` slice allocated to this gate:
	gate_offset::Vector{Int}
	# Maps symbolic wires to inputs of the network, or outputs of the gates
	inputs::Vector{Int}
	# Invariants:
	#  * ngates == length(lut) == length(assoc) == length(gate_offset)
	#  * if ngates > 0: last(gate_offset) == length(inputs)
	#  * maximum(inputs) ≤ arity + length(lut)
end
arity(net::GateNetwork) = net.arity
Base.size(net::GateNetwork) = (length(net.lut),)
nwires(net::GateNetwork) = arity(net) + length(net)

@inline _assoc_network(::Type{GateNetwork{N,B,K}}, marker, arity) where{N,B,K} =
	GateNetwork{N,B,K}(arity, trues(1),
		[StaticBitVector{B,K}(ntuple(_->marker, Val(K)))],
		Int[arity], collect(1:arity))

@inline _empty_network(::GateNetwork{N,B,K}, arity) where{N,B,K} =
	GateNetwork{N,B,K}(arity, trues(0), StaticBitVector{B,K}[], Int[], Int[])
@inline _wire_dict(::GateNetwork{N,B,K}) where{N,B,K} =
	Dict{Gate{B,K,Vector{Int}},Int}()

# Constructors (single-gate network): explicit function or assoc cases
GateNetwork{N}(etc...) where{N} =
	GateNetwork{N,1<<N,cld(1<<N,WORD_BITS)}(etc...)

function GateNetwork{N,B,K}(f::Function, arity) where {N,B,K}
	arity in 0:N || _throw_argerror("arity must be in 0:", N, ", got ", arity)
	nrows = 1 << arity
	lut = StaticBitVector{B}((i ≥ nrows ? false :
		f((isodd(i >> b) for b in 0:(arity-1))...)) for i in 0:B-1)
	return GateNetwork{N,B,K}(arity, falses(1), [lut], [arity], collect(1:arity))
end

GateNetwork{N,B,K}(::typeof(all), arity) where{N,B,K} =
	_assoc_network(GateNetwork{N,B,K}, OP_AND, arity)
GateNetwork{N,B,K}(::typeof(any), arity) where {N,B,K} =
	_assoc_network(GateNetwork{N,B,K}, OP_OR, arity)
GateNetwork{N,B,K}(::typeof(xor), arity) where {N,B,K} =
	_assoc_network(GateNetwork{N,B,K}, OP_XOR, arity)
GateNetwork{N,B,K}(::typeof(setdiff), arity) where {N,B,K} =
	_assoc_network(GateNetwork{N,B,K}, OP_INHIBIT, arity)


Base.@propagate_inbounds function gate_range(net::GateNetwork, i::Int)
	start = isone(i) ? one(eltype(net.gate_offset)) : net.gate_offset[i - 1] + 1
	stop = net.gate_offset[i]
	return start:stop
end
Base.@propagate_inbounds function Base.getindex(net::GateNetwork, i::Int)
	@boundscheck checkbounds(net, i)
	@inbounds begin
		range = gate_range(net, i)
		return Gate(net.assoc[i], net.lut[i], view(net.inputs, range))
	end
end

function evaluate(net::GateNetwork, inputs;
		wires::BitVector = BitVector(undef, nwires(net)))
	a = arity(net)
	a ≠ length(inputs) && _throw_argerror("Bad arity")
	# FIXME: unpack inputs into the wires there, check arity at the end
	view(wires, 1:a) .= inputs
	@inbounds for (i, gate) in enumerate(net)
		wires[a + i] = evaluate(gate, wires)
	end
	return last(wires)
end
#««1 Composition
@inline assoc_extend!(inputs, op, net::GateNetwork, wire) =
	assoc_extend_ok!(inputs, op, net, wire) || push!(inputs, wire)
@inline function assoc_extend_ok!(inputs, op, net::GateNetwork, wire)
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
function flatten(net::GateNetwork, gate::Gate)
	!isassoc(gate) && return collect_inputs(gate)
	a = arity(net)
	inputs = sizehint!(Int[], length(gate.inputs))
	
	if assoc_op(gate) == OP_INHIBIT
		# Flattening first input: (x \ y) \ z = x \ y \ z
		assoc_extend!(inputs, OP_INHIBIT, net, first(gate.inputs))
		# Flattening tail: x \ (y  ∨ z) = x \ y \ z
		for wire in Iterators.drop(gate.inputs, 1)
			assoc_extend!(inputs, OP_OR, net, wire)
		end
	else
		for wire in gate.inputs
			assoc_extend!(inputs, assoc_op(gate), net, wire)
		end
	end
	return Gate(true, gate.lut, inputs)
end
"""    push_gate!(net, gate, wire_id)
Appends a single `gate` to the network, returning the wire id for its output.
`wire_id` is a `Dict` mapping the net's gates to their output."""
function push_gate!(net::GateNetwork, gate::Gate, wire_id)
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
function rewire!(dest::GateNetwork, src::GateNetwork, input_wires, wire_id;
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
function compose(outer::GateNetwork, children, input_maps;
		new_arity = maximum(Iterators.flatten(input_maps); init = 0))

	n = length(children)
	a = arity(outer)
	n ≠ a && _throw_argerror("Expected ", a, ", got ", n)
	n ≠ length(input_maps) && _throw_argerror("Expected ", n, ", got ",
		length(input_maps))

	dest = _empty_network(outer, new_arity)
	wire_id = _wire_dict(dest)
	# local to global wire renaming map. We reuse the allocated buffer
	# across calls:
	wire_map = Int[]

	# rewire onto dest, first all the children, then the outer network:
	children_output = [rewire!(dest, child, m, wire_id; wire_map)
		for (child, m) in zip(children, input_maps)]
	rewire!(dest, outer, children_output, wire_id; wire_map)

	return dest
end
#»»1

end # module Predicates
