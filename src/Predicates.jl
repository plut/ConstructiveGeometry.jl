isdefined(@__MODULE__, :BasicGeometry) || include("BasicGeometry.jl")
"""    Predicates

Generic Boolean functions on several inputs;
used for simplifying boolean CSG operations."""
module Predicates
using StaticArrays
using .BasicGeometry: _throw_argerror, _throw_dimmismatch


#««1 Truth tables
#««2 `StaticBitVector`
const WORD_BITS = 8 * sizeof(UInt)
const WORD_MASK = WORD_BITS - 1
const WORD_SHIFT = trailing_zeros(WORD_BITS)
"""    StaticBitVector{N,K}

An immutable, stack-allocated vector of `N` bits,
packed into `K = cld(N, 64)` words."""
struct StaticBitVector{N,K} <: StaticVector{N,Bool}
	data::NTuple{K,UInt}
	StaticBitVector{N,K}(words::NTuple{K,Integer}) where{N,K} =
		(@assert cld(N, WORD_BITS) == K; new{N,K}(words))
end
StaticBitVector{N}(words::NTuple{K,Integer}) where{N,K} =
	StaticBitVector{N,K}(words)
StaticBitVector{N}(words::Integer...) where{N} = StaticBitVector{N}(words)

@inline function StaticBitVector{N}(itr) where{N}
	words = ntuple(_ -> zero(UInt), Val(cld(N, WORD_BITS)))
	count = 0
	for (i, x) in enumerate(itr)
		count = i; count > N && break
		j = i - 1
		n = 1 + (j >> WORD_SHIFT)
		w = words[n] | (UInt(Bool(x)) << (j & WORD_MASK))
		words = Base.setindex(words, w, n)
	end
#  	@assert(count == N, "must take $N parameters")
	count ≠ n && _throw_argerror("must take ", N, " parameters, found ", count)
	return StaticBitVector{N}(words)
end
@inline function Base.getindex(a::StaticBitVector, i::Int)
	@boundscheck checkbounds(a, i)
	j = i - 1
	w = @inbounds a.data[1 + (j >> WORD_SHIFT)]
	@inbounds return isodd(w >> (j & WORD_MASK))
end

#««2 `TruthTable`
"""    MAX_TABLE_INPUTS

The maximum number of inputs for which truth tables are used."""
const MAX_TABLE_INPUTS = 8

"""    TruthTable{N}(values::AbstractVector{Bool})

Packed explicit truth table over `N` inputs.
"""
struct TruthTable{N,B<:AbstractVector{Bool}} <: AbstractPredicate
	bits::B
	function TruthTable{N}(bits::B) where{N,B<:AbstractVector{Bool}}
		@assert 0 ≤ N ≤ MAX_TABLE_INPUTS
		length(bits) ≠ (1 << N) &&
			_throw_dimmismatch("Expected ", 1<<N, " bits, got ", length(bits))
		return new{N,B}(bits)
	end
end
arity(::TruthTable{N}) where{N} = N

@inline function TruthTable(bits::B) where{B<:AbstractVector{Bool}}
	n = length(bits)
	!ispow2(n) && _throw_argerror("needs power-of-two entries, got ", n)
	return TruthTable{trailing_zeros(n)}(bits)
end

function pack_bits(bits, arity)
	row = 0
	count = 0
	for (j, b) in enumerate(bits)
		count = j
		row|= Int(Bool(b)) << (j-1)
	end
	_check_arity(arity, count)
	return row
end
pack_bits(bits::StaticBitVector{N}) where{N} =
	(@assert(N < WORD_BITS); return Int(@inbounds bits.data[1]))
(t::TruthTable)(bits) = @inbounds t.bits[1 + pack_index(bits, arity(t))]

#««1 Gate networks
#««2 `GateNetwork`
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
const OP_AND        = UInt64(0x8) # 0b1000: x₁ ∧ x₂
const OP_OR         = UInt64(0xe) # 0b1110: x₁ ∨ x₂
const OP_XOR        = UInt64(0x6) # 0b0110: x₁ ⊻ x₂
const OP_INHIBITION = UInt64(0x2) # 0b0010: x₁ ∧ ¬x₂
"""    GateNetwork{N,K}

A representation of a predicate as a vector of gates,
with each gate having a maximum of `N` inputs.
"""
struct GateNetwork{N,K}
	arity::Int
	# Representations of the gates of the network
	lut::Vector{StaticBitVector{N,K}}
	gate_arity::Vector{Int}
	# Maps symbolic wires to inputs of the network, or outputs of the gates
	inputs::Vector{Int}
	# Invariants: length(lut) = length(gate_arity) = ngates
	# length(inputs) = sum(gate_arity)
	# maximum(inputs) ≤ arity + ngates
end
arity(net::GateNetwork) = net.arity
ngates(net::GateNetwork) = length(net.lut)
nwires(net::GateNetwork) = arity(net) + ngates(net)
function evaluate(net::GateNetwork, inputs;
		wires::BitVector = BitVector(undef, nwires(net)))
	arity(net) ≠ inputs && _throw_argerror("Bad arity")
	view(wires, 1:arity(net)) .= inputs
	start = arity(net) + 1
	@inbounds for i in eachindex(net.lut)
		# set wire (arity(net) + i) using the LUT
		# and the inputs: wires[net.inputs[range]]
		gate, a = net.lut[i], net.gate_arity[i]

end

# Gemini code:
#  function eval_network(net::GateNetwork, leaf_bits::AbstractVector{Bool},
#  		scratch::BitVector = BitVector(undef, net.n_leaves + length(net.arities)))
#  	nl = Int(net.n_leaves)
#  	@assert length(leaf_bits) == nl
#  	@inbounds for i in 1:nl
#  		scratch[i] = leaf_bits[i]
#  	end
#  	offset = 1
#  	@inbounds for idx in eachindex(net.arities, net.luts)
#  		a = net.arities[idx]
#  		lut = net.luts[idx]
#  		n = Int(abs(a))
#  		if a ≥ 0
#  			mask = 0
#  			for i in 0:(n - 1)
#  				mask |= Int(scratch[net.inputs[offset + i]]) << i
#  			end
#  			scratch[nl + idx] = isodd(lut >> mask)
#  		else
#  			op = UInt8(lut)
#  			acc = scratch[net.inputs[offset]]
#  			for i in 1:(n - 1)
#  				b = scratch[net.inputs[offset + i]]
#  				acc = isodd(op >> ((Int(b) << 1) | Int(acc)))
#  			end
#  			scratch[nl + idx] = acc
#  		end
#  		offset += n
#  	end
#  	return isempty(net.arities) ? scratch[1] : @inbounds(scratch[nl + length(net.arities)])
#  end

#  mutable struct DAGBuilder{L}
#  	leaves::Vector{L}
#  	leaf_map::Dict{L, Int32}
#  	gates::Vector{Gate}
#  	inputs::Vector{Int32}
#  	support::Vector{UInt64}                 # leaf support bitmask per wire (when ≤ 64 leaves)
#  	cse::Dict{Tuple{Int16, UInt64, Vector{Int32}}, Int32}
#  end
#  
#  function DAGBuilder{L}() where {L}
#  	return DAGBuilder{L}(
#  		L[], Dict{L, Int32}(), Gate[], Int32[], UInt64[],
#  		Dict{Tuple{Int16, UInt64, Vector{Int32}}, Int32}(),
#  	)
#  end
#  
#  function add_leaf!(b::DAGBuilder{L}, leaf::L) where {L}
#  	return get!(b.leaf_map, leaf) do
#  		push!(b.leaves, leaf)
#  		id = Int32(length(b.leaves))
#  		push!(b.support, id ≤ 64 ? (UInt64(1) << (id - 1)) : typemax(UInt64))
#  		return id
#  	end
#  end

# Emit a gate with structural hash-consing (CSE)
function emit_gate!(b::DAGBuilder, arity::Int16, lut::UInt64, wire_ids::Vector{Int32}, supp::UInt64)
	# Canonicalize input order for commutative associative operators
	key_inputs = (arity < 0 && lut ∈ (OP_AND, OP_OR, OP_XOR)) ? sort(wire_ids) : copy(wire_ids)
	key = (arity, lut, key_inputs)
	return get!(b.cse, key) do
		start = Int32(length(b.inputs) + 1)
		append!(b.inputs, key_inputs)
		push!(b.gates, Gate(start, arity, lut))
		push!(b.support, supp)
		return Int32(length(b.support)) # wire ID in unified numbering (leaves + gates)
	end
end


#««1 Transition logic
# A (before → after) transition gives a Boolean function f a value in L₄,
# (f(before) ‖ f(after)); L₄ = {00,01,10,11}.
# We represent the missing knowledge about some values as a superposition,
# i.e. a subset of values of L₄; this creates a 16-valued logic T.
#
# Evaluating a Boolean function (f(x₁, …, xₙ)) over T^n:
# - for (z₁, …, zₙ) ∈ Tⁿ: write each zᵢ as a set Sᵢ ⊂ 2^L₄;
#   - for each = (x₁‖y₁, …, xₙ‖yₙ) in the product of all Sᵢ:
#     - let u = f(x₁, …, xₙ), v = f(y₁, …, yₙ), w = (u‖v).
# - f(z₁, …, zₙ) is the set of all the w encountered.
#
# Encoding:
# 0 1  2  3  4  5  6        7         8  9       10 11         12 …
# ∅ 00 01 0? 10 ?0 {10,01} {10,01,00} 11 {11,00} ?1 {11,10,00} 1?
#
# From one digit zᵢ, recover all xᵢyᵢ:
# with bits = representation as a bitvector of z
# (bits(b,2) for b in findall(bits(z,4)))
#
# Then: interleaving to reconstitute x, y (!! we need intercal there?)
# 
# 
#»»1
#»»1

end # module Predicate
