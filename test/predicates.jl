isdefined(@__MODULE__, :Predicates) || include("../src/Predicates.jl")
using Test
using Random
using .Predicates

@testset "Predicates" begin
	@testset "StaticBitVector & bit_eval" begin
		v = Predicates.StaticBitVector{4}((true, false, true, true))
		@test collect(v) == [true, false, true, true]
		@test Predicates.bit_eval(v, (false, false)) == true
		@test Predicates.bit_eval(v, (true, false))  == false
		@test Predicates.bit_eval(v, (false, true))  == true
		@test Predicates.bit_eval(v, (true, true))   == true

		# Multi-word (> 64 bits)
		bits128 = [isodd(i * 7 + 3) for i in 1:128]
		v128 = Predicates.StaticBitVector{128}(bits128)
		@test collect(v128) == bits128
	end
	@testset "Single-gate networks" begin
		N = 6
		# Arbitrary LUT predicate: majority of 3 inputs
		maj3 = Predicates.Circuit{N}((a, b, c) -> (a + b + c) ≥ 2, 3)
		for a in (false, true), b in (false, true), c in (false, true)
			@test Predicates.evaluate(maj3, [a, b, c]) == ((a + b + c) ≥ 2)
		end

		# Associative gates
		g_and = Predicates.Circuit{N}(all, 4)
		g_or  = Predicates.Circuit{N}(any, 4)
		g_xor = Predicates.Circuit{N}(xor, 4)
		g_inh = Predicates.Circuit{N}(setdiff, 4)

		for mask in 0:15
			xs = [isodd(mask >> k) for k in 0:3]
			@test Predicates.evaluate(g_and, xs) == all(xs)
			@test Predicates.evaluate(g_or, xs)  == any(xs)
			@test Predicates.evaluate(g_xor, xs) == reduce(xor, xs)
			@test Predicates.evaluate(g_inh, xs) == (xs[1] && !any(xs[2:end]))
		end
	end
	@testset "Composition & Deduplication (CSE)" begin
		N = 6
		# Build (x₁ ∧ x₂) ∨ (x₂ ∧ x₁) -> commutative canonicalization deduplicates the two ANDs
		and2 = Predicates.Circuit{N}(all, 2)
		or2  = Predicates.Circuit{N}(any, 2)

		comp = Predicates.compose(or2, [and2, and2], [[1, 2], [2, 1]])
		@test length(comp) == 2 # only 1 AND + 1 OR!
		for x1 in (false, true), x2 in (false, true)
			@test Predicates.evaluate(comp, [x1, x2]) == (x1 && x2)
		end
	end
	@testset "Associative Gate Flattening" begin
		N = 6
		# Nested AND: all(all(x₁, x₂), all(x₃, x₄)) -> outer gate should have arity 4
		and2 = Predicates.Circuit{N}(all, 2)
		flat_and = Predicates.compose(and2, [and2, and2], [[1, 2], [3, 4]])
		@test Predicates.arity(last(flat_and)) == 4
		for mask in 0:15
			xs = [isodd(mask >> k) for k in 0:3]
			@test Predicates.evaluate(flat_and, xs) == all(xs)
		end

		# Nested INHIBIT + OR: (x₁ \ x₂) \ (x₃ ∨ x₄) -> single 4-input INHIBIT gate
		inh2 = Predicates.Circuit{N}(setdiff, 2)
		or2  = Predicates.Circuit{N}(any, 2)
		flat_inh = Predicates.compose(inh2, [inh2, or2], [[1, 2], [3, 4]])
		@test Predicates.arity(last(flat_inh)) == 4
		for mask in 0:15
			xs = [isodd(mask >> k) for k in 0:3]
			expected = (xs[1] && !xs[2]) && !(xs[3] || xs[4])
			@test Predicates.evaluate(flat_inh, xs) == expected
		end
	end
@testset "Transitions & Boolean Derivatives" begin
	using .Predicates.Transitions: Transition, Zero, Fall, Rise, One

	# 1. Basic 4-valued algebra identities
	@test ~Zero == One
	@test ~One  == Zero
	@test ~Rise == Fall
	@test ~Fall == Rise
	@test (Rise & One)  == Rise
	@test (Rise & Zero) == Zero
	@test (Rise & Fall) == Zero
	@test (Rise | Fall) == One
	@test (Rise ⊻ One)  == Fall
	@test (Rise ⊻ Rise) == Zero

	# Helper: compute exact (f(xᵢ=0), f(xᵢ=1)) via two Bool evaluations
	function expected_transition(c, inputs, idx)
		x0 = copy(inputs); x0[idx] = false
		x1 = copy(inputs); x1[idx] = true
		v0 = Predicates.evaluate(c, x0)
		v1 = Predicates.evaluate(c, x1)
		return Transition(UInt8(v0) | (UInt8(v1) << 1))
	end

	N = 6
	# 2. Single-gate LUT & associative derivatives
	circuits = [
		Predicates.Circuit{N}((a, b, c) -> (a + b + c) ≥ 2, 3), # majority-3 LUT
		Predicates.Circuit{N}((a, b, c) -> a ⊻ (b && !c), 3),   # mixed LUT
		Predicates.Circuit{N}(all, 3),
		Predicates.Circuit{N}(any, 3),
		Predicates.Circuit{N}(xor, 3),
		Predicates.Circuit{N}(setdiff, 3),
	]

	for c in circuits, mask in 0:7, idx in 1:3
		xs = [isodd(mask >> k) for k in 0:2]
		@test Predicates.derivative(c, idx, xs) == expected_transition(c, xs, idx)
	end

	# 3. Reconvergent composed circuit: (x₁ \ x₂) ∨ (x₂ ∧ x₃)
	inh2 = Predicates.Circuit{N}(setdiff, 2)
	and2 = Predicates.Circuit{N}(all, 2)
	or2  = Predicates.Circuit{N}(any, 2)
	comp = Predicates.compose(or2, [inh2, and2], [[1, 2], [2, 3]])

	for mask in 0:7, idx in 1:3
		xs = [isodd(mask >> k) for k in 0:2]
		@test Predicates.derivative(comp, idx, xs) == expected_transition(comp, xs, idx)
	end

	# 4. Simultaneous transition (coincident triangles: x₁ = Rise, x₂ = Fall, x₃ = false)
	t_in = [Rise, Fall, Zero]
	@test Predicates.evaluate(comp, t_in) == Rise
end
@testset "absorb (bit-parallel LUT merging)" begin
	using .Predicates: StaticBitVector, Gate, absorb, Ops, isassoc, hasbit, evaluate
    rng = MersenneTwister(1234)

    # Exhaustive verification helper: compares `absorb(parent, pos, child)`
    # against two-step `evaluate` across all 2^max_wire assignments, and checks
    # that unused upper bits in `merged.lut` are strictly zeroed.
    function verify_absorb(parent::Gate{B,K}, pos::Int, child::Gate{B,K}) where {B,K}
        merged = @inferred absorb(parent, pos => child)
        @test !isassoc(merged)
        @test issorted(merged.inputs)
        @test allunique(merged.inputs)
        @test !(pos in merged.inputs)

        # Verify unused upper bits in merged.lut are 0 (for canonical hashing/equality)
        m = length(merged.inputs)
        for r in (1 << m):B-1
            @test !merged.lut[1 + r]
        end

        max_wire = max(maximum(parent.inputs; init=0), maximum(child.inputs; init=0), pos)
        wires = falses(max_wire)
        for mask in 0:(1 << max_wire) - 1
            for w in 1:max_wire
                wires[w] = hasbit(mask, w)
            end
            wires[pos] = evaluate(Bool, child, wires)
            expected = evaluate(Bool, parent, wires)
            actual = evaluate(Bool, merged, wires)
            @test actual == expected
        end
        return merged
    end

    # 1. Small arity (m = 3 < 6): verifies word_mask clears upper bits so identical
    #    functions constructed differently produce identical Gate hashes & equality
    #    (x1 ∧ x2) ∨ x3  vs  x3 ∨ (x2 ∧ x1)
    c_and = Gate(true, StaticBitVector{64}((UInt(Ops.And),)), [1, 2])
    p_or1 = Gate(true, StaticBitVector{64}((UInt(Ops.Or),)), [4, 3])
    g1 = verify_absorb(p_or1, 4, c_and)

    c_and_rev = Gate(true, StaticBitVector{64}((UInt(Ops.And),)), [2, 1])
    p_or2 = Gate(true, StaticBitVector{64}((UInt(Ops.Or),)), [3, 5])
    g2 = verify_absorb(p_or2, 5, c_and_rev)
    @test g1 == g2
    @test hash(g1) == hash(g2)

    # 2. All 4 associative gates (including non-symmetric Ops.Inhibit)
    for (op_c, op_p) in (
        (Ops.And, Ops.Or),
        (Ops.Or, Ops.Xor),
        (Ops.Xor, Ops.Inhibit),
        (Ops.Inhibit, Ops.And),
        (Ops.Inhibit, Ops.Inhibit),
    )
        c = Gate(true, StaticBitVector{64}((UInt(op_c),)), [3, 1, 4])
        p = Gate(true, StaticBitVector{64}((UInt(op_p),)), [2, 6, 3, 5]) # wire 3 shared!
        verify_absorb(p, 6, c)
    end

    # 3. Full N = 6 boundary (m = 6, active_words = 1, word_mask = ~0)
    lut6_c = StaticBitVector{64}((rand(rng, UInt64),))
    lut6_p = StaticBitVector{64}((rand(rng, UInt64),))
    c6 = Gate(false, lut6_c, [1, 2, 3, 4])
    p6 = Gate(false, lut6_p, [2, 7, 5, 6]) # wire 2 shared -> 6 unique inputs
    verify_absorb(p6, 7, c6)

    # 4. Parent reads target wire multiple times
    p_dup = Gate(false, lut6_p, [7, 1, 7, 3])
    verify_absorb(p_dup, 7, c6)

    # 5. Multi-word N = 7 (B = 128, K = 2) and N = 8 (B = 256, K = 4)
    c7 = Gate(false, StaticBitVector{128}(rand(rng, UInt64, 2)...), [1, 2, 3, 4])
    p7 = Gate(false, StaticBitVector{128}(rand(rng, UInt64, 2)...), [8, 5, 6, 7])
    verify_absorb(p7, 8, c7)

    c8 = Gate(false, StaticBitVector{256}(rand(rng, UInt64, 4)...), [1, 2, 3, 4])
    p8 = Gate(false, StaticBitVector{256}(rand(rng, UInt64, 4)...), [2, 9, 5, 6, 7, 8])
    verify_absorb(p8, 9, c8)

    # 6. Error handling: missing wire, capacity overflow, oversized associative gate
    @test_throws ArgumentError absorb(p6, 99 => c6)
    p_overflow = Gate(false, lut6_p, [7, 4, 5, 6, 8]) # 4 + 4 - 1 = 7 > 6
    @test_throws ArgumentError absorb(p_overflow, 7 => c6)
    p_wide_assoc = Gate(true, StaticBitVector{64}((UInt(Ops.And),)), collect(1:7))
    @test_throws ArgumentError absorb(p_wide_assoc, 7 => c6)
end
end
