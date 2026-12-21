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
		maj3 = Predicates.GateNetwork{N}((a, b, c) -> (a + b + c) ≥ 2, 3)
		for a in (false, true), b in (false, true), c in (false, true)
			@test Predicates.evaluate(maj3, [a, b, c]) == ((a + b + c) ≥ 2)
		end

		# Associative gates
		g_and = Predicates.GateNetwork{N}(all, 4)
		g_or  = Predicates.GateNetwork{N}(any, 4)
		g_xor = Predicates.GateNetwork{N}(xor, 4)
		g_inh = Predicates.GateNetwork{N}(setdiff, 4)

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
		and2 = Predicates.GateNetwork{N}(all, 2)
		or2  = Predicates.GateNetwork{N}(any, 2)

		comp = Predicates.compose(or2, [and2, and2], [[1, 2], [2, 1]])
		@test length(comp) == 2 # only 1 AND + 1 OR!
		for x1 in (false, true), x2 in (false, true)
			@test Predicates.evaluate(comp, [x1, x2]) == (x1 && x2)
		end
	end

	@testset "Associative Gate Flattening" begin
		N = 6
		# Nested AND: all(all(x₁, x₂), all(x₃, x₄)) -> outer gate should have arity 4
		and2 = Predicates.GateNetwork{N}(all, 2)
		flat_and = Predicates.compose(and2, [and2, and2], [[1, 2], [3, 4]])
		@test Predicates.arity(last(flat_and)) == 4
		for mask in 0:15
			xs = [isodd(mask >> k) for k in 0:3]
			@test Predicates.evaluate(flat_and, xs) == all(xs)
		end

		# Nested INHIBIT + OR: (x₁ \ x₂) \ (x₃ ∨ x₄) -> single 4-input INHIBIT gate
		inh2 = Predicates.GateNetwork{N}(setdiff, 2)
		or2  = Predicates.GateNetwork{N}(any, 2)
		flat_inh = Predicates.compose(inh2, [inh2, or2], [[1, 2], [3, 4]])
		@test Predicates.arity(last(flat_inh)) == 4
		for mask in 0:15
			xs = [isodd(mask >> k) for k in 0:3]
			expected = (xs[1] && !xs[2]) && !(xs[3] || xs[4])
			@test Predicates.evaluate(flat_inh, xs) == expected
		end
	end
end
