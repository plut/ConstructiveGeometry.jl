using Test
isdefined(@__MODULE__, :Predicates) || include(joinpath(@__DIR__, "..", "src", "Predicates.jl"))

# A custom rule that can discard a change when its chosen leaf stays unknown.
# It deliberately leaves other equality proofs to the caller.
struct SelectMembership
	index::Int
end
(p::SelectMembership)(x::AbstractVector{Bool}) = x[p.index]
Predicates.can_prune(p::SelectMembership, before, after) =
	before[p.index] === nothing && after[p.index] === nothing

struct Parity{N} <: Predicates.AbstractPredicate end
Predicates.arity(::Parity{N}) where {N} = N
(::Parity)(x::AbstractVector{Bool}) = isodd(count(x))

@testset "Boolean predicates" begin
	BP = Predicates
	@testset "fixed-arity predicates" begin
		table = BP.TruthTable(Bool[0, 1, 1, 0])
		wide = BP.predicate_for(x -> isone(count(x)), 7)
		mixed = BP.compose(any, ((all, (1, 2)), 9), 9)
		for (p, n) in ((table, 2), (wide, 7), (mixed, 9))
			@test p isa BP.AbstractPredicate
			@test BP.arity(p) == n
			@test_throws ArgumentError p(falses(n - 1))
		end
		@test BP.predicate_for(Parity{7}(), 7)(
			(true, false, false, false, false, false, false))
		@test_throws ArgumentError BP.compose(Parity{2}(), (1, 2, 3), 3)
		@test_throws ArgumentError BP.TruthTable(Parity{2}(), 1)
	end
	@testset "ordered exclusion and input row masks" begin
		@test map(BP.exclusion, ((false, false), (true, false),
			(false, true), (true, true))) == (false, true, false, false)
		@test BP.exclusion((true,)) && !BP.exclusion((false,))
		@test_throws ArgumentError BP.exclusion(())
		@test_throws ArgumentError BP.predicate_for(BP.exclusion, 0)
		for n in (3, 6, 7, 8, 9)
			f = BP.predicate_for(BP.TruthTable(BP.exclusion, n), n)
			@test f === BP.exclusion
			@test f([true; falses(n-1)])
			@test !f([true; falses(n-2); true])
		end
		@test BP.can_prune(BP.exclusion, (false, nothing, false),
			(true, nothing, true))
		@test !BP.can_prune(BP.exclusion, (true, nothing, false),
			(true, nothing, true))
		for k in 1:6
			mask = BP.INPUT_ROW_MASKS[k]
			@test all(isodd(mask >> r) == isodd(r >> (k-1)) for r in 0:63)
		end
	end
	@testset "qualified predicate composition" begin
		@test isdefined(BP, :compose)
		@test BP.compose === BP.compose_predicate
		f = BP.compose(all, ((any, (1, 2)), 3), 3)
		@test all(f((a, b, c)) == ((a || b) && c) for a in (false, true), b in (false, true), c in (false, true))
	end
	@testset "table ownership, order and arity" begin
		rules = Bool[0, 1, 0, 0]
		p = BP.TruthTable(rules)
		rules[2] = false
		@test BP.arity(p) == 2
		@test p((true, false)) && !p((false, true))
		@test_throws ArgumentError p((true,))
		@test_throws ArgumentError BP.TruthTable(Bool[])
		@test_throws ArgumentError BP.TruthTable(Bool[1, 0, 0])
		@test_throws ArgumentError BP.predicate_for(p, 3)
		@test BP.TruthTable(Bool[true])(())
		q = BP.TruthTable(map(i->count_ones(i) == 3, 0:63))
		@test isbitstype(typeof(q))
		@test q(Bool[1, 1, 0, 0, 0, 1])
		rules = falses(256); rules[[2, 129, 256]] .= true
		q = BP.TruthTable(rules)
		rules .= false
		@test [q(ntuple(i->!iszero(m & (1<<(i-1))), 8)) for m in 0:255] ==
			[in(m, (1, 128, 255)) for m in 0:255]
	end

	@testset "canonical predicates and operand dependence" begin
		@test BP.predicate_for(any, 20) === any
		@test BP.predicate_for(all, 20) === all
		@test BP.predicate_for(BP.TruthTable(Bool[0, 1, 0, 0]), 2) === BP.exclusion
		@test BP.predicate_for(x->x[1] | x[2], 2) === any
		@test BP.predicate_for(x->x[1] & x[2], 2) === all
		p = BP.predicate_for(x->x[2], 3)
		@test p isa BP.TruthTable
		@test [BP.depends_on(p, i, 3) for i in 1:3] == [false, true, false]
		@test BP.depends_on(BP.exclusion, 2, 2)
		p = BP.predicate_for((x::AbstractVector{Bool})->isodd(count(x)), 8)
		@test p((true, false, false, true, false, false, true, false))
		@test_throws ArgumentError BP.predicate_for(p, 7)
		@test BP.depends_on(p, 4, 8)
		for (f, values) in ((any, trues(128)), (all, falses(128)))
			values[f === any ? 1 : end] = (f === all)
			@test BP.predicate_for(BP.TruthTable(values), 7) === f
		end
		# The vector interface presented to a callable is read-only both
		# while building a small table and while evaluating an opaque rule.
		mutates(x::AbstractVector{Bool}) = (x[1] = true)
		@test_throws Base.CanonicalIndexError BP.predicate_for(mutates, 1)
		bits = falses(7)
		@test_throws Base.CanonicalIndexError BP.predicate_for(mutates, 7)(bits)
		@test !any(bits)
	end

	@testset "restrict to the support of an explicit predicate" begin
		p, used = BP.restrict_support(any, 500)
		@test p === any && used === Base.OneTo(500)
		for value in (false, true), n in (0, 4, 9)
			p, used = BP.restrict_support(BP.TruthTable(fill(value, 1<<n)), n)
			@test isempty(used) && p(()) == value
		end
		p, used = BP.restrict_support(x->x[3] && !x[1], 4)
		@test used == [1, 3] && p((false, true)) && !p((true, false))
		q = BP.TruthTable([isodd(row>>1) ⊻ isodd(row>>7) for row in 0:255])
		p, used = BP.restrict_support(q, 8)
		@test used == [2, 8]
		@test [p((a, b)) for a in (false, true), b in (false, true)] == Bool[0 1; 1 0]
		q = BP.TruthTable([count_ones(row & 0xf7) == 4 for row in 0:255])
		p, used = BP.restrict_support(q, 8)
		@test used == [1, 2, 3, 5, 6, 7, 8]
		@test p isa BP.TruthTable && BP.arity(p) == 7
		for row in 0:255
			x = [isodd(row>>(i-1)) for i in 1:8]
			@test p(x[used]) == q(x)
		end
		p, used = BP.restrict_support(x->isodd(count(x)), 9)
		@test used === Base.OneTo(9)
	end

	@testset "cofactors share each unknown assignment" begin
		before = (true, false, nothing)
		after = (false, true, nothing)
		p = BP.predicate_for(x->(x[1] | x[2]) & x[3], 3)
		@test BP.can_prune(p, before, after)
		p = BP.predicate_for(x->xor(x[1], x[3]), 3)
		@test !BP.can_prune(p, before, after)
		for word in 0:15
			table = BP.TruthTable([isodd(word>>i) for i in 0:3])
			p = BP.predicate_for(table, 2)
			for a in (true, false, nothing), b in (true, false, nothing),
					c in (true, false, nothing), d in (true, false, nothing)
				(a === nothing) == (c === nothing) || continue
				(b === nothing) == (d === nothing) || continue
				expect = all(Iterators.product((false, true), (false, true))) do (i, j)
					x = something(a, i) + 2something(b, j)
					y = something(c, i) + 2something(d, j)
					isodd(word>>x) == isodd(word>>y)
				end
				@test BP.can_prune(p, (a, b), [c, d]) == expect
			end
		end
		@test_throws ArgumentError BP.can_prune(any, (true, nothing), (nothing, true))
		@test_throws ArgumentError BP.can_prune(all, (true,), (true, true))
		p = BP.predicate_for((x::AbstractVector{Bool})->xor(x[1], x[end]), 7)
		@test !BP.can_prune(p, (true, false, false, false, false, false, nothing),
			(false, false, false, false, false, false, nothing))
		@test BP.can_prune(p, (true, false, false, false, false, false, true),
			(false, false, false, false, false, false, false))
	end

	@testset "custom proof on a wide callable" begin
		p = BP.predicate_for(SelectMembership(3), 7)
		before = (false, false, nothing, true, false, true, false)
		after  = (true, false, nothing, true, false, true, false)
		@test BP.can_prune(p, before, after)
		@test BP.can_prune(p, collect(before), collect(after))
		@test !BP.can_prune(p, (false, nothing, false, true, false, true, false),
			(true, nothing, true, true, false, true, false))
		# On complete assignments the ordinary Boolean callable decides equality.
		@test BP.can_prune(p, (false, false, true, true, false, true, false),
			(true, false, true, true, false, true, false))
		@test_throws ArgumentError BP.can_prune(p, before, (true, nothing, false, true, false, true, false))
		@test_throws ArgumentError BP.can_prune(p, before[1:6], after[1:6])
		@test !BP.can_prune(BP.predicate_for(x->x[3], 7), before, after)
	end

	@testset "nested predicates over flat leaves" begin
		# Both children refer to the same cutter, leaf 2.
		p = BP.compose(any, [(BP.exclusion, [1, 2]), (BP.exclusion, [3, 2])], 3)
		@test p isa BP.TruthTable
		@test [p((a, b, c)) for a in (false, true), b in (false, true), c in (false, true)] ==
			[(a || c) && !b for a in (false, true), b in (false, true), c in (false, true)]
		@test BP.compose(any, Any[1, (any, [2, 3, 4, 5, 6, 7]), 1], 7) === any
		@test BP.compose(all, Any[1, (all, [2, 3, 4, 5, 6, 7])], 7) === all
		p = BP.compose(BP.exclusion, [(any, [1, 2, 3, 4, 5, 6]), (all, [6, 7, 8])], 8)
		inputs = map(m->ntuple(i->isodd(m>>(i-1)), 8), 0:255)
		@test all(p(x) == (any(x[1:6]) && !all(x[6:8])) for x in inputs)
		q = BP.compose(all, Any[(p, [8, 7, 6, 5, 4, 3, 2, 1]), 1], 8)
		@test all(q(x) == (p(reverse(x)) && x[1]) for x in inputs)
		p = BP.compose((x::AbstractVector{Bool})->xor(x[1], x[end]),
			Any[(all, [1, 2, 3, 4, 5, 6, 7]), 2, 3, 4, 5, 6, 7, 8], 8)
		@test all(p(x) == xor(all(x[1:7]), x[8]) for x in inputs)
		# Scanning the last input of a wide mixed union should take constant scratch space.
		p = BP.compose(any, Any[(all, [1, 2]), collect(3:256)...], 256)
		bits = falses(256); bits[end] = true
		@test p(bits)
		function scan_bytes(p, bits)
			p(bits)
			@allocated p(bits)
		end
		@test scan_bytes(p, bits) < 256
		# Adding a mixed operation at each level keeps leaf numbers stable.
		p = any
		for i in 7:100
			p = BP.compose(BP.exclusion, Any[(p, collect(1:i-1)), i], i)
		end
		bits = falses(100); bits[1] = true
		@test p(bits)
		bits[60] = true
		@test !p(bits)
	end

	@testset "seven and eight shared inputs" begin
		parity = BP.TruthTable(Bool[0, 1, 1, 0])
		for n in 7:8
			# The high input selects the word. Input 1 is shared by both children.
			p = BP.compose(any, [(parity, [1, n]), (all, 1:n-1)], n)
			@test p isa BP.TruthTable && isbitstype(typeof(p))
			q = BP.compose(all, [(p, n:-1:1), (any, [1, n])], n)
			for row in 0:(1<<n)-1
				x = ntuple(i->isodd(row>>(i-1)), n)
				@test p(x) == (xor(x[1], x[n]) || all(x[1:end-1]))
				@test q(x) == ((xor(x[n], x[1]) || all(x[2:end])) && (x[1] || x[n]))
			end
			# Parity agrees for every common completion exactly when an even number of bits flip.
			table = BP.TruthTable(x->isodd(count(x)), n)
			for known in 1:(1<<n)-1, flips in (known, known & -known)
				a = Union{Bool, Nothing}[isodd(known>>(i-1)) ? true : nothing for i in 1:n]
				b = Union{Bool, Nothing}[isnothing(a[i]) ? nothing : !isodd(flips>>(i-1)) for i in 1:n]
				@test BP.can_prune(table, a, b) == iseven(count_ones(flips))
			end
		end
		@test BP.TruthTable(all, 8) isa BP.TruthTable
		@test_throws ArgumentError BP.TruthTable(any, -1)
		@test_throws ArgumentError BP.TruthTable(any, 8sizeof(Int))
		# Only the first two leaves are covered. The third must not enter the union.
		p = BP.compose(any, [(any, (1, 2)), (any, (2, 1))], 3)
		@test !p((false, false, true))
		@test_throws ArgumentError BP.compose(any, [(any, (1, 4))], 3)

		# A difference visible in just one high-word assignment forbids pruning.
		for high in 0:3
			table = BP.TruthTable(x->x[1] && x[7] == isodd(high) && x[8] == (high ≥ 2), 8)
			a = (false, false, false, false, false, false, nothing, nothing)
			b = (true, false, false, false, false, false, nothing, nothing)
			@test !BP.can_prune(table, a, b)
		end
	end

	@testset "remapping a composition above the table cutoff" begin
		ids = collect(1:8)
		p = BP.compose(BP.exclusion, ((any, ids), 9), 9)
		ids .= 9
		@test !(p isa BP.TruthTable)
		q = BP.compose(all, ((p, 9:-1:1), 10), 10)
		for row in 0:1023
			x = ntuple(i->isodd(row>>(i-1)), 10)
			@test q(x) == (any(x[2:9]) && !x[1] && x[10])
		end
	end
end

@testset "Compact selectors for a wide composition" begin
	P = Predicates
	ids = Int32.(1:9)
	@test P.compose(all, ids, 9) === all
	p = P.compose(any, ((all, ids[1:8]), ids[9]), 9)
	@test p isa P.ComposedPredicate
	@test p.selectors[2] isa Int32
	@test eltype(p.selectors[1][2]) == Int32
	q = P.compose(all, ((p, reverse(ids)), 10), 10)
	@test q([true; falses(8); true])
	@test !q([true; falses(8); false])
	@test_throws OverflowError P.compose(P.exclusion, [1, 2], Int(typemax(Int32)) + 1)
end
