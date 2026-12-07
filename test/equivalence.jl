using Test, Random
isdefined(@__MODULE__, :EquivalenceStructures) ||
	include(joinpath(@__DIR__, "..", "src", "EquivalenceStructures.jl"))
const EQ = EquivalenceStructures

@testset "transitive pairs and least representatives" begin
	relation = [("d", "c"), ("a", "d"), ("c", "a"), ("e", "b")]
	labels = ["a", "b", "c", "d", "e", "f"]
	least = ["a", "b", "a", "a", "b", "f"]
	@test EQ.lowest_representatives(relation, labels; transitive=true) == least
	@test EQ.lowest_representatives(Iterators.Stateful(relation);
		transitive=true) == (labels[1:5], least[1:5])
	@test EQ.lowest_representatives(Tuple{Int,Int}[], 1:3;
		transitive=true) == [1, 2, 3]
	@test_throws KeyError EQ.lowest_representatives(
		[(1, 4)], 1:3; transitive=true)
	@test_throws ArgumentError EQ.lowest_representatives([], [3, 1, 2])
end

module EquivalenceClient
using ..EquivalenceStructures
partition() = classes(equivalence_structure(3, [(3, 1)]))
end

@testset "equivalence operations used by meshes" begin
	@test collect(EquivalenceClient.partition()) == [[2], [1, 3]]
	s = EQ.equivalence_structure(UInt32(3), [(3, 1)])
	@test EQ.class_idx(s, 1) == EQ.class_index(s, 3)
	u = EQ.UnionFind(UInt32(3))
	@test union!(u, 3, 1) === u
	@test EQ.root(u, 1) === UInt32(3)
	levels = EQ.LevelStructure{UInt32,Int16}(3)
	@test eltype(levels) == UInt32
	@test_throws InexactError EQ.connect!(levels, 1, 2, 40000)
	@test EQ.root(levels, 2) === UInt32(2)
	@test EQ.connect!(levels, 1, 2, -3) === levels
	@test EQ.root_and_level(levels, 2) === (UInt32(1), Int16(-3))
end

@testset "flat relation consumed once" begin
	flat = Iterators.Stateful([3, 1, 2, 4])
	s = EQ.equivalence_structure_flat(4, flat)
	@test collect(EQ.classes(s)) == [[2, 4], [1, 3]]
	@test isempty(flat)
	@test_throws ArgumentError EQ.equivalence_structure_flat(
		4, Iterators.Stateful([3, 1, 2]))
end

@testset "equivalence classes and isolated elements" begin
	s = EQ.equivalence_structure(5, [(1, 2), (3, 4), (2, 3)])
	@test EQ.equivalent(s, 1, 4)
	@test !EQ.equivalent(s, 1, 5)
	@test !EQ.equivalent(s, 7, 8)
	@test EQ.class(s, 2) == [1, 2, 3, 4]
	@test EQ.representative(s, 4) == 1
	@test collect(pairs(EQ.representatives(s))) ==
		[1=>1, 2=>1, 3=>1, 4=>1, 5=>5]
	no_pairs = Tuple{Int,Int}[]
	@test collect(EQ.classes(EQ.equivalence_structure(3, no_pairs))) ==
		[[1], [2], [3]]
	@test isempty(collect(EQ.classes(EQ.equivalence_structure(0, no_pairs))))
	@test EQ.lowest_representatives([(2, 3), (1, 2)], 1:4) == [1, 1, 1, 4]
	chain = [(4, 5), (3, 4), (2, 3), (1, 2)]
	@test EQ.lowest_representatives(chain, 1:5) == ones(Int, 5)
	pairs_once = Iterators.Stateful([("c", "b"), ("a", "b"), ("x", "y")])
	@test EQ.lowest_representatives(pairs_once) ==
		(["a", "b", "c", "x", "y"], ["a", "a", "a", "x", "x"])
	@test EQ.lowest_representatives([(1, 1.5), (2, 2.25)]) ==
		([1, 1.5, 2, 2.25], [1, 1, 2, 2])
	# Class IDs follow the roots, even if a root is not the least member.
	s = EQ.equivalence_structure(5, [(4, 1), (2, 3)])
	@test collect(EQ.classes(s)) == [[2, 3], [1, 4], [5]]
	s = EQ.equivalence_structure([("c", "b"), ("a", "b"), ("x", "y")])
	@test EQ.class(s, "b") == ["a", "b", "c"]
	@test EQ.representative(s, "y") == "x"
	@test_throws KeyError EQ.class(s, "absent")
	s = EQ.equivalence_structure([(-0., NaN), (NaN, -0.), (0., 0.)])
	@test isequal(EQ.elements(s), [-0., 0., NaN])
	@test isequal(EQ.class(s, NaN), [-0., NaN])
	@test !EQ.equivalent(s, -0., 0.)
	u = EQ.UnionFind(3)
	@test EQ.connect!(u, 1, 2) === u
	@test EQ.connect!(u, 1, 2) === u
	@test_throws AssertionError EQ.UnionFind(-1)
	@test_throws ArgumentError EQ.equivalence_structure_flat(3, [1, 2, 3])
end

@testset "weighted equivalence and normalization" begin
	rng = MersenneTwister(1947)
	for n in (0, 1, 2, 50, 300)
		u = EQ.LevelStructure(n)
		heights = rand(rng, -100:100, n)
		order = randperm(rng, n)
		for k in 2:n
			i, j = order[k], order[rand(rng, 1:k-1)]
			@test EQ.connect!(u, j, i, heights[i]-heights[j]) === u
		end
		for i in 1:n
			_, di = EQ.root_and_level(u, i)
			_, d1 = EQ.root_and_level(u, 1)
			@test di-d1 == heights[i]-heights[1]
		end
		EQ.root!(u)
		if isempty(heights)
			@test isempty(u.level)
		else
			lowest = minimum(heights)
			@test u.level == heights .- lowest
			@test all(==(findfirst(==(lowest), heights)), u.parent)
		end
		@test EQ.root!(u) === u
	end
	u = EQ.LevelStructure(4)
	EQ.connect!(u, 1, 2, 3)
	EQ.connect!(u, 3, 4, -2)
	EQ.root!(u)
	@test EQ.connect!(u, 2, 3, 4) === u
	EQ.root!(u)
	@test u.level == [0, 3, 7, 5]
	@test EQ.connect!(u, 1, 4, 5) === u
	@test_throws ArgumentError EQ.connect!(u, 1, 4, 6)
end
