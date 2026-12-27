using Test, Random
isdefined(Main,:EquivalenceStructures) || include(joinpath(@__DIR__,"..","src","EquivalenceStructures.jl"))
const EQ = EquivalenceStructures

@testset "Generic utilities: uniquesort!, constant_runs, uniquenames" begin
	v = [3, 1, 2, 1, 3, 2, 2]
	@test EQ.uniquesort!(copy(v)) == [1, 2, 3]
	@test EQ.uniquesort!(Int[]) == Int[]
	@test EQ.uniquesort!([-1, 1, -2, 2]; by = abs) == [-1, -2]

	s = sort(v)
	@test collect(EQ.constant_runs(s)) == [1:2, 3:5, 6:7]
	perm = sortperm(v)
	@test collect(EQ.constant_runs(v, perm)) == [1:2, 3:5, 6:7]

	names, idx = EQ.uniquenames(["b", "a", "c", "a", "b"])
	@test names == ["a", "b", "c"]
	@test names[idx] == ["b", "a", "c", "a", "b"]
	names_sub, idx_sub = EQ.uniquenames(Int32, ["b", "a", "c", "a"]; maplen = 2)
	@test names_sub == ["a", "b", "c"]
	@test idx_sub == Int32[2, 1]
	@test_throws AssertionError EQ.uniquenames([1, 2]; maplen = 3)
end

@testset "UnionFind, MinUnionFind & quotient_map" begin
	u = EQ.UnionFind{Int32}(5)
	@test EQ.connect!(u, 1, 2) === u
	@test EQ.connect!(u, 3, 4) === u
	@test EQ.connect!(u, 2, 3) === u
	@test EQ.root(u, 1) == EQ.root(u, 4)
	@test EQ.root(u, 5) == Int32(5)
	@test_throws AssertionError EQ.UnionFind{Int32}(-1)

	mu = EQ.MinUnionFind{Int32}(5)
	EQ.connect!(mu, 4, 2)
	EQ.connect!(mu, 5, 4)
	@test EQ.root(mu, 5) == Int32(2)
	@test EQ.root(mu, 4) == Int32(2)
	@test EQ.root(mu, 1) == Int32(1)
	EQ.compress!(mu)
	@test mu.parent == Int32[1, 2, 3, 2, 2]

	# quotient_map & try_quotient_map
	@test EQ.try_quotient_map(5, Tuple{Int,Int}[]) === (5, nothing)
	@test EQ.quotient_map(5, Tuple{Int,Int}[]) == (5, Int32[1, 2, 3, 4, 5])
	m, vmap = EQ.try_quotient_map(6, [(5, 2), (4, 5)])
	@test m == 4
	@test vmap == Int32[1, 2, 3, 2, 2, 4]
end

@testset "LevelStructure & potential integration" begin
	u = EQ.LevelStructure{UInt32,Int16}(3)
	@test_throws InexactError EQ.connect!(u, 1, 2, 40000)
	@test EQ.root(u, 2) === UInt32(2)
	@test EQ.connect!(u, 1, 2, -3) === u
	@test EQ.root_level(u, 2) === (UInt32(1), Int16(-3))

	rng = MersenneTwister(1947)
	for n in (0, 1, 2, 50, 300)
		lu = EQ.LevelStructure{Int32,Int}(n)
		heights = rand(rng, -100:100, n)
		order = randperm(rng, n)
		for k in 2:n
			i, j = order[k], order[rand(rng, 1:k-1)]
			@test EQ.connect!(lu, j, i, heights[i] - heights[j]) === lu
		end
		for i in 1:n
			_, di = EQ.root_level(lu, i)
			_, d1 = EQ.root_level(lu, 1)
			@test di - d1 == heights[i] - heights[1]
		end
		EQ.compress!(lu)
		for i in 1:n
			r = lu.parent[i]
			@test lu.parent[r] == r
			@test lu.level[i] == heights[i] - heights[r]
		end
	end

	lu4 = EQ.LevelStructure{Int32,Int}(4)
	EQ.connect!(lu4, 1, 2, 3)
	EQ.connect!(lu4, 3, 4, -2)
	@test EQ.connect!(lu4, 2, 3, 4) === lu4
	@test EQ.connect!(lu4, 1, 4, 5) === lu4
	@test_throws ArgumentError EQ.connect!(lu4, 1, 4, 6)
end
