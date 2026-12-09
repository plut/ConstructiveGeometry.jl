using Test, Random
include(joinpath(@__DIR__, "..", "src", "ImplicitTreaps.jl"))
using .ImplicitTreaps

@testset "treap edits and monotone searches" begin
	# Catch stale subtree sizes, incorrect split boundaries, and lost elements.
	s = ImplicitTreap{Int}()
	v = Int[]
	rng = MersenneTwister(193)
	for k in 1:2000
		i = rand(rng, 1:length(v)+1)
		j = rand(rng, i-1:length(v))
		items = rand(rng, -20:20, rand(rng, 0:8))
		splice!(s, i:j, items); splice!(v, i:j, items)
		@test collect(s) == v
		@test length(s) == length(v)
		if !isempty(v)
			i = rand(rng, eachindex(v))
			@test s[i] == v[i]
			s[i] = v[i] = rand(rng, -100:100)
		end
		# check for node leaks:
		@test length(s.free) + length(s) == length(s.nodes)
	end
	empty!(s)
	@test isempty(s)
	@test_throws BoundsError s[1]
	@test_throws BoundsError splice!(s, 2:1, [1])
	for x in [1, 2, 2, 2, 4, 7]
		push!(s, x)
	end
	for x in 0:8
		@test ImplicitTreaps.searchrange(s, y -> cmp(y, x)) == searchsorted(collect(s), x)
	end
	@test (@inferred ImplicitTreaps.searchrange(s, y -> cmp(y, 2))) == 2:4
	@test (@inferred s[3]) == 2
	@inferred splice!(s, 2:4, [2, 3])
	@test s == collect(s)
	@test collect(s) == [1, 2, 3, 4, 7]
	insert!(s, 3, 9)
	deleteat!(s, 2)
	@test collect(s) == [1, 9, 3, 4, 7]
end

@testset "search costs and changing geometric order" begin
	# A range search must traverse the tree, not materialize or scan the list.
	s = ImplicitTreap(collect(1:8192))
	calls = Ref(0)
	r = ImplicitTreaps.searchrange(s, x -> (calls[] += 1; cmp(x, 4321)))
	@test r == 4321:4321
	@test calls[] < 100
	# Store segment IDs; the caller changes the geometry and splices crossings.
	status = ImplicitTreap([1, 2, 3])
	heights = [-1, 0, 1]
	@test ImplicitTreaps.searchrange(status, i -> sign(heights[i])) == 2:2
	splice!(status, 1:2, [2, 1])
	heights .= [0, -1, 1]
	@test ImplicitTreaps.searchrange(status, i -> sign(heights[i])) == 2:2
	@test collect(status) == [2, 1, 3]
end
