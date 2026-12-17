using Test, Random
isdefined(Main,:EquivalenceStructures) || include(joinpath(@__DIR__,"..","src","EquivalenceStructures.jl"))
const EQ = EquivalenceStructures


@testset "Index and level types" begin
	u = EQ.LevelStructure{UInt32,Int16}(3)
	@test_throws InexactError EQ.connect!(u, 1, 2, 40000)
	@test EQ.root(u, 2) === UInt32(2)
	@test EQ.connect!(u, 1, 2, -3) === u
	@test EQ.root_and_level(u, 2) === (UInt32(1), Int16(-3))
	s = EQ.equivalence_structure(Int32, [("x", "y")])
	@test eltype(EQ.representatives(s)) == Pair{String,String}
	@test_throws AssertionError EQ.uniquenames([1, 2]; maplen=3)
end

@testset "equivalence classes and isolated elements" begin
	s = EQ.equivalence_structure(5,[(1,2),(3,4),(2,3)])
	@test EQ.equivalent(s,1,4)
	@test !EQ.equivalent(s,1,5)
@test !EQ.equivalent(s,7,8)
	@test EQ.class(s,2) == [1,2,3,4]
	@test EQ.representative(s,4) == 1
	@test collect(pairs(EQ.representatives(s))) == [1=>1,2=>1,3=>1,4=>1,5=>5]
	@test collect(EQ.classes(EQ.equivalence_structure(3,Tuple{Int,Int}[]))) == [[1],[2],[3]]
	@test collect(EQ.classes(EQ.equivalence_structure(0,Tuple{Int,Int}[]))) == Vector{Int}[]
	@test EQ.lowest_representatives([(2,3),(1,2)],1:4) == [1,1,1,4]
@test EQ.lowest_representatives([(4,5),(3,4),(2,3),(1,2)],1:5) == ones(Int,5)
	pairs_once = Iterators.Stateful([("c","b"),("a","b"),("x","y")])
	@test EQ.lowest_representatives(pairs_once) ==
	(["a","b","c","x","y"],["a","a","a","x","x"])
	@test EQ.lowest_representatives([(1,1.5),(2,2.25)]) ==
([1,1.5,2,2.25],[1,1,2,2])
 # Class IDs follow the forest roots, including when the root is not the least member.
	@test collect(EQ.classes(EQ.equivalence_structure(5,[(4,1),(2,3)]))) == [[2,3],[1,4],[5]]
	s = EQ.equivalence_structure([("c","b"),("a","b"),("x","y")])
	@test EQ.class(s,"b") == ["a","b","c"]
	@test EQ.representative(s,"y") == "x"
	@test_throws KeyError EQ.class(s,"absent")
	s = EQ.equivalence_structure([(-0.,NaN),(NaN,-0.),(0.,0.)])
	@test isequal(EQ.elements(s), [-0.,0.,NaN])
	@test isequal(EQ.class(s,NaN), [-0.,NaN])
	@test !EQ.equivalent(s,-0.,0.)
	u = EQ.UnionFind(3)
	@test EQ.connect!(u,1,2) === u
	@test EQ.connect!(u,1,2) === u
	@test_throws AssertionError EQ.UnionFind(-1)
end
@testset "weighted equivalence and normalization" begin
	rng = MersenneTwister(1947)
	for n in (0,1,2,50,300)
	u = EQ.LevelStructure(n)
	heights = rand(rng,-100:100,n)
order = randperm(rng,n)
	for k in 2:n
	i,j = order[k],order[rand(rng,1:k-1)]
	@test EQ.connect!(u,j,i,heights[i]-heights[j]) === u
	end
	for i in 1:n
	_,di = EQ.root_and_level(u,i)
_,d1 = EQ.root_and_level(u,1)
	@test di-d1 == heights[i]-heights[1]
	end
	EQ.root!(u)
	@test u.level == (isempty(heights) ? Int[] : heights.-minimum(heights))
@test isempty(heights) || all(==(findfirst(==(minimum(heights)),heights)),u.parent)
	@test EQ.root!(u) === u
	end
	u = EQ.LevelStructure(4)
	EQ.connect!(u,1,2,3); EQ.connect!(u,3,4,-2)
	EQ.root!(u)
	@test EQ.connect!(u,2,3,4) === u
	EQ.root!(u)
	@test u.level == [0,3,7,5]
	@test EQ.connect!(u,1,4,5) === u
@test_throws ArgumentError EQ.connect!(u,1,4,6)
end

