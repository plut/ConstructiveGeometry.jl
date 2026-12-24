using Test, Random
include(joinpath(@__DIR__,"..","src","SpatialSorting.jl"))
const SS = SpatialSorting

overlap(a,b) = all(a.min .≤ b.max) && all(b.min .≤ a.max) &&
	all(a.min .≤ a.max) && all(b.min .≤ b.max)
brutepairs(boxes) = Set(
	(i,j) for i in eachindex(boxes) for j in i+1:length(boxes)
	if overlap(boxes[i],boxes[j]))

@testset "empty and singleton spatial trees" begin
	b = SS.Box([0.0,0.0],[1.0,1.0])
	for boxes in (typeof(b)[],[b])
		t = SS.tree(boxes)
		@test collect(SS.search(t,b)) == collect(eachindex(boxes))
		@test isempty(SS.intersections(boxes))
	end
end

@testset "spatial queries agree with exhaustive boxes" begin
	rng = MersenneTwister(712)
	for n in (2,3,4,5,7,8,9,16,31,64), dim in (2,3)
		boxes = [let p=rand(rng,-10:10,dim); SS.Box(p,p.+rand(rng,0:5,dim)); end for _ in 1:n]
#  		println("boxes = $boxes")
		t = @inferred SS.tree(boxes)
		for i in 1:(SpatialSorting.nleaves(t) - 1)
			@test t.box[2i] ⊆ t.box[i]
			@test t.box[2i + 1] ⊆ t.box[i]
		end
		@test Set(SS.intersections(boxes)) == brutepairs(boxes)
		found,stack = Int[99],Int[99]
		for _ in 1:10
			p = rand(rng,-10:10,dim)
			q = SS.Box(p,p.+rand(rng,0:4,dim))
			want = Set(i for i in eachindex(boxes) if overlap(boxes[i],q))
			@test Set(@inferred SS.search(t,q)) == want
#  			@test SS.search!(found,t,q,stack) === found
#  			@test Set(found) == want
#  			@test isempty(stack)
		end
	end
end

@testset "point inclusion and duplicate tolerance" begin
	boxes = [SS.Box([0.0,0.0],[1.0,1.0]),SS.Box([3.0,3.0],[4.0,4.0])]
	@test Set(SS.inclusions([[0.5,0.5]],boxes,0.0)) == Set([(1,1)])
	p = [[-0.125,0.5],[1.125,0.5],[0.5,1.25],[3.5,3.5]]
	@test Set(SS.inclusions(p,boxes,0.125)) == Set([(1,1),(2,1),(4,2)])
	@test isempty(SS.inclusions(p,SS.Box{Vector{Float64}}[],0.0))
	@test isempty(SS.inclusions(Vector{Float64}[],boxes,0.0))
	@test Set(SS.duplicates([[0.,0.],[0.125,0.125],[0.25,0.]],0.125)) ==
		Set([(1,2),(2,3)])
	@test isempty(SS.duplicates([[0.,0.]],0.0))
#  	@test_throws ArgumentError SS.duplicates(p,-0.1)
#  	@test_throws ArgumentError SS.inclusions(p,boxes,-0.1)
	@test !SS.intersects(SS.Box([2.,2.],[1.,1.]),boxes[1])
end

@testset "tolerance need not have the coordinate type" begin
	@test collect(SS.duplicates([[0,0],[1,0]],0.6)) == Tuple{Int,Int}[]
	@test collect(SS.inclusions([[0,0]],[SS.Box([1,0],[2,1])],0.6)) ==
		Tuple{Int,Int}[]
	if haskey(ENV,"SEGMENTS_FIXEDPOINT_SOURCE")
		isdefined(Main,:FixedPointNumbers) || include(ENV["SEGMENTS_FIXEDPOINT_SOURCE"])
		T = FixedPointNumbers.Fixed{Int64,10}
		@test isempty(SS.duplicates([T[0,0],T[eps(T),0]],0.0006))
		@test collect(SS.duplicates([T[0,0],T[eps(T),0]],0.001)) == [(1,2)]
	end
end


@testset "Typed search with reused traversal buffers" begin
       points = [[i, i] for i in 1:8]
       boxes = [SS.Box(p, p) for p in points]
       query = SS.Box([2, 1], [6, 8])
       for J in (Int32, Int64)
               tree = SS.tree(J, boxes)
               found, todo = J[17], Int[99]
               @test SS.search!(found, tree, query, todo) === found
               @test found == collect(SS.search(tree, query))
               @test isempty(todo)
               @test isempty(SS.search!(found, tree, SS.Box([0, 0], [0, 0]), todo))
       end
       @test_throws BasicGeometry.Verification.PredicateError SS.duplicates(points, -1.)
end
