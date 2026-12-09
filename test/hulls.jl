using Test, Random
isdefined(Main, :SpatialSorting) || include(joinpath(@__DIR__, "..", "src",
	"SpatialSorting.jl"))
isdefined(Main, :PlanarGeometry) || include(joinpath(@__DIR__, "..", "src",
	"PlanarGeometry.jl"))
const PG = PlanarGeometry
@testset "Planar hull: indices and degeneracies" begin
	@test PG.convex_hull_list(NTuple{2,Float64}[]) == Int[]
	@test PG.convex_hull_list([(1., 2.)]) == [1]
	@test PG.convex_hull_list([(1., 2.), (1., 2.)]) == [1]
	@test PG.convex_hull_list([(0.,0.),(1.,0.),(2.,0.),(1.,0.)]) == [1,3]
	p = [(1.,1.),(0.,1.),(0.,0.),(1.,0.),(0.5,0.5),(0.,0.)]
	@test PG.convex_hull_list(p) == [3,4,1,2]
	@test PG.convex_hull_list([(0.,0.),(1000.,0.),(1000.,.001)]) == [1,2,3]
	rng = MersenneTwister(1)
	for _ in 1:200
		p = [Tuple(rand(rng,-1000:1000,2)) for _ in 1:50]
		h = @inferred PG.convex_hull_list(p)
		@test length(h) ≥ 3
		@test all(PG.orient2(p[h[i]],p[h[mod1(i+1,length(h))]],q) ≥ 0
			for i in eachindex(h) for q in p)
	end
end
@testset "convex face orientation and planar loop nesting" begin
	p = [(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.),(.5,.5,0.)]
	for sign in (-1,1)
		f = PG.triangulate_convex_face(p;direction=(0.,0.,sign))
		@test length(f) == 2
		@test all(sign*PG.orient2(p[a],p[b],p[c]) > 0 for (a,b,c) in f)
		q = p[[1,2,3]]
		@test all(sign*PG.orient2(q[a],q[b],q[c]) > 0
		 for (a,b,c) in PG.triangulate_convex_face(q;direction=(0.,0.,sign)))
	end
	@test isempty(PG.triangulate_convex_face([(0.,0.,0.),(1.,0.,0.),(2.,0.,0.)]))
	@test PG.triangulate_convex_face(p;direction=(0.,0.,1.)) == [(1,2,3),(1,3,4)]
	loops = [[(r,r),(-r,r),(-r,-r),(r,-r)] for r in (10.,1.,5.)]
	@test PG.loop_hierarchy(loops) == [0,3,1]
	# ,depth=[0,2,1])
	@test PG.point_in_loop((0.,0.),loops[1]) == 1
	@test PG.point_in_loop((10.,0.),loops[1]) == 0
	@test PG.point_in_loop((11.,0.),loops[1]) == -1
	@test PG.signed_area(loops[1]) == 800.
	@test PG.signed_area(reverse(loops[1])) == -800.
end
