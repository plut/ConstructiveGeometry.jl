using Test, LinearAlgebra
isdefined(Main,:Projectors) || include(joinpath(@__DIR__,"..","src","Projectors.jl"))
const PR = Projectors
if !isdefined(Main,:FixedPointNumbers)
	if haskey(ENV,"SEGMENTS_FIXEDPOINT_SOURCE")
		include(ENV["SEGMENTS_FIXEDPOINT_SOURCE"])
	else
		using FixedPointNumbers
	end
end

@testset "signed coordinate axes retain the same oriented plane" begin
	n = [3., -2., 1.]
	a = [4., -1., 2.]
	for axis in (1, -2, 3)
		p = PR.Projector(n, a, axis)
		@test p.dir == axis
		u = (2., -3.)
		v = PR.lift(p, u)
		@test PR.project(p, v) == u
		@test dot(n, collect(v)-a) ≈ 0 atol=1e-12
	end
	@test_throws ArgumentError PR.Projector([2., 0., -1.], a, 2)
	@test_throws ArgumentError PR.Projector(n, a, 2)
end

@testset "projector axes and plane round trips" begin
	normals = [[3.,1.,2.],[1.,3.,2.],[1.,2.,3.],[1.,1.,0.],[1.,1.,1.]]
	for n0 in normals, sign in (-1,1)
		n = sign*n0
		anchor = [17.,-9.,23.]
		p = @inferred PR.Projector(n,anchor)
		@test p.dir == PR.main_axis(n)
		for u in ((999.,-999.),(0.,0.),(1.,2.))
			v = @inferred PR.lift(p,u)
			@test PR.project(p,v) == u
			@test abs(dot(n,collect(v)-anchor)) ≤ 1e-10
			@test PR.project2d(p.dir,v) == u
		end
	end
	@test_throws ArgumentError PR.Projector(zeros(3))
	@test_throws ArgumentError PR.Projector(zeros(3),ones(3))
	@test_throws ArgumentError PR.main_axis([NaN,1.,0.])
	@test_throws DimensionMismatch PR.Projector([1.,0.])
	@test_throws ArgumentError PR.project2d(0,(1.,2.,3.))
end

@testset "FixedPoint lift rounds only final coordinates" begin
	for T in (FixedPointNumbers.Fixed{Int64,10},FixedPointNumbers.Fixed{Int64,16})
		p = @inferred PR.Projector(T[3,1,0],zeros(T,3))
		u = (T(999),T(0))
		v = @inferred PR.lift(p,u)
		@test Float64(v[1]) ≈ -333 atol=1e-3
		@test PR.project(p,v) == u
		@test eltype(v) === T
		@test eltype(PR.lift(p,collect(u))) === T
	end
end
