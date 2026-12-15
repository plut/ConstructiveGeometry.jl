using Random, StaticArrays
include(joinpath(@__DIR__,"..","src","TriangleIntersections.jl"))
if haskey(ENV,"SEGMENTS_FIXEDPOINT_SOURCE")
	include(ENV["SEGMENTS_FIXEDPOINT_SOURCE"])
	using .FixedPointNumbers
else
	using FixedPointNumbers
end
const TI = TriangleIntersections
function workload(::Type{T},n=10000) where{T}
	rng = MersenneTwister(4)
	return [ntuple(_->ntuple(_->ntuple(_->T(rand(rng,-1000000:1000000)/1000),3),3),2) for _ in 1:n]
end
working(t) = map(SVector{3,Float64}, t)
runpairs(work) =
	sum(length(TI.inter(working(a), working(b))) for (a, b) in work)
for T in (Float64,Fixed{Int64,10},Fixed{Int64,16})
	work = workload(T)
	runpairs(work)
	result = [@timed(runpairs(work)) for _ in 1:3]
	r = result[argmin(x.time for x in result)]
	println((type=T,pairs=length(work),points=r.value,milliseconds=1000r.time,bytes=r.bytes))
end
