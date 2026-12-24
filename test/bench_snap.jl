using BenchmarkTools, Random, StaticArrays, FixedPointNumbers
include(joinpath(@__DIR__, "..", "src", "SnapRounding.jl"))
const SR = SnapRounding

function bench_snapround(n_segs::Int = 10_000; seed::Int = 42)
    rng = MersenneTwister(seed)
    F = Fixed{Int32, 10} # ~1 µm LSB (1/1024 mm), 100 m = 100,000 units
    ε = SR.PowerOfTwo(Val(-11)) # 2ε = 1 LSB

    # 10,000 segments of length ~2 m inside a 100 m × 100 m box (~2,000 crossings)
    pts = SVector{2, F}[]
    edges = NTuple{2, Int32}[]
    sizehint!(pts, 2n_segs)
    sizehint!(edges, n_segs)

    for k in 1:n_segs
        x0 = rand(rng) * 100_000.0
        y0 = rand(rng) * 100_000.0
        dx = (rand(rng) - 0.5) * 2_000.0
        dy = (rand(rng) - 0.5) * 2_000.0
        push!(pts, SVector(F(x0), F(y0)))
        push!(pts, SVector(F(x0 + dx), F(y0 + dy)))
        push!(edges, (Int32(2k - 1), Int32(2k)))
    end

    println("=== SnapRounding Benchmark ($n_segs Fixed{Int32, 10} segments) ===")
    res = SR.snapround(pts, edges, ε)
    println("Input: $(length(pts)) pts, $(length(edges)) edges -> " *
            "Output: $(length(res.points)) hot pixels, $(length(res.edges)) edges")

	samples = [@timed(SR.snapround(pts, edges, ε)) for _ in 1:5]
	best = minimum(s -> s.time, samples)
	println((milliseconds = 1000best, bytes = minimum(s -> s.bytes, samples)))
end

bench_snapround()
