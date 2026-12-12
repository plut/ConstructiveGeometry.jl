using BenchmarkTools, Random, StaticArrays, ProfileView
include(joinpath(@__DIR__, "..", "src", "SpatialSorting.jl"))
const SS = SpatialSorting

function run_benchmarks(n::Int = 50_000, dim::Int = 2)
    rng = MersenneTwister(42)
    # Small boxes (~1/√n width) so expected overlaps stay O(1) per box,
    # matching typical segment/pixel densities in snap-rounding.
    scale = 1000.0
    width = scale / sqrt(n)
    boxes = [
        let p = SVector{dim}(ntuple(_ -> rand(rng) * scale, dim))
            SS.Box(p, p .+ SVector{dim}(ntuple(_ -> rand(rng) * width, dim)))
        end for _ in 1:n
    ]

    println("=== SpatialSorting Benchmarks (n = $n, dim = $dim) ===")

    # 1. Tree construction: materialized Vector vs. lazy generator
    print("1a. tree(Vector{Box}):        ")
    @btime SS.tree($boxes)

    print("1b. tree(lazy generator):     ")
    @btime SS.tree((b for b in $boxes))

    t = SS.tree(boxes)
    stack = sizehint!(NTuple{2, Int}[], 128)
    q = boxes[1]

    # 2. Single-box search via `bonsai` (should be 0 bytes allocated!)
    print("2.  search(t, q; stack):      ")
    @btime begin
        c = 0
        for i in SS.search($t, $q; stack = $stack)
            c += i
        end
        c
    end

    # 3. Self-intersections (should be 0 bytes allocated!)
    print("3.  intersections(t; stack):  ")
    @btime begin
        c = 0
        for (i, j) in SS.intersections($t; stack = $stack)
            c += i + j
        end
        c
    end

    # 4. Dual-tree intersections (e.g. segments vs. hot pixels, 0 bytes allocated!)
    t2 = SS.tree(boxes[1:2:end])
    print("4.  intersections(t, t2):     ")
    @btime begin
        c = 0
        for (i, j) in SS.intersections($t, $t2; stack = $stack)
            c += i + j
        end
        c
    end
end
using Profile, ProfileView, Random, StaticArrays

function make_boxes(n::Int; dim::Int = 2, density::Float64 = 2.0, seed::Int = 42)
    rng = MersenneTwister(seed)
    scale = 10_000.0
    # `density` controls average neighbors per box (~density^2)
    width = density * scale / sqrt(n)
    return [
        let p = SVector{dim}(ntuple(_ -> rand(rng) * scale, dim))
            SS.Box(p, p .+ SVector{dim}(ntuple(_ -> rand(rng) * width, dim)))
        end for _ in 1:n
    ]
end

# 1. Profile tree construction on 500,000 boxes
function profile_build(n::Int = 500_000; reps::Int = 5)
    boxes = make_boxes(n)
    SS.tree(boxes) # warm-up compilation
    Profile.clear()
    @profile for _ in 1:reps
        SS.tree(boxes)
    end
    ProfileView.view()
end

# 2. Profile self-intersection & dual-tree traversal on 500,000 boxes
function profile_intersections(n::Int = 500_000; reps::Int = 20)
    boxes1 = make_boxes(n; seed = 1)
    boxes2 = make_boxes(n; seed = 2)
    t1 = SS.tree(boxes1)
    t2 = SS.tree(boxes2)
    stack = sizehint!(NTuple{2, Int}[], 256)

    # Warm-up compilation
    for _ in SS.intersections(t1; stack) end
    for _ in SS.intersections(t1, t2; stack) end

    Profile.clear()
    @profile for _ in 1:reps
        c = 0
        for (i, j) in SS.intersections(t1; stack)
            c += i + j
        end
        for (i, j) in SS.intersections(t1, t2; stack)
            c += i + j
        end
    end
    ProfileView.view()
end
