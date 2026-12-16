# From the project root, after instantiation:
# OPENBLAS_NUM_THREADS=1 julia --threads=1,0 --gcthreads=1 --startup-file=no --project=. benchmark/review-kernels.jl
# Add --llvm to print the optimized LLVM IR of both determinant expressions.
using InteractiveUtils, LinearAlgebra, Printf, Random, StaticArrays
include(joinpath(@__DIR__, "..", "src", "BasicGeometry.jl"))
import .BasicGeometry: assert_finite, convex_hull_list, orient2, pointkey

const Point2 = SVector{2,Float64}
const SAMPLES = 15
const SEED = 1204

# All rays from an extreme hull vertex fit in an open semicircle, except for
# the zero vector. Choose the most clockwise one, breaking ties by distance
# and then by first original index (the public hull contract).
@inline function next_candidate(points, origin, best, candidate)
    a, q = points[origin], points[candidate]
    q == a && return best
    best == 0 && return candidate
    b = points[best]
    q == b && return min(best, candidate)
    d = orient2(a, b, q)
    if iszero(d)
        db, dq = sum(abs2, b - a), sum(abs2, q - a)
        return (dq > db || (dq == db && candidate < best)) ? candidate : best
    end
    return d < 0 ? candidate : best
end

function first_vertex(points)
    argmin(i -> pointkey(points[i]), eachindex(points))
end

# Independent O(n*h) gift-wrapping oracle. Its simple full scan also gives
# an output-sensitive comparison that has no subhull construction overhead.
function jarvis_hull(points)
    all(p -> assert_finite(p, 2), points)
    isempty(points) && return Int[]
    start = first_vertex(points)
    hull = [start]
    while true
        best = 0
        for i in eachindex(points)
            best = next_candidate(points, hull[end], best, i)
        end
        (best == 0 || best == start) && return hull
        push!(hull, best)
        length(hull) <= length(points) || error("gift wrapping did not close")
    end
end

function subhull_chains(points, indices)
    hull = convex_hull_list(view(points, indices))
    hull .+= first(indices) - 1
    right = argmax(i -> pointkey(points[hull[i]]), eachindex(hull))
    push!(hull, first(hull))
    return (lower=view(hull, 1:right), upper=view(hull, right:length(hull)))
end

# For a supporting ray pointing right, all group points are above its line:
# it touches the lower chain and minimizes (qy - py)/(qx - px) over qx > px.
# Along the lower chain the edge slopes increase. Once consecutive ray slopes
# start increasing, all following slopes increase. Binary-search this minimum
# without divisions, taking the farther of two collinear points. A half-turn
# gives the same search on the upper chain when the ray points left.
function chain_candidate(points, origin, chain, rightgoing)
    p = points[origin]
    lo, hi = 1, length(chain) + 1
    while lo < hi
        mid = (lo + hi) >>> 1
        x = points[chain[mid]][1]
        forward = rightgoing ? x > p[1] : x < p[1]
        if forward
            hi = mid
        else
            lo = mid + 1
        end
    end
    hi = length(chain)
    lo > hi && return 0
    while lo < hi
        mid = (lo + hi) >>> 1
        if orient2(p, points[chain[mid]], points[chain[mid + 1]]) <= 0
            lo = mid + 1
        else
            hi = mid
        end
    end
    return chain[lo]
end

# Chan's algorithm. A stage builds size-m subhulls and wraps at most m
# times, with O(log m) tangent queries per subhull. Squaring m bounds total
# work by O(n log(h+1)), where h is the final number of extreme vertices.
# T. M. Chan, Discrete & Computational Geometry 16 (1996), 361–368,
# https://doi.org/10.1007/BF02712873
function chan_hull(points)
    n = length(points)
    n == 0 && return Int[]
    start = first_vertex(points)
    m = min(4, n)
    while true
        groups = [subhull_chains(points, ids) for ids in Iterators.partition(1:n, m)]
        hull = [start]
        for _ in 1:m
            p = hull[end]
            best = 0
            for (; lower, upper) in groups
                # Downward/upward supporting verticals touch the respective
                # lexicographic extrema. These also handle one-point groups.
                for i in (first(lower), last(lower),
                          chain_candidate(points, p, lower, true),
                          chain_candidate(points, p, upper, false))
                    i == 0 || (best = next_candidate(points, p, best, i))
                end
            end
            (best == 0 || best == start) && return hull
            push!(hull, best)
        end
        m == n && error("Chan wrapping did not close")
        # This benchmark only uses n <= 1000.
        m = min(m*m, n)
    end
end

function check_hulls(points)
    expected = jarvis_hull(points)
    # All three routines promise the same first vertex, winding, duplicate
    # representative and omitted collinear points. Compare full index cycles.
    @assert convex_hull_list(points) == expected
    @assert chan_hull(points) == expected
    for T in (Int32, UInt32)
        actual = convex_hull_list(points, T)
        @assert eltype(actual) === T && actual == expected
    end
    return length(expected)
end

function hull_cases(rng, n)
    cloud = [Point2(rand(rng), rand(rng)) for _ in 1:n]
    circle = shuffle(rng, [Point2(cospi(2i/n), sinpi(2i/n)) for i in 1:n])
    square = vcat(Point2[(0,0), (1,0), (1,1), (0,1)], cloud[5:end])
    shuffle!(rng, square)
    return ((:cloud, cloud), (:circle, circle), (:square, square))
end

# Single warmed calls; the median is insensitive to an occasional preemption.
# Input construction and correctness checks are outside the timed call.
function sample(f::F, args::Vararg{Any,N}) where {F,N}
    f(args...)
    GC.gc(false)
    trials = map(1:SAMPLES) do _
        measurement = @timed Base.donotdelete(f(args...))
        (time=measurement.time * 1.0e9, bytes=measurement.bytes,
         allocations=Base.gc_alloc_count(measurement.gcstats))
    end
    return sort!(trials; by=x -> x.time)[cld(SAMPLES, 2)]
end

function benchmark_hulls()
    rng = Xoshiro(SEED)
    # Integer grids exercise ties, duplicate extreme IDs and vertical edges.
    for points in (Point2[], fill(Point2(2, 1), 11),
                   Point2[(0.0,1.0), (-0.0,1.0), (0.0,0.0), (1.0,0.0)],
                   [Point2(0, i % 7) for i in 1:55],
                   [Point2(i % 7, 2*(i % 7)) for i in 1:55])
        check_hulls(points)
    end
    for n in 1:100
        check_hulls([Point2(rand(rng, -5:5), rand(rng, -5:5)) for _ in 1:n])
    end
    println("hull input n h algorithm us bytes allocations")
    for n in (32, 250, 1000), (label, points) in hull_cases(rng, n)
        h = check_hulls(points)
        for (name, f, args) in ((:Andrew_Int, convex_hull_list, (points,)),
                                (:Andrew_Int32, convex_hull_list, (points, Int32)),
                                (:Andrew_UInt32, convex_hull_list, (points, UInt32)),
                                (:Chan, chan_hull, (points,)),
                                (:Jarvis, jarvis_hull, (points,)))
            t = sample(f, args...)
            @printf("hull %s %d %d %s %.2f %d %d\n",
                    label, n, h, name, t.time/1000, t.bytes, t.allocations)
        end
    end
end

function cycle_length(perm::Vector{T}) where {T<:Integer}
    i = one(T)
    steps = 0
    while true
        i = @inbounds perm[i]
        steps += 1
        i == one(T) && return steps
    end
end

function benchmark_cycles()
    rng = Xoshiro(SEED)
    @assert cycle_length([2, 3, 1, 4]) == 3 && cycle_length([1, 3, 2]) == 1
    println("permutation n type cycle_length ns_per_step array_bytes allocated_bytes allocations")
    for n in (10_000, 1_000_000)
        perm = sortperm(rand(rng, n))
        expected = cycle_length(perm)
        for T in (Int32, UInt32, Int64)
            compact = T.(perm)
            @assert cycle_length(compact) == expected
            t = sample(cycle_length, compact)
            @printf("permutation %d %s %d %.3f %d %d %d\n",
                    n, T, expected, t.time/expected, sizeof(compact), t.bytes, t.allocations)
        end
    end
end

static_det(u, v) = det(hcat(u, v))
scalar_det(u, v) = u[1]*v[2] - u[2]*v[1]

function sum_determinants(f::F, us, vs) where {F}
    result = 0.0
    for i in eachindex(us, vs)
        result += f(us[i], vs[i])
    end
    return result
end

function benchmark_determinants()
    rng = Xoshiro(SEED)
    n = 8192
    us, vs = ([Point2(rand(rng), rand(rng)) for _ in 1:n] for _ in 1:2)
    @assert hcat(us[1], vs[1]) isa SMatrix{2,2,Float64,4}
    @assert all(static_det(us[i], vs[i]) == scalar_det(us[i], vs[i]) for i in 1:n)
    println("det expression pairs ns_per_pair allocated_bytes allocations")
    for f in (static_det, scalar_det)
        t = sample(sum_determinants, f, us, vs)
        @printf("det %s %d %.3f %d %d\n", f, n, t.time/n, t.bytes, t.allocations)
        if "--llvm" in ARGS
            code_llvm(stdout, f, (Point2, Point2); debuginfo=:none)
        end
    end
end

function main()
    @assert Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    println("Julia $VERSION, StaticArrays $(pkgversion(StaticArrays)), $(Sys.cpu_info()[1].model), ",
            "$(Threads.nthreads()) Julia thread, $(BLAS.get_num_threads()) BLAS thread, ",
            "median of $SAMPLES warmed calls, seed $SEED")
    benchmark_hulls()
    benchmark_cycles()
    benchmark_determinants()
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
