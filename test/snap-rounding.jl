using Test, StaticArrays, FixedPointNumbers
include(joinpath(@__DIR__, "..", "src", "SnapRounding.jl"))
const SR = SnapRounding

@testset "Powers of two as grid spacings" begin
	Two = BasicGeometry.Two
	@test Two^-16 isa BasicGeometry.PowerOfTwo
	@test log2(Two^-16) == -16
	@test Float32(Two^-16) === 1f0/65536
		@test Float64(Two^-16) === 1/65536
	@test Fixed{Int64,16}(Two^-16) == eps(Fixed{Int64,16})
		@test SR.snap(.125, Two^-4) == 1
end

@testset "Snap and Unsnap Round-Trip (PowerOfTwo)" begin
    ε = SR.PowerOfTwo(Val(-4)) # 2ε = 2^-3 = 0.125
    @test SR.snap(0.0, ε) == 0
    @test SR.snap(0.125, ε) == 1
    @test SR.snap(-0.25, ε) == -2
    @test SR.unsnap(Float64, 3, ε) == 0.375
    @test SR.unsnap(Float64, -2, ε) == -0.25
end

@testset "Pixel Containment & Half-Open Boundary" begin
    pix = SR.Pixel(SVector(0, 0), 1) # [-1, 1) × [-1, 1)
    @test SVector(0, 0) ∈ pix
    @test SVector(-1, -1) ∈ pix   # closed bottom-left
    @test !(SVector(1, 0) ∈ pix) # open right
    @test !(SVector(0, 1) ∈ pix) # open top
    @test !(SVector(1, 1) ∈ pix) # open top-right
end

@testset "Segment × Pixel SAT Intersection" begin
    pix = SR.Pixel(SVector(0, 0), 1) # [-1, 1) × [-1, 1)

    # Interior pass-through & disjoint
    @test SR.intersects(SR.Segment(SVector(-2, 0), SVector(2, 0)), pix)
    @test !SR.intersects(SR.Segment(SVector(-2, 2), SVector(2, 2)), pix)

    # Grazing corners of [-1, 1) × [-1, 1):
    # Only bottom-left corner (-1, -1) is closed; the other 3 corners are open!
    @test SR.intersects(SR.Segment(SVector(-2, 0), SVector(0, -2)), pix)   # grazes (-1, -1) -> true
    @test !SR.intersects(SR.Segment(SVector(0, 2), SVector(2, 0)), pix)    # grazes (1, 1)   -> false
    @test !SR.intersects(SR.Segment(SVector(0, -2), SVector(2, 0)), pix)   # grazes (1, -1)  -> false
    @test !SR.intersects(SR.Segment(SVector(-2, 0), SVector(0, 2)), pix)   # grazes (-1, 1)  -> false

    # Boundary-aligned segments
    @test SR.intersects(SR.Segment(SVector(-1, -2), SVector(-1, 2)), pix)  # left edge x = -1 (closed)
    @test !SR.intersects(SR.Segment(SVector(1, -2), SVector(1, 2)), pix)   # right edge x = 1 (open)
    @test SR.intersects(SR.Segment(SVector(-2, -1), SVector(2, -1)), pix)  # bottom edge y = -1 (closed)
    @test !SR.intersects(SR.Segment(SVector(-2, 1), SVector(2, 1)), pix)   # top edge y = 1 (open)
end

@testset "snapintersect Proper Crossings" begin
    # Symmetric X crossing at (0, 0)
    @test SR.snapintersect((SVector(-2, -2), SVector(2, 2)),
                           (SVector(-2, 2), SVector(2, -2))) == SVector(0, 0)

    # Off-grid crossing rounding to nearest cell
    @test SR.snapintersect((SVector(0, 0), SVector(3, 1)),
                           (SVector(0, 1), SVector(3, 0))) == SVector(2, 1)

    # Disjoint, T-junction (shared endpoint), and collinear segments -> nothing
    @test isnothing(SR.snapintersect((SVector(0, 0), SVector(1, 1)),
                                     (SVector(2, 2), SVector(3, 3))))
    @test isnothing(SR.snapintersect((SVector(0, 0), SVector(2, 2)),
                                     (SVector(2, 2), SVector(4, 0))))
    @test isnothing(SR.snapintersect((SVector(0, 0), SVector(4, 0)),
                                     (SVector(1, 0), SVector(3, 0))))
end

@testset "End-to-End snapround" begin
    ε = SR.PowerOfTwo(Val(-1)) # 2ε = 1.0 (integer unit grid)

    # 1. X-crossing splits both segments at the central hot pixel (0, 0)
    pts = [SVector(-2.0, -2.0), SVector(2.0, 2.0),
           SVector(-2.0, 2.0), SVector(2.0, -2.0)]
    edges = [(1, 2), (3, 4)]
    res = SR.snapround(pts, edges, ε)

    @test length(res.points) == 5 # 4 endpoints + 1 crossing at (0, 0)
    @test SVector(0.0, 0.0) ∈ res.points
    @test length(res.edges) == 4  # each diagonal split into 2 edges meeting at (0, 0)

    # 2. Near-miss vertex snapping (hot pixel routing):
    # Segment (0, 0) -> (4, 1) passes within 0.25 of vertex (2, 1), so it must
    # route through (2, 1)'s hot pixel and split into 2 edges!
    pts2 = [SVector(0.0, 0.0), SVector(4.0, 1.0), SVector(2.0, 1.0)]
    edges2 = [(1, 2)]
    res2 = SR.snapround(pts2, edges2, ε)
    @test length(res2.points) == 3
    @test length(res2.edges) == 2

    # 3. Collapsed zero-length edge produces no output edges and no crash
    pts3 = [SVector(0.1, 0.1), SVector(0.2, 0.2)]
    edges3 = [(1, 2)]
    res3 = SR.snapround(pts3, edges3, ε)
    @test length(res3.points) == 1
    @test isempty(res3.edges)
end

@testset "End-to-End snapround (Float64 & Fixed{Int32, 10})" begin
    # --- 1. Float64 with PowerOfTwo(-1) (2ε = 1.0) ---
    ε = SR.PowerOfTwo(Val(-1))
    pts = [SVector(-2.0, -2.0), SVector(2.0, 2.0),
           SVector(-2.0, 2.0), SVector(2.0, -2.0)]
    res = SR.snapround(pts, [(1, 2), (3, 4)], ε)
    @test length(res.points) == 5
    @test SVector(0.0, 0.0) ∈ res.points
    @test length(res.edges) == 4

    # --- 2. Fixed{Int32, 10} at native 1-LSB resolution (2ε = 2^-10) ---
    F = Fixed{Int32, 10}
    ε_native = SR.PowerOfTwo(Val(-11)) # 2ε = 2^-10 = eps(F)
    fpts = [
        SVector(F(-10), F(-10)), SVector(F(10), F(10)),
        SVector(F(-10), F(10)),  SVector(F(10), F(-10)),
    ]
    fres = SR.snapround(fpts, [(1, 2), (3, 4)], ε_native)
    @test eltype(fres.points) == SVector{2, F}
    @test length(fres.points) == 5
    @test SVector(F(0), F(0)) ∈ fres.points
    @test length(fres.edges) == 4

    # --- 3. Fixed{Int32, 10} coarsened by 2× (2ε = 2^-9) + near-miss vertex ---
    ε_coarse = SR.PowerOfTwo(Val(-10)) # 2ε = 2^-9
    # Two endpoints within 1 LSB (= 2^-10 < ε_coarse) snap to the exact same cell
    δ = eps(F)
    fpts_near = [
        SVector(F(0), F(0)),
        SVector(F(0) - δ, F(0)), # collapses onto (0, 0)
        SVector(F(4), F(1)),
        SVector(F(2), F(.5) + δ),     # near-miss vertex on segment (0,0)->(4,1)
    ]
    fres_near = SR.snapround(fpts_near, [(1, 2), (1, 3)], ε_coarse)
    @test fres_near.pointmap[1] == fres_near.pointmap[2]
    @test length(fres_near.points) == 3
    # The last vertex snaps up to y = 0.5 + 2δ. The lower edge of its
    # cell is at y = 0.5 + δ, reached by the line y = x/4 at x = 2 + 4δ.
    @test length(fres_near.edges) == 1
    fpts_near[4] = SVector(F(2) + 4δ, F(.5) + δ)
    hit = SR.snapround(fpts_near, [(1, 2), (1, 3)], ε_coarse)
    @test length(hit.edges) == 2


    # --- 4. Large 100 m scale (~10^8 LSBs in Fixed{Int32, 10}) overflow check ---
    # 100 units * 1024 ≈ 102,400 (or 100,000 units ≈ 1.024e8 LSBs)
    L = F(50_000) # ~5.12e7 LSBs -> det2 ~ 10^16, interpolation ~ 10^24
    fpts_large = [
        SVector(-L, -L), SVector(L, L),
        SVector(-L, L),  SVector(L, -L),
    ]
    fres_large = SR.snapround(fpts_large, [(1, 2), (3, 4)], ε_native)
    @test SVector(F(0), F(0)) ∈ fres_large.points
    @test length(fres_large.edges) == 4
end


@testset "Snap rounding uses the requested BoxTree index type" begin
       vertices = [SA[0, 0], SA[4, 4]]
       edges = fill((1, 2), 128)
       @test_throws OverflowError SR.hotpixels(Int8, vertices, edges)
       @test_throws OverflowError SR.tracechains(Int8, vertices, edges, vertices)
       for J in (Int32, Int64)
               pixels, pointmap = SR.hotpixels(J, vertices, edges)
               @test eltype(pointmap) == J
               chains = SR.tracechains(J, vertices, edges, pixels)
               @test all(==(J[1, 2]), chains)
       end
end
