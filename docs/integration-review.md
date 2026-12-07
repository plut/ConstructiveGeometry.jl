# Integration review of 7 December 2026

The base is the reviewed `new` commit `e315045`. Existing review branches retain
their names and history. After `git fetch review`, an existing local branch
can use `git merge --ff-only review/BRANCH`. Compare the code introduced by
a branch with `git diff review/BASE..review/BRANCH`, using the prerequisites
in `BRANCHES.md`.

## Contracts and algorithm changes

| Operation | Integration decision |
| --- | --- |
| Named indices | `@NamedIndex Vertex::Int32 v` fixes storage even when the constructor receives an ordinary integer. A caller-defined constant can select `Int64` or `UInt32`. The unannotated declaration keeps the integer type passed to it. Keep `<` for Julia’s integer ordering. |
| Equivalence | `classes(s)` yields an iterator. The caller that sorts classes collects it. Preserve `class_index`, `connect!`, and separate parent and level types in `LevelStructure{J,L}`. The two `lowest_representatives` methods compute closure by default because existing tests use chains. With `transitive=true`, each member must already be directly paired with its minimum. Then one pass over the pairs suffices. |
| Planar hull | The former polar-angle Graham implementation becomes Andrew’s monotone chain. Lexicographic sorting costs O(n log n). Each of the two scans pushes and pops each index at most once, so scanning costs O(n). The hull starts at the least coordinate pair, keeps the first coincident point and omits collinear interior points. Both working arrays and output of `convex_hull_list(p, Int32)` use the selected width. |
| Determinants | `det2(T,a,b,c)` converts before subtracting and is reused for signed area. `orient2(a,b,c)` returns a Float64 determinant with the sign of the exact turn, preserving the approximate magnitude used by area callers. The old `8*eps*(abs(product1)+abs(product2))` rule treated cancellation as collinearity and could delete a shallow real turn. The revised predicate uses the bound to decide when to recompute the sign exactly, including underflow. Small integer coordinates use widened arithmetic. |
| Polygon area | `Shapes.twice_signed_area(path)` sums determinants without division. Winding, loop nesting and projected face orientation use the doubled value. Integer and fixed-point inputs retain exact area, even for a triangle one grid unit across. Public `area` and `signed_area` still return geometric area in square coordinate units. |
| Spatial face fitting | `plane_normal` uses the smallest-eigenvalue eigenvector of the centered covariance. Translating and scaling the offsets before forming products helps when a small face is far from the origin. Its sign is arbitrary. The previous farthest-displacement / largest-cross-product heuristic chose the normal of one triangle. An uncentered second moment in the earlier surface path fitted a plane through the coordinate origin. |
| Unordered convex face | `triangulate_face` explicitly triangulates the **convex hull** of its projected sites. Triangle computes a Delaunay triangulation of the dominant-axis projection. A center site in a square gives four triangles. The former fan gave two and discarded that site. Delaunay quality applies in projected coordinates. The supplied normal controls winding. Global labels are applied after local triangulation. |
| Ordered surface face | A face supplied as a boundary to `surface` uses constrained triangulation. Its concavities, winding and original vertex IDs survive. Previously, a nontriangular legacy face could emit IDs starting at 1 even when it used entirely different vertices. The old Triangle call could also return zero triangles for an unordered quad passed as a PSLG with no segments. |
| Polygon queries | `Shapes.point_in_polygon(point,path)` on `new` returns the Clipper symbols `:inside`, `:on`, `:outside`. The previous native branches returned integers. The numeric kernel `Shapes.point_in_loop` uses +1 inside, 0 on the boundary and -1 outside. `Shapes.interior_point(path)` constructs a hole seed. The old one-argument spelling forwards to it. Containment, signed area and nesting live with `Shapes`. |
| Intersections | Voronoi uses the intersection of two infinite, nonparallel supporting lines. The shared primitive reports the no-unique-point case. The segment arrangement separately checks parameter ranges and splits collinear overlaps. Infinite-line intersection alone cannot classify those contacts. |

The later feature branches also change how the package computes regions and solids.

- `native-booleans` uses even–odd nesting for regions. Filled area sums absolute contour areas with signs from nesting depth. Its polygon triangulator constrains all boundaries and selects cells by centroid parity. The legacy backend identifies holes and passes interior seeds to Triangle.
- Native planar Minkowski sums take the hull of pairwise vertex sums of triangulated pieces, then clip their union. The earlier Clipper path bridges holes. Native 3D Booleans refine touching triangles and propagate winding through the corner table. The `libigl` branch supplies the alternative library backend.
- Under difficult planar subdivisions the native Boolean classifier can fall back to higher-precision edge-side tests. The native 3D hull’s Polyhedra/GLPK computation works in Float64. The orientation fallback in the planar hull does not make that 3D solver exact.

## Measured kernels

Julia 1.12.6, StaticArrays 1.9.26, AMD EPYC 7543, one logical CPU. Each
number is the median of 15 warmed measurements, using Xoshiro seed 1204.
The benchmark compares the full vertex-index cycles before timing. The
script is `benchmark/review-kernels.jl` on `kernels` and its descendants.

| 1,000 input points | Extreme vertices | Andrew (µs) | Chan (µs) | Jarvis (µs) |
| --- | ---: | ---: | ---: | ---: |
| Uniform square cloud | 21 | 61.1 | 295.7 | 196.7 |
| Shuffled circle | 1,000 | 45.3 | 643.5 | 9,400.8 |
| Four square corners and interior points | 4 | 56.4 | 98.0 | 39.8 |

Chan uses binary tangent searches on convex subhulls. Andrew was faster
than this implementation of Chan on all nine inputs at 32, 250 and 1,000
points. Jarvis won on the 1,000-point four-corner case. Compact indices
reduced Andrew’s allocated bytes from 24,280 to 12,312 there, with mixed
elapsed-time results across inputs. Keeping Andrew avoids introducing a
hull-size-dependent choice into the package. [Chan’s complexity result](https://experts.illinois.edu/en/publications/optimal-output-sensitive-convex-hull-algorithms-in-two-and-three-/)

| Permutation length | Cycle length of 1 | Int32 (ns/step) | UInt32 (ns/step) | Int64 (ns/step) |
| ---: | ---: | ---: | ---: | ---: |
| 10,000 | 9,173 | 2.745 | 1.781 | 2.725 |
| 1,000,000 | 297,736 | 14.555 | 13.989 | 15.625 |

On the native modeling branches, use `mesh(model; indextype=Int64)` for a wide
mesh. At the table level, use `CornerTable{Int64}(points, faces)`. The six
index columns use the chosen type. Copies keep their width and combining
tables of different widths promotes the result. The libigl adapter packs
faces into its C ABI's signed 32-bit integers even for a wide Julia result.
Triangle likewise uses Cint for local point IDs within one triangulation.
The callers can map its result back to wider model IDs.

The default for newly generated topology is signed `Int32`. The table's
type determines how each link is read or written. With ordinary Julia
bounds checks enabled, optimized LLVM for a matched-width setter contains
a direct `store i32` or `store i64`. A width query in the specialized
mesher compiles to a constant. Constructors and growth operations check
representable capacity before resizing. A wider value explicitly written
to a narrower field still undergoes Julia's checked conversion.

All three traversals used the same permutation and allocated zero bytes.
At one million stored IDs the payload is 4 MB for either 32-bit type and
8 MB for Int64. An Int32 array can store **positive IDs up to 2^31-1**.
UInt32 reaches 2^32-1. Fields that encode orientation or boundary status
in the sign require a signed type. Three corner IDs per triangular face
limit a signed Int32 corner table to 715,827,882 triangles before
allowing for temporary geometry during Boolean operations.

### Traversing an existing mesh

On a triangulated 256 × 256 grid, the six index columns used 4,169,776
bytes with Int32 and 8,339,552 with Int64. The public fan walk visited
390,150 vertex–neighbor incidences and allocated zero bytes.

| Vertex order | Int32 median (ms) | Int64 median (ms) |
| --- | ---: | ---: |
| In vertex order | 3.119 | 2.466 |
| Same shuffled permutation | 6.658 | 7.937 |

These medians use 16 warmed, interleaved trials with bounds checks enabled.
The ordered walk still took 3.050 ms when fed a range of Int32 vertex IDs.
The source for `next(corner)` widens the ID for rotation. In optimized code
for the whole Int32 walk Julia already computes the remainder in 32 bits.
Keeping the entire rotation narrow in a matched-loop experiment gave
3.056 vs 2.864 ms on the second run and 3.067 vs 3.071 ms on the first.
Neither experiment explained the full width difference. Sequential visits
provide locality to both layouts. The smaller working set is a plausible
reason for the advantage on shuffled visits. The benchmark collected wall
time and allocations. Hardware cache and pipeline counters would be needed
to attribute the remaining difference. Run `benchmark/review-topology.jl`
with `--llvm` to see the optimized public loops.

### Meshing, exporting and rendering

Each row starts with a symbolic object. The sphere has 3,920 triangles.
The plate has a cylindrical through-hole and 104 triangles. Each result is
the median of eight evaluations per width, alternating which width runs
first, after two warm-ups. The renderer is GLMakie 0.13.17 under Mesa
llvmpipe with one CPU, at 480 × 360 pixels. A frame includes meshing, plot
creation, upload, drawing and readback. STL includes meshing, ASCII
formatting and writing a real file.

| Model | Index type | Mesh (ms) | Symbolic object to STL (ms) | Symbolic object to frame (ms) | Bytes allocated by meshing |
| --- | --- | ---: | ---: | ---: | ---: |
| Sphere | Int32 | 1.599 | 15.098 | 82.667 | 1,643,960 |
| Sphere | Int64 | 1.620 | 15.064 | 82.177 | 1,944,672 |
| Bored plate | Int32 | 2.129 | 2.576 | 85.828 | 1,540,720 |
| Bored plate | Int64 | 2.132 | 2.559 | 85.195 | 1,698,320 |

The two widths produced equal vertex coordinates, oriented faces,
byte-identical STL files and pixel-identical nonblank frames. In the first
run, a missing directed edge in an Int32 table returned a machine-Int zero
corner. Keeping that sentinel in the table's index type made the return
type concrete on both paths. Sphere meshing then allocated about 1.64 MB
with Int32, down from 2.37 MB. The completed pipelines took similar times
at either width on this software renderer. The GLMakie benchmark is
`benchmark/review-pipeline.jl` on `viewers` and its descendants.

For spheres measured in millimetres, `atol=0.05, rtol=0` yields 3,920
triangles at 100 mm diameter, 36,980 at one metre and 364,500 at ten
metres. These are counts from the mesher’s subdivision rule. The tolerance
is based on an estimate of edge sagitta, and an individual triangular face
can deviate farther from the analytic sphere.

For 8,192 runtime pairs of `SVector{2,Float64}`, both `det([u v])` and
the scalar formula took 0.812 ns per pair with zero allocations.
Optimized LLVM contained vector loads, shuffles, multiplies and a
subtraction. The benchmark’s `--llvm` flag prints both kernels.

## Code with no in-tree caller

The audit followed executable call sites in sources, extensions, tests
and examples. The `manual` branch has the longer source-by-source list in
`docs/source-guide.md`. Qualified functions can still have external users.

| Scope | Findings |
| --- | --- |
| Former Graham scan | Its local `are_aligned` was never called. Removing that scan also removes its last call to `findextrema`. |
| Legacy modules | No in-tree calls to `Voronoi.iscloser`, `Voronoi.polyarea`, `TriangleMeshes.shift`, `TriangleMeshes.ispwn` or `TriangleMeshes.centroid_and_volume`. The identically named C symbol in the last wrapper is the foreign callee. |
| Native modules | `SegmentIntersections.inter` and `point_cmp` have no caller in the actual sweep. The orphan `Shapes.⋆ → convolution` chain references old helpers. `CornerTables.unfan_corner!` is a stub and `check1049` has only commented call sites. `ConvexHull.vpoly` is the only caller of `poly_vrep` and `poly_eltype`. |
| Shared accessors | No in-tree consumer of Bézier’s `degree`, `dim`, `pttype` or `controlpoint`. These can be called directly. The same applies to several mesh diagnostics. |

`Clipper.add_path!` is live in offset construction. Julia iteration,
conversion, extension hooks and exported diagnostics need checking before
deletion. An ordinary text search for calls misses method dispatch.

## libigl binary compatibility

The legacy wrapper calls `minkowski_sum`, `offset_surface` and `decimate`
by their C symbols. The registered IGLWrap_jll 2.6.0 Linux artifact lacks
all three. The 0.1.3 artifact exports them. Branches with the legacy
wrapper now declare the same 0.1.3 compatibility range as the native
extension. This tightens the legacy dependency constraint relative to
`new`. The libigl modeling and provenance tests passed all 551 assertions
against the 0.1.3 binary, including wide-index output from a real Boolean.

## OpenCSG preview

OpenCSG takes a product of intersections and subtractions of closed
primitive meshes. It rasterizes their surfaces into an OpenGL depth
buffer, using depth/stencil passes to decide visibility. The application
then shades the primitives at matching depth with `GL_EQUAL`. SCS handles
convex primitives. Goldfeather handles concave primitives and extra depth
layers. This avoids computing mesh–mesh intersections or building a
result boundary. Preview accuracy depends on tessellation, pixel sampling
and depth precision. [OpenCSG usage and algorithms](https://opencsg.org/)

For a full desktop preview, wrapping OpenCSG is simpler than reproducing
its concave, camera-inside and depth-complexity handling. A Julia binding
would need a BinaryBuilder artifact and a small C ABI wrapper for its C++
virtual draw method. The viewer must provide a compatible OpenGL context,
match vertex transforms in both passes and normalize Boolean trees into
a union of products. Product expansion can itself be expensive. The Julia
General registry used in this review contained no OpenCSG package or JLL.
Upstream distributes the library under GPL-2.0-or-later. This package is
MIT. That distribution decision matters before choosing an in-process
binding. [Julia General registry](https://raw.githubusercontent.com/JuliaRegistries/General/master/Registry.toml) · [OpenCSG interface and license](https://opencsg.org/)

For a first experiment with the existing exporter, the shortest path is
to open an exported symbolic model in OpenSCAD’s F5 preview. [OpenSCAD manual](https://files.openscad.org/documentation/manual/The_OpenSCAD_User_Interface.html)

A native convex-only depth/stencil pass on `viewers` would be a smaller independent
experiment if the aim is an embedded GLMakie preview. It would cover a
narrower class of models and would need its own handling of unions,
nested differences and unsupported leaves. No OpenCSG renderer was
implemented or timed in this review.
