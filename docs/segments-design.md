# One pass of snap rounding

Two CSG operations need to cut planar segments into a graph. A mixed
2D predicate needs to know which contours run along each edge. A 3D
repair needs to send a new vertex back to every triangle sharing the cut.
In both cases we need **one ordered chain per input segment**, including
duplicates and reversed overlaps.

## The grid

Use square cells of side `h`. In units of `h` the cell with centre `(i, j)`
is `[i - 1/2, i + 1/2) × [j - 1/2, j + 1/2)`. A point on a border goes
to the cell above or to the right. Rounding moves a point by at most
`h/2` in each coordinate. A crossing and an endpoint in the same cell
get the same vertex. This can close a sub-cell gap. The goal is a planar
graph at the chosen resolution. One pass imposes no minimum clearance
between unrelated vertices and edges.

The whole chain stays within one step of the original segment in the
max norm. Rounding both endpoints moves every point on the chord by at
most `h/2` at its original parameter. For each marked centre, choose a
parameter where the rounded chord meets its cell. That moves the point
by at most another `h/2`. The visits are ordered, so linear interpolation
gives the same bound between consecutive visits, in both directions.
If both endpoints round to one centre, the whole segment lies in that
cell. This bound applies to each routed chain. A Boolean may then
discard an entire thin feature when its two sides coincide.

[SnapRounding.jl](../src/SnapRounding.jl) implements the hot-pixel
construction described by [Hobby (1999)](https://doi.org/10.1016/S0925-7721(99)00021-8).
The CSG callers supply integer coordinates to `snap_chains(J, points, edges)`.
The standalone `snapround(J, points, edges, ε)` first rounds endpoints to
a power-of-two grid of side `2ε`. It also returns the unique undirected
edges and converts the centres back to the input coordinate type.

1. `hotpixels` marks every endpoint and each cell containing a proper
   crossing. A [box tree](../src/SpatialSorting.jl) finds candidate pairs.
   No special case is needed for an endpoint on another edge or collinear
   overlap. Those endpoints already marked their cells.
2. `tracechains` queries segment boxes against the marked centres. With
   integer endpoints these two axis tests are exact. The separating axis
   perpendicular to the segment gives the last test. Double the determinant
   so the half-cell test stays integral. Only the lower left corner is closed.
3. Order the centres along each segment by the pair of absolute coordinate
   differences from its start. Each difference is nondecreasing. For a line
   from `(0, 0)` to `(4, 1)` both `(2, 0)` and `(2, 1)` are two steps
   from the start in the max norm. Comparing the pair visits them in the
   right order from either direction.

For example, cut the horizontal edge from `(0, 0)` to `(6, 0)` at `x = 3`.
Add a shorter edge from `(4, 0)` to `(2, 0)`. The chains have x coordinates
`[0, 2, 3, 4, 6]` and `[4, 3, 2]`. They share the three middle vertices.
`pointmap` identifies the output vertex for each original point. A
collapsed edge still has a one-vertex chain. `J` controls the index width.

## Mixed planar predicates

`Shapes.combine` starts on Clipper's grid. The usual floating inputs
use `h = 2^-16` in model units. A `Fixed{Int64,N}` input uses `h = 2^-N`.
Each piece of a contour toggles the membership bit of its original
operand. Two identical pieces of the same operand cancel. A constrained
triangulation lets us start outside and propagate those bits across
edges. Keep the edges separating a selected triangle from an unselected
one. A redundant cut on an otherwise straight side can then disappear.
Shared junctions stay in the boundary. Simple binary operations still
go directly to Clipper.

## Almost-coplanar solid faces

A 3D Boolean first tries to triangulate the projected constraints without
moving or adding vertices. When a vertex list changes or a required edge
is missing, `CornerTables.node_projection!` uses the same chains to repair
that projection. Existing spatial endpoints retain their IDs. For a new
crossing, interpolate the omitted coordinate on each incident edge,
average the heights, then store one spatial vertex. Split all occurrences
of the affected edge before retrying triangulation.

For fixed-point meshes the grid spacing is one storage unit. For floating
meshes it is the larger of `ε/1024` and the centred extent divided by
`2^28`. The ten extra bits distinguish local cuts inside a welding interval.
The extent bound keeps the grid offsets and their differences within Int32.
This internal `ε` is the mesh welding distance. The curve tolerances `atol`
and `rtol` determine how finely a primitive is sampled.

## Checks and cost

Run `julia --project test/snap-rounding.jl` to compare the chains against
independent rational clipping of small graphs and check the output for
crossings, overlaps and unsplit vertices. In the complete package,
`test/predicate-regions.jl` exercises a one-cell slit over a span of
655 million cells. `test/rotated-booleans.jl` exercises shared 3D cuts.

Long parallel diagonals can have pairwise overlapping boxes even when
their segments never meet. In that case the tree still tests a quadratic
number of candidates. Ordinary separated boxes avoid those tests.
`test/bench_snap.jl` measures the standalone routine on fixed-point data.
