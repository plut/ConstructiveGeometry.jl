# Package files and structure

| File | Operations | Depends on |
| --- | --- | --- |
| `BasicGeometry.jl` | geometric types, predicates, and primitives; only simple operations with mostly no loops | |
| `EquivalenceStructures.jl` | Union-find and level structure | |
| `SpatialSorting.jl` | box trees, O(n log n) computation of box intersections | `BasicGeometry.jl` |
| `Triangulation.jl` | 2d and 3d triangulations | `BasicGeometry.jl`, `SpatialSorting.jl`, external `Triangle` |
| `ConvexHull.jl` | | |
| `SnapRounding.jl` | Simplification of 2d segment graphs | |
