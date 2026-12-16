# Reviewing the geometry changes

The shared baseline is `new` at `e315045`. Each updated branch includes
its previous tip so a local tracking branch can fast-forward after
`git fetch review`. Compare feature changes with `git diff review/BASE..review/BRANCH`.

## Review order

Each range below is relative to the named prerequisite. Get the ordered
commits with `git log --reverse --oneline review/BASE..review/BRANCH`.
The branches share commits, so a descendant includes its prerequisites.
The first six rows form the main implementation sequence.

| Branch | Base | What to review |
| --- | --- | --- |
| `master` | `new` | The closed-path Minkowski call, hole triangulation, typed named indices, equivalence operations and review guide. The Clipper and Bézier APIs come from `new`. |
| `kernels` | `master` | Typed indices and equivalences, planar predicates and spatial indexing, segment graphs and sweep ordering, triangle contacts and triangulation, truth tables and operator composition. Each group has a separate commit. |
| `native-booleans` | `kernels` | Projection and hulls, then corner-table connectivity, then surface refinement, winding classification and mesh inspection. The last commit adds planar regions, arrangement-based Booleans and fixed-coordinate adapters. |
| `voronoi-sweeps` | `native-booleans` | Point and segment sites, topology, tripoints and offset chains first. Profile extrusion and distance roofs build on that diagram in the next commit. |
| `modeling` | `voronoi-sweeps` | Affine maps, primitives and NURBS first. Connect the native backends to symbolic CSG, face sources, materials, annotations, highlights and sweeps, then add half-spaces, deformation, refinement, Minkowski sums and erosion. |
| `drawings-io` | `modeling` | Visibility queries and printability, dimensioned drawings, mesh readers and writers, optional FileIO dispatch, then symbolic OpenSCAD export and the integrated test runner. |
| `fonts` | `drawings-io` | Optional FreeType extension, glyph contour conversion, example and tests including SVG and OpenSCAD export. |
| `libigl` | `drawings-io` | Optional libigl implementation, backend comparisons, moving-solid sweeps, volume offsets and decimation. |
| `viewers` | `drawings-io` | Makie and MeshCat viewers with selection, annotations and printability overlays. The second commit adds the image-rendering companion package. The GLMakie preview draws Booleans of two affine cuboids. |
| `integration` | `viewers`, `fonts`, `libigl` | Merge point for all three optional branches. Select this tip for all runtime features. |
| `manual` | `integration` | User manual, engineering review, figures, examples, changelog and survey. The Documenter build and TeX review sources are here. |
| `geometrybasics` | `master` | Use GeometryBasics points, triangle faces and indexed meshes with the existing libigl backend and Makie plots. This branch can be adopted independently of the numerical kernels. |

## Using the branches

From a checkout with the upstream base, add the review repository once.
Substitute its URL or absolute path for `REVIEW_REPOSITORY`.

```sh
git remote add review REVIEW_REPOSITORY
git fetch --no-tags review
git log --reverse --oneline review/new..review/master
git diff --stat review/master..review/kernels
```

For hand review, `git fetch review` updates the remote-tracking
branches. Continue on your own branch with
`git diff --histogram HEAD..review/integration`. If you kept a local
copy of a previous review tip, keep it for reference. The rewritten
commits have different parents, so merging the two reviews would bring
back the earlier versions.

Keep a feature's commits in order. The modeling transition changes mesh
representations and package dependencies together. During backend review
the upstream entry still uses the original backend under `src/legacy/`.
The modeling branch switches the entry to the native implementation and
removes that temporary directory. The IO and viewer branches restore the
corresponding public operations on that implementation. A direct jump
from master to a late individual commit skips these type and API changes.

## Checks and supporting material

On `master`, run `julia --project -e 'using Pkg; Pkg.test()'`. For a
kernel in isolation, instantiate the project and run its corresponding
file, for example `julia --project test/snap-rounding.jl`. On
`drawings-io` and later, `Pkg.test()` runs the native integration suite.
The optional branches carry separate tests for their dependencies, such
as `test/font_outlines.jl`, `test/libigl.jl` and `test/makie.jl`.
The upstream test driver is preserved as `test/upstream-runtests.jl`
after the modeling transition.

Pull requests run the package tests and build the documentation on Julia
1.12. On `viewers` and its descendants a separate job writes and reloads
an STL, renders the same part with GLMakie and checks the embedded preview.
Its optional dependencies live in `test/viewer/Project.toml`.

The numerical and modeling sources come from the supplied `codex/`
snapshot. The review history includes original inputs and illustration
assets, and omits local conversation logs, machine-resolved manifests,
the generated documentation site and the compiled review PDF.

The [integration review](docs/integration-review.md) records the API changes, algorithm comparisons and index-width measurements.
