isdefined(@__MODULE__, :PlanarGeometry) || include("PlanarGeometry.jl")

"""
	Triangulation

Triangulate the convex hull of planar points while keeping their source
labels. The input is a matrix of XY points, one label per row, and
segments that the triangles must follow. Callers can then select the
triangles inside an outline or around a hole. Polygon fills, solid cut
caps, Voronoi extrusions and projected Boolean faces share this adapter
to Triangle.

- `triangulate_fixed_vertices` returns labeled triangles or `nothing` if
  Triangle changes the vertex list. The Boolean refiner can then split
  the crossing segments and retry.
- `constrained_triangulation` raises an error in that case for callers
  that require a completed triangulation.
"""
module Triangulation
import ..PlanarGeometry
import Triangulate

"""
    triangulate_fixed_vertices(points, labels, segments)

Triangulate the convex hull of finite planar points, one per row of a
two-column matrix, with optional constrained segments given as pairs of
one-based row indices. Return triangles as triples of source labels in
Triangle's order and counterclockwise winding. Float64 coordinate pairs equal as
Julia dictionary keys take the first label. Duplicate edges and segments collapsed by that
identification are removed. A collinear or smaller point set gives no faces.

Supply one label per point and integer segment endpoints that fit Int32
after compaction. Return `nothing` if Triangle adds, moves or reorders
vertices, signaling that the constraints may need noding. The caller checks
that each required subedge survived. A dimension mismatch or nonfinite
input point raises an exception.
"""
function triangulate_fixed_vertices(points::AbstractMatrix,labels,segments::AbstractMatrix)
	size(points,2) == size(segments,2) == 2 || throw(DimensionMismatch("expected two columns"))
	size(points,1) == length(labels) || throw(DimensionMismatch("one label per point is required"))
	all(isfinite,points) || throw(ArgumentError("coordinates must be finite"))
	# Triangle does not give a useful identity to duplicate input vertices.
	# Compact them first and retain the first original label for each location.
	lookup = Dict{NTuple{2,Float64},Int}()
	coords = NTuple{2,Float64}[]; source = Int[]; pointmap = Int[]
	for i in axes(points,1)
		p = (Float64(points[i,1]),Float64(points[i,2]))
		j = get(lookup,p,0)
		if iszero(j)
			push!(coords,p); push!(source,i)
			j = length(coords); lookup[p] = j
		end
		push!(pointmap,j)
	end
	faces = NTuple{3,eltype(labels)}[]
	length(PlanarGeometry.convex_hull_list(coords)) < 3 && return faces
	edges = NTuple{2,Int32}[]
	for e in eachrow(segments)
		a,b = pointmap[e[1]],pointmap[e[2]]
		a != b && push!(edges,minmax(Int32(a),Int32(b)))
	end
	PlanarGeometry.uniquesort!(edges)
	input = Triangulate.TriangulateIO()
	input.pointlist = Float64[p[j] for j in 1:2, p in coords]
	input.segmentlist = Int32[e[j] for j in 1:2, e in edges]
	output,_ = Triangulate.triangulate(isempty(edges) ? "Q" : "pcQYYS0",input)
	output.pointlist == input.pointlist || return nothing
	for t in eachcol(output.trianglelist)
		push!(faces,ntuple(i->labels[source[t[i]]],3))
	end
	return faces
end

"""
    constrained_triangulation(points, labels, segments)

Return the labeled triangles from `triangulate_fixed_vertices`, raising
`ArgumentError` if the triangulator could not retain its input vertex list.
Use pre-split constraints when the source labels must survive the operation.
"""
function constrained_triangulation(points::AbstractMatrix,labels,segments::AbstractMatrix)
	faces = triangulate_fixed_vertices(points,labels,segments)
	isnothing(faces) && throw(ArgumentError(
		"triangulation inserted or moved vertices; split crossing constraints first"))
	return faces
end
end # module
