isdefined(@__MODULE__, :BasicGeometry) || include("../BasicGeometry.jl")

module LibTriangle
using Triangulate: Triangulate
using ..BasicGeometry: orient2

# Each output triangle is labeled only after Triangle has returned its local indices.
function triangulation(vertices::AbstractVector, names = eachindex(vertices),
		edges = [], boundary = [], holes = []; reverse = false)
	labels = isempty(names) ? eachindex(vertices) : names
	length(labels) == length(vertices) || throw(DimensionMismatch("one label per vertex is required"))
	pointlist = Float64[v[i] for i in 1:2, v in vertices]
	all(isfinite, pointlist) || throw(ArgumentError("nonfinite triangulation vertex"))
	segmentlist = Int32[e[i] for i in 1:2, e in edges]
	all(i -> 1 <= i <= length(vertices), segmentlist) || throw(ArgumentError("invalid segment index"))
	graph = Triangulate.TriangulateIO(; pointlist, segmentlist,
		segmentmarkerlist=Int32.(boundary), holelist=Float64[v[i] for i in 1:2, v in holes])
	tri, _ = Triangulate.triangulate(isempty(segmentlist) ? "Q" : "pQ", graph)
	tri.pointlist == pointlist || throw(ArgumentError("constraints changed the input vertex list"))
	return ((labels[t[1]], labels[t[reverse ? 3 : 2]], labels[t[reverse ? 2 : 3]])
		for t in eachcol(tri.trianglelist))
end

# Reject non-simple boundaries before giving Triangle a planar straight-line graph.
function check_loop(v)
	n = length(v)
	n >= 3 || throw(ArgumentError("a polygon needs at least three vertices"))
	all(p -> isfinite(p[1]) && isfinite(p[2]), v) || throw(ArgumentError("nonfinite polygon vertex"))
	all(q -> iszero(orient2(v[1],v[2],q)), v) && throw(ArgumentError("collinear polygon"))
	for i in 1:n
		a, b = v[i], v[mod1(i+1,n)]
		a[1] == b[1] && a[2] == b[2] && throw(ArgumentError("zero-length polygon edge"))
		for j in i+2:n
			i == 1 && j == n && continue
			c, d = v[j], v[mod1(j+1,n)]
			any(k -> max(a[k],b[k]) < min(c[k],d[k]) ||
				max(c[k],d[k]) < min(a[k],b[k]), 1:2) && continue
			if sign(orient2(a,b,c))*sign(orient2(a,b,d)) <= 0 &&
					sign(orient2(c,d,a))*sign(orient2(c,d,b)) <= 0
				throw(ArgumentError("polygon boundary intersects itself"))
			end
		end
	end
end

"""Triangulate a simple ordered loop in XY, with optional source labels."""
function triangulate_loop(v, labels=eachindex(v); reverse=false)
	length(v) == length(labels) || throw(DimensionMismatch("one label per vertex is required"))
	length(v) < 3 && return NTuple{3,eltype(labels)}[]
	check_loop(v)
	n = length(v)
	edges = ((i,mod1(i+1,n)) for i in 1:n)
	tri = triangulation(v, labels, edges; reverse)
	length(tri) == n-2 || throw(ArgumentError("incomplete polygon triangulation"))
	return tri
end
end

# # isdefined(Main,:Triangle) ||
# (include("../tri/src/Triangle.jl"); using .Triangle)
# L = LibTriangle
# T = Triangle
# N=T.Triangulate.NativeInterface
# p=[[10.0, 1.0], [1.0, 1.0], [1.0, 10.0], [0.0, 10.0], [0.0, 0.0], [10.0, 0.0]]
# s=NTuple{2,Int}[(1,2),(2,3),(3,4),(4,5),(5,6),(6,1)]
# 
# v=Float64[transpose.(p)...;]
# vm=Int[1,2,3,4,5,6]
# e=Int[1 2; 2 3; 3 4; 4 5; 5 6; 6 1]
# em=Bool[true for _ in 1:6]
# 
# t2=T.constrained_triangulation(v, vm, e, em)
# t1=L.triangulation(p,[], s, em).trianglelist
