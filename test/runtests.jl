#  using ConstructiveGeometry
#  using Test
#  using StaticArrays
#  using LinearAlgebra
#  
#  G = ConstructiveGeometry

include("named-indices.jl")
include("equivalence.jl")
include("treaps.jl")
include("operators.jl")
include("predicates.jl")
include("projectors.jl")

include("basic-geometry.jl")
include("spatial.jl")
include("hulls.jl")
include("triangulation.jl")
include("snap-rounding.jl")

#  include("clipper-offsets.jl")
#  include("shapes.jl")
include("triangle-intersections.jl")
include("corner-tables.jl")

# vim: noet ts=2 fmr=««,»»
