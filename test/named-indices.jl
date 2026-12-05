using Test

include(joinpath(@__DIR__, "..", "src", "NamedIndices.jl"))

module MeshRoles
using ..NamedIndices
@NamedIndex Vertex v
@NamedIndex Face f
end
module GraphRoles
using ..NamedIndices
@NamedIndex Vertex v
end

@testset "named indices" begin
	v = MeshRoles.Vertex(Int32(2))
	w = MeshRoles.Vertex(2)
	f = MeshRoles.Face(2)
	@test sizeof(v) == sizeof(Int32)
	@test Int(v) == 2 && Integer(v) === Int32(2)
	@test convert(Int16, v) === Int16(2)
	@test v == w && hash(v) == hash(w)
	@test length(Set((v, w, f, GraphRoles.Vertex(2)))) == 3
	@test v != f && v != GraphRoles.Vertex(2)
#  	TODO: check whether we want to allow explicit trans-role conversion
#  	@test_throws MethodError convert(typeof(v), f)
	@test MeshRoles.Vertex{Int64}(v) === w
	@test [11, 22, 33][v] == 22
	@test sprint(show, v) == "v2" && sprint(show, typeof(v)) == "Vertex"
	@test sum(Int, one(v):v) == 3
	@test collect(Base.OneTo(v)) == MeshRoles.Vertex.(Int32[1, 2])
end
