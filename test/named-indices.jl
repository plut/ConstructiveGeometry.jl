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
	@test NamedIndices.int(v) === Int32(2)
	@test BigInt(v) == big(2)
	@test v != big(2) && big(2) != v
	@test convert(Int16, v) === Int16(2)
	@test v == w && hash(v) == hash(w)
	@test isless(MeshRoles.Vertex(Int32(1)), w) && v ≤ w
	@test length(Set((v, w, f, GraphRoles.Vertex(2)))) == 3
	@test v != f && v != GraphRoles.Vertex(2)
	@test_throws MethodError convert(typeof(v), f)
	@test MeshRoles.Vertex(f) === w
	@test convert(typeof(v), w) === v
	@test MeshRoles.Vertex{Int64}(v) === w
	@test [11, 22, 33][v] == 22
	@test sprint(show, v) == "v2" && sprint(show, typeof(v)) == "Vertex"
	@test sum(Int, one(v):v) == 3
	@test collect(Base.OneTo(v)) == MeshRoles.Vertex.(Int32[1, 2])
end

module FixedRoles
using ..NamedIndices
const Index = Int32
@NamedIndex Vertex::Index v
@NamedIndex Cell::UInt32
end

@testset "fixed-width named indices" begin
	V, C = FixedRoles.Vertex, FixedRoles.Cell
	@test isconcretetype(V) && sizeof(V) == 4
	@test Integer(V(2)) === Int32(2)
	@test Integer(C(2)) === UInt32(2)
	@test V(2) + 1 === V(3)
	@test C(2) + UInt32(1) === C(3)
	@test sort([C(3), C(1), C(2)]) == C.(1:3)
	@test C(2) != V(2)
	@test C.(3:-1:1)[V(2)] === C(2)
	@test collect(Base.OneTo(C(3))) == C.(1:3)
	@test sprint(show, C(2)) == "Cell2"
	@test_throws InexactError V(big(2)^31)
	@test_throws InexactError C(-1)
end
