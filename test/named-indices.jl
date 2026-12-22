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

module TypedRoles
using ..NamedIndices
@NamedIndex WireId::Int w
@NamedIndex GateId::Int g
end

@testset "keyed vectors & views" begin
	using .NamedIndices: AbstractKeyedVector, KeyedVector
	using .TypedRoles: WireId, GateId

	# 1. Concrete `@NamedIndex Name::T` syntax & type identity
	@test isconcretetype(WireId)
	@test isconcretetype(GateId)
	@test WireId(3) isa WireId
	@test sprint(show, WireId(3)) == "w3"
	@test sprint(show, WireId) == "WireId"

	# 2. KeyedVector construction, indexing, mutation, and role safety
	kv = KeyedVector{WireId}([:a, :b, :c])
	@test kv isa AbstractKeyedVector{WireId,Symbol}
	@test length(kv) == 3
	@test first(kv) === :a && last(kv) === :c
	@test kv[WireId(2)] === :b
	kv[WireId(2)] = :B
	@test kv[WireId(2)] === :B

	# Wrong role or raw Int must fail dispatch
	@test_throws MethodError kv[2]
	@test_throws MethodError kv[GateId(2)]
	@test_throws MethodError (kv[2] = :x)
	@test_throws MethodError (kv[GateId(2)] = :x)

	# Iteration, keys, pairs, push!, copy
	@test collect(keys(kv)) == [WireId(1), WireId(2), WireId(3)]
	@test collect(kv) == [:a, :B, :c]
	@test collect(pairs(kv)) == [WireId(1) => :a, WireId(2) => :B, WireId(3) => :c]
	push!(kv, :d)
	@test length(kv) == 4 && last(kv) === :d
	kv_copy = copy(kv)
	kv_copy[WireId(1)] = :Z
	@test kv[WireId(1)] === :a

	# 3. Vector indexing & zero-copy KeyedView via `AbstractVector{WireId}`
	sub_ids = [WireId(4), WireId(2)]
	@test kv[sub_ids] == [:d, :B]
	@test_throws MethodError kv[[4, 2]]
	@test_throws MethodError kv[[GateId(4), GateId(2)]]

	v_plain = @view kv[sub_ids]
	@test v_plain isa AbstractVector{Symbol}
	@test collect(v_plain) == [:d, :B]
	@test_throws MethodError @view kv[[GateId(4), GateId(2)]]

	# 4. Compositional KeyedSubVector (`AbstractKeyedVector{WireId}` indexed by `KeyedVector{GateId, WireId}`)
	gate_to_wire = KeyedVector{GateId}([WireId(3), WireId(1)])
	@test kv[gate_to_wire] isa KeyedVector{GateId,Symbol}
	@test collect(kv[gate_to_wire]) == [:c, :a]

	v_keyed = @view kv[gate_to_wire]
	@test v_keyed isa AbstractKeyedVector{GateId,Symbol}
	@test v_keyed[GateId(1)] === :c
	@test v_keyed[GateId(2)] === :a
	@test_throws MethodError v_keyed[WireId(1)]
	@test_throws MethodError v_keyed[1]

	# Wrong mapping value role must fail dispatch
	bad_map = KeyedVector{GateId}([GateId(1), GateId(2)])
	@test_throws MethodError @view kv[bad_map]
end
