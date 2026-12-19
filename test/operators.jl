using Test

module IndependentOperators
include("../src/Operators.jl")
struct Part
	n::Int
end
combine(parts) = Part(sum(p -> p.n,parts;init=0))
Operators.operand_combiner(::Type{<:Part}) = combine
custom(p) = p
Base.:*(::Operators.Operator{custom},p) = p.n
end

@testset "Operators can be used without geometry" begin
	P = IndependentOperators
	op = P.Operators.operator(p -> p.n,())
	@test op*P.Part(3) == 3
	@test op*P.Part[P.Part(1),P.Part(2)] == 3
	@test op*P.Part[] == 0
	@test P.Operators.operator(P.custom,())*P.Part(4) == 4
end
