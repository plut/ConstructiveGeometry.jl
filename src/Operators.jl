"""    Operators
Capture transforms with their arguments and supply the operand later,
thus allowing composition (with multiplicative syntax).
"""
module Operators
"""    Operator{S,F}
Stores the function `f::F`, under the tag `S`.
The tag is usable for dispatch in composition.
`Operator`s can be:
 - applied on operands, by either multiplication `f*x` or function-call `f(x)`;
 - composed, by `∘`.
"""
struct Operator{S,F}
	f::F
	@inline Operator{S}(f) where{S} = new{S,typeof(f)}(f)
end
"""    operator(f, args::Tuple)

A `Operator{f}` capturing `f` and its arguments, for deferred application."""
operator(f, args) = Operator{f}(x -> f(args..., x))

# Application.
"""    operator(f, args::Tuple, operand)

Applies the transform immediately through composition, which may be
specialized by the user by defining a `Base.:*` method."""
operator(f, args, x) = Operator(f, args) * x

Base.:*(u::Operator, x) = u.f(x)
(u::Operator)(x) = u*x

# Application to a vector, via combiner.
"""    operand_combiner(::Type{T}) = f

Specifies a function to use for combining elements of an `AbstractVector{T}`
before applying an operator to the lot."""
operand_combiner(T::Type) = nothing

@inline function Base.:*(op::Operator, parts::AbstractVector{T}) where{T}
	combine = operand_combiner(T)
	isnothing(combine) && throw(MethodError, *, (op, parts))
	return op * combine(parts)
end

# Composition.
"""    Operators.compose(::Operator, ::Operator)

Composition rule for transforms; also used for `∘` and `*`.
The fallback is function composition, with tag `∘`."""
compose(u::Operator, v::Operator) = Operator{typeof(∘)}(u ∘ v)
Base.:∘(u::Operator, v::Operator) = compose(u, v)
Base.:*(u::Operator, v::Operator) = compose(u, v)

# Associativity rules.
"""    Operators.assoc(u::Operator, v::Operator)

Returns either `:left` or `:right`, depending on the preferred order of
evaluation: `(u * v) * x` or `u * (v * x)`.
Is intended to be overloaded for custom types."""
assoc(::Operator, ::Operator) = :left
Base.:*(u::Operator, v::Operator, x, etc...) =
	_comp(Val(assoc(u, v)), u, v, x, etc...)
_comp(::Val{:left}, u, v, etc...) = *(u * v, etc...)
_comp(::Val{:right}, u, etc...) = *(u, *(etc...))

end # module Operators
