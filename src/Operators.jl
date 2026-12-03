"""
	Operators

Bind an operation's arguments now and supply its operand later. If
`u = operator(f, (a,))`, then `u * x` applies `f(a, x)`.

The caller can extend the product in three places. Specialize `compose`
for operator pairs that can be combined, specialize `assoc` to choose how
a longer product groups, and use `@operator_operand` to define what a
collection of operands means. ConstructiveGeometry supplies the rules
for affine maps and collections of shapes.
"""
module Operators

"""
	Transform{S}(f)

Store the callable `f::F`. In `operator(g, args)`, the tag `S` is `g`
itself and `f` is the closure `s -> g(args..., s)`. Thus operations bound
with different arguments still dispatch on the same `Transform{g}`.
For example, all `half` operators have the tag `model_half`, regardless
of the clipping direction. A generic product uses `typeof(∘)` as its tag.
"""
struct Transform{S, F}
	f::F
	@inline Transform{S}(f) where{S} = new{S, typeof(f)}(f)
end

"""
	operator(f, args::Tuple)
	operator(f, args::Tuple, operand)

The first form returns a `Transform{f}` with the arguments bound. By
default, applying it to `x` calls `f(args..., x)`. The second form applies
it immediately through `*`, including the caller's product specializations.
"""
@inline operator(f, x) = Transform{f}(s -> f(x..., s))
@inline operator(f, x, s) = operator(f, x)*s
@inline Base.:*(u::Transform, s) = u.f(s)
@inline (u::Transform)(s) = u*s

"""
	@operator_operand T combine

Define `op * parts` for a vector of operands of type `T`.
`combine(parts)` receives the whole vector, including an empty one, and
returns a single operand. Multiplication then uses that operand's usual
application rule, including specializations on the operator tag.
"""
macro operator_operand(T, combine)
	return :(
		@inline Base.:*(u::Transform, parts::AbstractVector{<:$(esc(T))}) =
			u*$(esc(combine))(parts)
	)
end

"""
	Operators.compose(outer::Transform, inner::Transform)

Return the operator for the product `outer * inner`. Its defining law is

	compose(outer, inner)(x) = outer(inner(x))

Callers may add a method for a pair of their own operator tags. For example,
ConstructiveGeometry combines adjacent affine maps when their frames permit
it. A specialized result must preserve application order and the behavior
of both operators on each supported operand, including empty and full space.
The default stores the composition of the two callables.
"""
@inline compose(u::Transform, v::Transform) = Transform{typeof(∘)}(u∘v)
@inline Base.:*(u::Transform, v::Transform) = compose(u, v)
"""
	Operators.assoc(outer::Transform, inner::Transform)

Choose how the multiargument product `*(outer, inner, x)` groups.
`:left` (the default) evaluates `(outer * inner) * x`. A caller can
specialize a pair of operator tags to return `:right` and evaluate
`outer * (inner * x)` instead. The same rule applies with further operands.
"""
@inline assoc(::Transform, ::Transform) = :left
@inline _comp(::Val{:right}, u, v, s...) = *(u, *(v, s...))
@inline _comp(::Val{:left}, u, v, s...) = *(u*v, s...)

@inline Base.:*(u::Transform, v::Transform, s, rest...) =
	_comp(Val(assoc(u, v)), u, v, s, rest...)
end
