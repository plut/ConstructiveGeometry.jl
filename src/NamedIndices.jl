"""    NamedIndices

Clones of integer types with different roles.
"""
module NamedIndices
"""    NamedIndex{Role,T}

An integer with a role and storage type `T`.
Two indices coincide when both their roles and values agree.
Use `@NamedIndex` to declare such a new type."""
struct NamedIndex{R,T<:Integer} <: Integer
	i::T
	@inline NamedIndex{R,T}(i::Union{Signed,Unsigned,Bool}) where{R,T} =
		new{R,T}(i)
end
# constructors from `Base` integer types:
@inline NamedIndex{R}(a::J) where{R,J<:Union{Signed,Unsigned,Bool}} =
	NamedIndex{R,J}(a)
# Arithmetic on a fixed-width role also uses its declared storage.
abstract type FixedWidthRole{T<:Integer} end
@inline NamedIndex{R}(a::Union{Signed,Unsigned,Bool}) where
	{T,R<:FixedWidthRole{T}} = NamedIndex{R,T}(a)
# allow explicit type conversion if needed:
@inline (T::Type{<:NamedIndex{R}})(a::NamedIndex) where{R} = T(a.i)
@inline role(::NamedIndex{R}) where{R} = R
@inline Base.Integer(a::NamedIndex) = a.i
@inline int(a::NamedIndex) = Integer(a)
@inline Base.BigInt(a::NamedIndex) = BigInt(Integer(a))
@inline (::Type{T})(a::NamedIndex) where{T<:Union{Signed, Unsigned}} = T(a.i)
# Changing roles requires an explicit constructor.
@inline function Base.convert(T::Type{<:NamedIndex{R}},
	a::NamedIndex) where{R}
	role(a) === R || throw(MethodError(convert, (T, a)))
	return T(a)
end

@inline Base.:(==)(a::NamedIndex, b::NamedIndex) =
	(role(a) === role(b)) && (Integer(a) == Integer(b))
@inline Base.:(==)(::NamedIndex, ::Integer) = false
@inline Base.:(==)(::Integer, ::NamedIndex) = false
@inline Base.:(==)(::NamedIndex, ::BigInt) = false
@inline Base.:(==)(::BigInt, ::NamedIndex) = false
@inline Base.hash(a::NamedIndex, h::UInt) =
	hash(Integer(a), hash(role(a), h))
# `Real` types use `<` to implement `isless`:
@inline Base.:<(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	Integer(a) < Integer(b)
@inline Base.:<=(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	Integer(a) ≤ Integer(b)
@inline Base.iszero(a::NamedIndex) = iszero(Integer(a))
@inline Base.isone(a::NamedIndex) = isone(Integer(a))
@inline Base.zero(N::Type{NamedIndex{R,T}}) where{R,T} = N(zero(T))
@inline Base.one(N::Type{NamedIndex{R,T}}) where{R,T} = N(one(T))
@inline Base.:+(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	NamedIndex{R}(Integer(a)+Integer(b))
@inline Base.:-(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	NamedIndex{R}(Integer(a)-Integer(b))
# used for indexing into UnitRanges, and for incrementing:
@inline Base.:+(a::NamedIndex{R}, n::Union{Signed,Unsigned}) where{R} =
	NamedIndex{R}(Integer(a) + n)

@inline Base.:-(a::NamedIndex{R}, n::Signed) where{R} =
	NamedIndex{R}(Integer(a) - n)
@inline Base.typemax(::Type{NamedIndex{R, T}}) where{R, T} =
	NamedIndex{R, T}(typemax(T))
@inline Base.typemin(::Type{NamedIndex{R, T}}) where{R, T} =
	NamedIndex{R, T}(typemin(T))

"""    @NamedIndex Name [prefix]

Declare a new strongly typed index type.
`Name` is the name of the type; `prefix` is used for printing,
and defaults to the `Name`.

Example: `@NamedIndex Vertex v`, then `Vertex(3)` prints as `v3`.

Use `@NamedIndex Vertex::Int32 v` to fix the storage for that role.
Then `Vector{Vertex}` stores four bytes per entry. A type alias such as
`const MeshIndex = UInt32` can set the width for several declarations."""
macro NamedIndex(decl, prefix = nothing)
	if decl isa Symbol
		name, storage = decl, nothing
	elseif Meta.isexpr(decl, :(::), 2) && decl.args[1] isa Symbol
		name, storage = decl.args
	else
		throw(ArgumentError("Expected an index name, optionally typed"))
	end
	isnothing(prefix) && (prefix = name)
	# Make a private type in the caller, so that identical names with
	# different callers end up distinct.
	role = esc(Symbol("#NamedIndex#", name))
	alias = esc(name)
	basetype = isnothing(storage) ? :Any : :(FixedWidthRole{$(esc(storage))})
	index = isnothing(storage) ? :(NamedIndex{$role}) :
		:(NamedIndex{$role,$(esc(storage))})
	quote
		abstract type $role <: $basetype end
		Core.@__doc__ const $alias = $index
		Base.show(io::IO, ::Type{<:$alias}) = print(io, $(QuoteNode(name)))
		Base.show(io::IO, a::$alias) =
			print(io, $(QuoteNode(prefix)), Integer(a))
	end
end

export NamedIndex, @NamedIndex
end # module NamedIndices
