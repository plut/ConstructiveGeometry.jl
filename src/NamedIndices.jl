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
# allow explicit type conversion if needed:
@inline (T::Type{<:NamedIndex{R}})(a::NamedIndex) where{R} = T(a.i)
#  @inline (T::Type{<:NamedIndex{R}})(i::Union{Signed,Unsigned,Bool}) where{R} =
#  	NamedIndex{T,typeof(i)}(i)

#  @inline (::Type{NamedIndex{R}})(a::J) where{R,J<:Integer} = NamedIndex{R,J}(a)
@inline role(::NamedIndex{R}) where{R} = R
@inline Base.Integer(a::NamedIndex) = a.i
@inline (::Type{T})(a::NamedIndex) where{T<:Union{Signed, Unsigned}} = T(a.i)
#  @inline Base.Int(a::NamedIndex) = Int(Integer(a))

@inline Base.:(==)(a::NamedIndex, b::NamedIndex) =
	(role(a) === role(b)) && (Integer(a) == Integer(b))
@inline Base.:(==)(::NamedIndex, ::Integer) = false
@inline Base.:(==)(::Integer, ::NamedIndex) = false
@inline Base.hash(a::NamedIndex, h::UInt) = hash(Integer(a), hash(role(a), h))
# `Real` types use `<` to implement `isless`:
@inline Base.:<(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	Integer(a)< Integer(b)
@inline Base.iszero(a::NamedIndex) = iszero(Integer(a))
@inline Base.isone(a::NamedIndex) = isone(Integer(a))
@inline Base.zero(N::Type{NamedIndex{R,T}}) where{R,T} = N(zero(T))
@inline Base.one(N::Type{NamedIndex{R,T}}) where{R,T} = N(one(T))
@inline Base.:+(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	NamedIndex{R}(Integer(a)+Integer(b))
# used for indexing into UnitRanges, and for incrementing:
@inline Base.:+(a::NamedIndex{R}, n::Signed) where{R} =
	NamedIndex{R}(Integer(a) + n)
@inline Base.:-(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	NamedIndex{R}(Integer(a)-Integer(b))
@inline Base.:-(a::NamedIndex{R}, n::Signed) where {R} =
	NamedIndex{R}(Integer(a) - n)

@inline Base.typemax(::Type{NamedIndex{R, T}}) where {R, T} =
	NamedIndex{R, T}(typemax(T))
@inline Base.typemin(::Type{NamedIndex{R, T}}) where {R, T} =
	NamedIndex{R, T}(typemin(T))

"""    @NamedIndex Name [prefix]

Declare a new strongly typed index type.
`Name` is the name of the type; `prefix` is used for printing,
and defaults to the `Name`.

Example: `@NamedIndex Vertex v`, then `Vertex(3)` prints as `v3`."""
macro NamedIndex(name, prefix = name)
	# Make a private type in the caller, so that identical names with
	# different callers end up distinct.
	role = esc(Symbol("#NamedIndex#", name))
	alias = esc(name)
	quote
		abstract type $role end
		Core.@__doc__ const $alias = NamedIndex{$role}
		Base.show(io::IO, ::Type{<:$alias}) = print(io, $(QuoteNode(name)))
		Base.show(io::IO, a::$alias) =
			print(io, $(QuoteNode(prefix)), Integer(a))
	end
end

export NamedIndex, @NamedIndex
end # module NamedIndices
