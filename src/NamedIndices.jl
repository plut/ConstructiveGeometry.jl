"""    NamedIndices

Clones of integer types with different roles.
"""
module NamedIndices
export NamedIndex, @NamedIndex, AbstractKeyedVector, KeyedVector
#««1 NamedIndex
#««2 Type definition
"""    NamedIndex{Role,T}

An integer with a role and storage type `T`.
Two indices coincide when both their roles and values agree.
Use `@NamedIndex` to declare such a new type.

"""
struct NamedIndex{R,T<:Integer}
	# DO NOT SUBTYPE <:Integer WITH THIS; THIS SLOWS DOWN COMPILATION (A LOT)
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
@inline Base.isless(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	isless(Integer(a), Integer(b))
@inline Base.iszero(a::NamedIndex) = iszero(Integer(a))
@inline Base.isone(a::NamedIndex) = isone(Integer(a))
@inline Base.zero(N::Type{NamedIndex{R,T}}) where{R,T} = N(zero(T))
@inline Base.zero(n::NamedIndex) = zero(typeof(n))
@inline Base.one(N::Type{NamedIndex{R,T}}) where{R,T} = N(one(T))
@inline Base.one(n::NamedIndex) = one(typeof(n))
@inline Base.:+(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	NamedIndex{R}(Integer(a)+Integer(b))
# used for indexing into UnitRanges, and for incrementing:
@inline Base.:+(a::NamedIndex{R,T}, n::Signed) where{R,T} =
	NamedIndex{R,T}(Integer(a) + n)
@inline Base.:-(a::NamedIndex{R}, b::NamedIndex{R}) where{R} =
	NamedIndex{R}(Integer(a)-Integer(b))
@inline Base.:-(a::NamedIndex{R,T}, n::Signed) where {R,T} =
	NamedIndex{R,T}(Integer(a) - n)
@inline Base.:-(a::NamedIndex{R}) where{R} = NamedIndex{R}(-Integer(a))
@inline Base.abs(a::NamedIndex{R}) where{R} = NamedIndex{R}(abs(Integer(a)))

@inline Base.typemax(::Type{NamedIndex{R, T}}) where {R, T} =
	NamedIndex{R, T}(typemax(T))
@inline Base.typemin(::Type{NamedIndex{R, T}}) where {R, T} =
	NamedIndex{R, T}(typemin(T))


#««2 `@NamedIndex`
"""    @NamedIndex Name [prefix]

Declare a new strongly typed index type.
`Name` is the name of the type; `prefix` is used for printing,
and defaults to the `Name`.

Example: `@NamedIndex Vertex v`, then `Vertex(3)` prints as `v3`."""
macro NamedIndex(spec, prefix = nothing)
	# Make a private type in the caller, so that identical names with
	# different callers end up distinct.
	if spec isa Symbol
		name, storage = spec, nothing
	elseif Meta.isexpr(spec, :(::), 2) && spec.args[1] isa Symbol
		name, storage = spec.args
	else
		error("@NamedIndex: expects either `Name` or `Name::Type`; got $spec")
	end

	pre = something(prefix, name)
	role = esc(Symbol("#NamedIndex#", name))
	alias = esc(name)
	target = isnothing(storage) ? :(NamedIndex{$role}) :
		:(NamedIndex{$role,$(esc(storage))})
	quote
		abstract type $role end
		Core.@__doc__ const $alias = $target
		Base.show(io::IO, ::Type{<:$alias}) = print(io, $(QuoteNode(name)))
		Base.show(io::IO, a::$alias) = print(io, $(QuoteNode(pre)), Integer(a))
	end
end
#««1 KeyedVector
#««2 `AbstractKeyedVector`
"""    AbstractKeyedVector{K,T}

Vector-like collection of items of type `T`, indexed by type `K<:NamedIndex`."""
abstract type AbstractKeyedVector{K,T} end

Base.eltype(::Type{<:AbstractKeyedVector{<:Any,T}}) where {T} = T
Base.keytype(::Type{<:AbstractKeyedVector{K}}) where {K} = K
Base.isempty(v::AbstractKeyedVector) = iszero(length(v))
Base.keys(v::AbstractKeyedVector{K}) where {K} = (K(i) for i in 1:length(v))
Base.eachindex(v::AbstractKeyedVector) = keys(v)
Base.firstindex(::AbstractKeyedVector{K}) where {K} = one(K)
Base.lastindex(v::AbstractKeyedVector{K}) where {K} = K(length(v))
Base.first(v::AbstractKeyedVector) = v[firstindex(v)]
Base.last(v::AbstractKeyedVector) = v[lastindex(v)]

# Iterate values like a standard collection, plus `pairs(v)` for `k => val`
function Base.iterate(v::AbstractKeyedVector{K}, state::Int = 1) where {K}
	state > length(v) && return nothing
	return (@inbounds v[K(state)], state + 1)
end
Base.pairs(v::AbstractKeyedVector{K}) where {K} =
	(K(i) => v[K(i)] for i in 1:length(v))

#««2 `KeyedVector`
"""    KeyedVector{K,T,V}

Wraps a vector of type `V` as an `AbstractKeyedVector{K,T}`,
forcing indexation throug type `K<:NamedIndex`."""
struct KeyedVector{K<:NamedIndex,T,V<:AbstractVector{T}} <: AbstractKeyedVector{K,T}
	vec::V
	KeyedVector{K}(v::V) where {K<:NamedIndex,V<:AbstractVector} =
		new{K,eltype(V),V}(v)
end
KeyedVector{K,T}(::UndefInitializer, n::Integer) where {K<:NamedIndex,T} =
	KeyedVector{K}(Vector{T}(undef, n))

Base.length(v::KeyedVector) = length(v.vec)
Base.@propagate_inbounds Base.getindex(v::KeyedVector{K}, i::K) where {K} =
	v.vec[Integer(i)]
Base.@propagate_inbounds Base.setindex!(v::KeyedVector{K}, x, i::K) where {K} =
	(v.vec[Integer(i)] = x)

Base.push!(v::KeyedVector, x) = (push!(v.vec, x); v)
Base.append!(v::KeyedVector, itr) = (append!(v.vec, itr); v)
Base.resize!(v::KeyedVector, n::Integer) = (resize!(v.vec, n); v)
Base.copy(v::KeyedVector{K}) where {K} = KeyedVector{K}(copy(v.vec))
Base.sizehint!(v::KeyedVector, n) = (sizehint!(v.vec, n); v)
@inline function Base.copyto!(dst::KeyedVector{K}, doff::K,
	src::AbstractKeyedVector{K}, soff::K, n::Int) where{K}
	copyto!(dst.vec, doff, src.vec, soff, n)
	return dst
end

#»»1
#««2 Views
# Extract subarray
Base.getindex(v::AbstractKeyedVector{K}, idx::AbstractVector{K}) where{K} =
	[v[i] for i in idx]

"""    KeyedView{K,T,V,I}

A view of an `AbstractKeyedVector{K,T}` through an `AbstractVector{K}`,
returning an `AbstractVector{T}`.
"""
struct KeyedView{K<:NamedIndex,T,V<:AbstractVector{T},I<:AbstractVector{K}} <: AbstractVector{T}
	parent::V
	indices::I
end
Base.size(kv::KeyedView) = size(kv.indices)
Base.IndexStyle(::Type{<:KeyedView}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(kv::KeyedView, i::Int) =
	kv.parent[Integer(kv.indices[i])]

@inline Base.view(v::KeyedVector{K}, idx::AbstractVector{K}) where {K} =
	KeyedView(v.vec, idx)

"""    KeyedSubVector{L,T,P,I} <: AbstractKeyedVector{L,T}

Lazy view of `parent::P` (`AbstractKeyedVector{K,T}`) re-indexed through
`indices::I` (`AbstractKeyedVector{L,K}`)."""
struct KeyedSubVector{L<:NamedIndex,T,P<:AbstractKeyedVector{<:Any,T},
		I<:AbstractKeyedVector{L}} <: AbstractKeyedVector{L,T}
	parent::P
	indices::I
	KeyedSubVector(parent::AbstractKeyedVector{K,T},
			indices::AbstractKeyedVector{L,K}) where {K,L,T} =
		new{L,T,typeof(parent),typeof(indices)}(parent, indices)
end

Base.length(kv::KeyedSubVector) = length(kv.indices)
Base.@propagate_inbounds Base.getindex(kv::KeyedSubVector{L}, i::L) where {L} =
	kv.parent[kv.indices[i]]

@inline Base.view(parent::AbstractKeyedVector{K},
	indices::AbstractKeyedVector{L,K}) where {K,L} =
	KeyedSubVector(parent, indices)
@inline Base.getindex(parent::AbstractKeyedVector{K},
	indices::AbstractKeyedVector{L,K}) where {K,L} =
	KeyedVector{L}([parent[k] for k in indices])
#»»1
end # module NamedIndices
