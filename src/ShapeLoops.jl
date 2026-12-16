# Included in Shapes. A loop is implicitly closed.
import FixedPointNumbers

# A determinant of three 32-bit integer points is bounded by (2^32-1)^2.
# Even a full Int-sized vector of these terms fits in signed Int128.
area_worktype(::Type) = Float64
area_worktype(::Type{BigFloat}) = BigFloat
area_worktype(::Type{<:Integer}) = BigInt
area_worktype(::Type{<:Union{Bool,Int8,UInt8,Int16,UInt16,Int32,UInt32}}) = Int128
area_worktype(::Type{<:Rational}) = Rational{BigInt}

function sum_loop_determinants(::Type{T}, path, coords) where T
	area2 = zero(T)
	length(path) < 3 && return area2
	i = firstindex(path)
	a = BasicGeometry.xy(T, coords(path[i]))
	b = BasicGeometry.xy(T, coords(path[i+1])) - a
	for j in i+2:lastindex(path)
		c = BasicGeometry.xy(T, coords(path[j])) - a
		area2 += BasicGeometry.det2(b, c)
		b = c
	end
	return area2
end

@inline twice_area_value(path, ::Type{T}, coords) where T =
	sum_loop_determinants(area_worktype(T), path, coords)

function twice_area_value(path, ::Type{<:Union{Int64,UInt64}}, coords)
	length(path) < 3 && return BigInt(0)
	# If each difference is bounded by limit, the sum of absolute products
	# is at most 2*(n-2)*limit^2. Use BigInt for wider contours.
	a = BasicGeometry.xy(Int128, coords(first(path)))
	limit = isqrt(typemax(Int128) ÷ (2*Int128(length(path)-2)))
	fits = all(p -> maximum(abs, BasicGeometry.xy(Int128, coords(p)) - a) <= limit, path)
	return fits ? BigInt(sum_loop_determinants(Int128, path, coords)) :
		sum_loop_determinants(BigInt, path, coords)
end

function twice_area_value(path, ::Type{F}, ::typeof(identity)) where {I,F<:FixedPointNumbers.FixedPoint{I}}
	raw(p) = (reinterpret(p[1]), reinterpret(p[2]))
	# Multiply by the squared grid spacing once, after summing raw determinants.
	return twice_area_value(path, I, raw) * Rational{BigInt}(eps(F))^2
end

"""
    twice_signed_area(path)

Sum the oriented triangle determinants of an implicitly closed loop.
Counterclockwise loops have positive twice-area. The coordinate element type
selects the accumulator. Integers up to 32 bits return Int128, wider
integers return BigInt, and fixed-point or rational types return
Rational{BigInt}, all exact. Machine floats use Float64 working arithmetic,
and BigFloat coordinates retain BigFloat precision.
"""
@inline twice_signed_area(path) = twice_area_value(path, eltype(eltype(path)), identity)

"""Signed Float64 area of an implicitly closed loop, positive if CCW."""
@inline signed_area(path) = Float64(twice_signed_area(path) / 2)

"""Classify p against a simple loop (+1 inside, 0 on an edge, -1 outside)."""
function point_in_loop(p, path)
	inside = false
	isempty(path) && return -1
	a = last(path)
	for b in path
		d = BasicGeometry.orient2(a, b, p)
		if iszero(d) && min(a[1],b[1]) <= p[1] <= max(a[1],b[1]) &&
				min(a[2],b[2]) <= p[2] <= max(a[2],b[2])
			return 0
		end
		if (a[2] > p[2]) != (b[2] > p[2])
			(d > 0) == (b[2] > a[2]) && (inside = !inside)
		end
		a = b
	end
	return inside ? 1 : -1
end

"""
    loop_hierarchy(paths)

Return parallel integer vectors `(parent, depth)` for simple planar loops
whose interiors are disjoint or nested and whose boundaries do not cross.
Choose the smallest enclosing loop of strictly larger absolute area, using
the first child vertex off the prospective parent's boundary. A root or an
empty loop has parent and depth zero. Equal-area coincident loops remain
unrelated by this test. Input order and winding may vary.
"""
function loop_hierarchy(paths, areas=map(p -> abs(twice_signed_area(p)), paths))
	n = length(paths); parent = zeros(Int,n); depth = zeros(Int,n)
	for i in 1:n
		isempty(paths[i]) && continue
		for j in 1:n
			areas[i] < areas[j] || continue
			best = parent[i]
			iszero(best) || areas[j] < areas[best] || continue
			position = 0
			for p in paths[i]
				position = point_in_loop(p,paths[j])
				position != 0 && break
			end
			position == 1 && (parent[i] = j)
		end
	end
	for i in 1:n
		j = parent[i]
		while j != 0
			depth[i] += 1; j = parent[j]
		end
	end
	return (parent=parent,depth=depth)
end
