# Independent exact candidate enumeration, for small integer triangles only.
using Test, StaticArrays, LinearAlgebra
if !isdefined(@__MODULE__, :TriangleIntersections)
	include(joinpath(@__DIR__, "..", "src", "TriangleIntersections.jl"))
	const TI = TriangleIntersections
end
using Random
rdet(a, b) = a[1]*b[2]-a[2]*b[1]
rvec(p) = Rational{BigInt}.(collect(p))
function inside2(p, t)
	s = sign(rdet(t[2]-t[1], t[3]-t[1]))
	return all(s*rdet(t[mod1(i+1, 3)]-t[i], p-t[i]) ≥ 0 for i in 1:3)
end
function hull2(points)
	p = sort!(unique(points); by=Tuple)
	length(p) ≤ 2 && return p
	lo = typeof(p)(); hi = typeof(p)()
	for (dst, src) in ((lo, p), (hi, reverse(p)))
		for q in src
			while length(dst) ≥ 2 && rdet(dst[end]-dst[end-1], q-dst[end]) ≤ 0
				pop!(dst)
			end
			push!(dst, q)
		end
	end
	return [lo[1:end-1]; hi[1:end-1]]
end
function oracle2(a, b)
	pts = [p for p in a if inside2(p, b)]
	append!(pts, [p for p in b if inside2(p, a)])
	for i in 1:3, j in 1:3
		p, q = a[i], a[mod1(i+1, 3)]; r, s = b[j], b[mod1(j+1, 3)]
		u, v, w = q-p, s-r, r-p; d = rdet(u, v)
		iszero(d) && continue
		t, z = rdet(w, v)/d, rdet(w, u)/d
		0 ≤ t ≤ 1 && 0 ≤ z ≤ 1 && push!(pts, p+t*u)
	end
	return hull2(pts)
end
function oracle3(a, b)
	n, m = cross(a[2]-a[1], a[3]-a[1]), cross(b[2]-b[1], b[3]-b[1])
	if all(iszero(dot(n, p-a[1])) for p in b)
		k = argmax(abs.(n)); axes = [i for i in 1:3 if i != k]
		poly = oracle2(map(p->p[axes], a), map(p->p[axes], b))
		return map(poly) do p
			q = copy(a[1]); q[axes] = p
			q[k] = a[1][k]-sum(n[i]*(q[i]-a[1][i]) for i in axes)/n[k]
			q
		end
	end
	pts = Vector{Rational{BigInt}}[]
	for (u, v, normal) in ((a, b, m), (b, a, n))
		axes = [i for i in 1:3 if i != argmax(abs.(normal))]
		v2 = map(p->p[axes], v)
		for i in 1:3
			p, q = u[i], u[mod1(i+1, 3)]
			dp, dq = dot(normal, p-v[1]), dot(normal, q-v[1])
			if dp == 0 && inside2(p[axes], v2)
				push!(pts, p)
			elseif dp*dq < 0
				r = p+dp/(dp-dq)*(q-p)
				inside2(r[axes], v2) && push!(pts, r)
			end
		end
	end
	unique!(pts)
	length(pts) ≤ 2 && return pts
	sort!(pts; by=Tuple)
	return [first(pts), last(pts)]
end
function samepoints(result, expected; atol=1e-9)
	length(result) == length(expected) || return false
	remaining = map(q -> Float64.(q), expected)
	for (p, _) in result
		i = findfirst(q -> norm(p - q) ≤ atol, remaining)
		isnothing(i) && return false
		deleteat!(remaining, i)
	end
	return true
end
@testset "Intersection points match the rational construction" begin
	rng = MersenneTwister(1947)
	for dim in (2, 3), _ in 1:400
		# Embed the planar cases to exercise projection and lifting too.
		a, b = ntuple(2) do _
			ntuple(3) do _
				x, y, z = rand(rng, -8:8, 3)
				SA[Float64(x), Float64(y), dim == 2 ? 0. : Float64(z)]
			end
		end
		any(iszero(cross(q - p, r - p)) for (p, q, r) in (a, b)) &&
			continue
		expected = oracle3(map(rvec, a), map(rvec, b))
		@test samepoints(TI.inter(a, b), expected)
		@test samepoints(TI.inter(b, a), expected)
	end
end
