using Test, StaticArrays

@testset "Clipper offsets preserve every component" begin
	q = [SA[0., 0.], SA[2., 0.], SA[2., 2.], SA[0., 2.]]
	paths = [q, [p + SA[8., 0.] for p in q]]
	radii = [.25, .5]
	for (r, contours) in zip(radii, G.Shapes.offset(paths, radii))
		@test contours == G.Shapes.offset(paths, r)
		@test length(contours) == 2
	end
end

