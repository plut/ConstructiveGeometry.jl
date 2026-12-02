push!(LOAD_PATH, "../src/")
using Documenter
include("../src/ConstructiveGeometry.jl"); using .ConstructiveGeometry
makedocs(
	pages = [
		"index.md",
		"primitives.md",
		"transformations.md",
		"operations.md",
		"meshing.md",
		"io.md",
		"extending.md",
	],
	pagesonly=true,
	doctest = false,
	remotes=nothing, # XXX
#  	repo = "github.com/plut/ConstructiveGeometry.jl.git",
	modules = [ConstructiveGeometry],
	sitename="ConstructiveGeometry.jl",
	format=Documenter.HTML(prettyurls=get(ENV,"CI",nothing) !=nothing),
	warnonly = true,
)

#  deploydocs(
#  	repo = "github.com/plut/ConstructiveGeometry.jl.git",
#  )
