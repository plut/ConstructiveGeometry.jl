using Documenter
using ConstructiveGeometry
# CI can link to the precise source revision even in a shallow checkout.
remotes = if haskey(ENV, "GITHUB_REPOSITORY") && haskey(ENV, "GITHUB_SHA")
	Dict(".." => (Documenter.Remotes.GitHub(ENV["GITHUB_REPOSITORY"]),
		ENV["GITHUB_SHA"]))
end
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
	remotes=remotes,
	modules = [ConstructiveGeometry],
	sitename="ConstructiveGeometry.jl",
	format=Documenter.HTML(prettyurls=get(ENV, "CI", nothing) != nothing,
		edit_link=:commit),
	warnonly = [:missing_docs],
)

#  deploydocs(
#  	repo = "github.com/plut/ConstructiveGeometry.jl.git",
#  )
