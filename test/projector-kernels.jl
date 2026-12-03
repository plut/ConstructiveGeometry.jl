include(joinpath(@__DIR__, "..", "src", "PlanarGeometry.jl"))
# Execute the production Vector/Tuple kernels while the external package is
# unavailable. StaticArrays adaptations are excluded, not replaced by mocks.
source = read(joinpath(@__DIR__,"..","src","Projectors.jl"),String)
source = replace(source,"using StaticArrays\n"=>"")
source = replace(source,r"@inline lift\(p::Projector, u::StaticVector\{2\}\) =\n\tSVector\{3,eltype\(u\)\}\(lift\(p,u.data\)\)\n"=>"")
source = replace(source,r"@inline project\(p::Projector, u::StaticVector\{3\}\) =\n\tSVector\{2,eltype\(u\)\}\(project\(p,\(u.data\)\)\)\n"=>"")
include_string(Main,source,"Projectors.jl")
include(joinpath(@__DIR__,"projectors.jl"))
