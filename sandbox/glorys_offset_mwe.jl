using NumericalEarth, Oceananigans, Dates, CopernicusMarine
using Oceananigans.Grids: λnode, φnode
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets
using NumericalEarth.DataWrangling.GLORYS: GLORYSDaily

md = Metadatum(:temperature; dataset = GLORYSDaily(), date = DateTime(2004, 9, 1),
               region = BoundingBox(longitude = (0, 2), latitude = (70, 72)))
T  = Field(md; inpainting = nothing)
λ, φ, θ = NCDatasets.Dataset(metadata_path(md)) do ds
    ds["longitude"][:], ds["latitude"][:], Float32.(coalesce.(ds["thetao"][:, :, :, 1], NaN))
end

i, j = 10, 10
profile = reverse(interior(T)[i, j, :])    # the cell's temperature profile, from the surface down
I, J = Tuple(findfirst(k -> isequal(θ[k, :], profile), CartesianIndices(θ[:, :, 1])))

ccc = (Center(), Center(), Center())
println("cell centre:                 ", round.(Float64.((λnode(i, j, 1, T.grid, ccc...), φnode(i, j, 1, T.grid, ccc...))), digits = 4))
println("GLORYS has this profile at:  ", round.(Float64.((λ[I], φ[J])), digits = 4))
