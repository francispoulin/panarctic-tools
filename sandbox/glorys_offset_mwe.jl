# MWE: NumericalEarth puts each GLORYS value half a cell (1/24°) east and south of where GLORYS has it.
# Needs Copernicus Marine credentials (downloads one day of thetao over a 2° × 2° box).

using NumericalEarth, Oceananigans, Dates
using Oceananigans.Grids: λnode, φnode, λnodes, φnodes
using CopernicusMarine
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets
using NumericalEarth.DataWrangling.GLORYS: GLORYSDaily

region = BoundingBox(longitude = (0, 2), latitude = (70, 72))
md = Metadatum(:temperature; dataset = GLORYSDaily(), date = DateTime(2004, 9, 1), region)
T  = Field(md; inpainting = nothing)    # GLORYS on NumericalEarth's native grid, no inpainting

# The file itself: GLORYS's points and the surface temperature at them
λf, φf, θ = NCDatasets.Dataset(metadata_path(md)) do ds
    Float64.(ds["longitude"][:]), Float64.(ds["latitude"][:]), Float64.(coalesce.(ds["thetao"][:, :, 1, 1], NaN))
end

Nz  = size(T, 3)
ccc = (Center(), Center(), Center())
for (i, j) in ((5, 5), (10, 15), (20, 8))
    value  = interior(T)[i, j, Nz]
    I      = argmin(abs.(replace(θ, NaN => Inf) .- value))   # where the file has this value
    λ, φ   = λnode(i, j, Nz, T.grid, ccc...), φnode(i, j, Nz, T.grid, ccc...)
    println("native cell centre (", round(λ, digits = 4), ", ", round(φ, digits = 4), ") holds ", value,
            ", the file's value at (", round(λf[I[1]], digits = 4), ", ", round(φf[I[2]], digits = 4), ")")
end

println("first file points: λ = ", λf[1:3], ", φ = ", φf[1:3])
println("first native centres: λ = ", λnodes(T.grid, Center())[1:3], ", φ = ", φnodes(T.grid, Center())[1:3])
