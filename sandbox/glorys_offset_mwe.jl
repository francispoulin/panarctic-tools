# MWE: where does NumericalEarth put GLORYS's values? For every cell of the native grid, the file's point that holds the
# same column (all levels: unique, unlike a single value), and its offset from the cell's centre. Correct: offset 0.
# Needs Copernicus Marine credentials (downloads one day of thetao over a 2° × 2° box).

using NumericalEarth, Oceananigans, Dates
using Oceananigans.Grids: λnodes, φnodes
using CopernicusMarine
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets
using NumericalEarth.DataWrangling.GLORYS: GLORYSDaily
using Printf

region = BoundingBox(longitude = (0, 2), latitude = (70, 72))
md = Metadatum(:temperature; dataset = GLORYSDaily(), date = DateTime(2004, 9, 1), region)
T  = Field(md; inpainting = nothing)    # GLORYS on NumericalEarth's native grid, no inpainting

λf, φf, θ = NCDatasets.Dataset(metadata_path(md)) do ds
    Float64.(ds["longitude"][:]), Float64.(ds["latitude"][:]), ds["thetao"][:, :, :, 1]
end

# A column as a key: Float32 (the field's type), NaN (land) as a fixed value, from the surface down
column_key(v) = [isnan(x) ? -999f0 : Float32(x) for x in v]

file_columns = Dict{Vector{Float32}, Tuple{Int, Int}}()
for I in axes(θ, 1), J in axes(θ, 2)
    file_columns[column_key(coalesce.(θ[I, J, :], NaN))] = (I, J)
end

λn, φn = Array(λnodes(T.grid, Center())), Array(φnodes(T.grid, Center()))
native = Array(interior(T))             # bottom level first

# Offset of the file's point from the cell's centre, in cells (1/12°), rounded (+ 0.0 turns −0.0 into 0.0)
cells(Δ) = round(12Δ, digits = 2) + 0.0
offsets, example = Dict{Tuple{Float64, Float64}, Int}(), Dict{Tuple{Float64, Float64}, String}()
unmatched = 0
for i in eachindex(λn), j in eachindex(φn)
    all(isnan, native[i, j, :]) && continue                    # land column
    IJ = get(file_columns, column_key(reverse(native[i, j, :])), nothing)
    isnothing(IJ) && (global unmatched += 1; continue)
    Δ = (cells(λf[IJ[1]] - λn[i]), cells(φf[IJ[2]] - φn[j]))
    offsets[Δ] = get(offsets, Δ, 0) + 1
    haskey(example, Δ) || (example[Δ] = @sprintf("cell centre (%.4f, %.4f) holds the column of the file's point (%.4f, %.4f)",
                                                 λn[i], φn[j], λf[IJ[1]], φf[IJ[2]]))
end

println("NumericalEarth's GLORYS longitude interfaces: ", NumericalEarth.DataWrangling.longitude_interfaces(md))
println("GLORYS thetao, 2004-09-01, 0–2°E × 70–72°N. Offset of the file's point whose column a native cell holds,")
println("from that cell's centre (in cells of 1/12°):")
for (Δ, n) in sort(collect(offsets), by = last, rev = true)
    @printf("  (%+.2f, %+.2f) cells east, north: %d cells, e.g. %s\n", Δ..., n, example[Δ])
end
unmatched > 0 && println("  no file column matches: $unmatched cells")
println(keys(offsets) == Set([(0.0, 0.0)]) ? "Every value is at its cell's centre: correct." :
                                             "Values are NOT at their cells' centres.")
