## GLORYS values sat half a cell east and south of their place; level centres up to 6.4 m off

GLORYS12's points lie on the 1/12° lattice through (−180°, −80°): 4320 longitudes from −180 to 179.917°E and **2041** latitudes from 80°S to 90°N. NumericalEarth built GLORYS's native grid from fixed interfaces (−180, 180) × (−80, 90) with 4320 × 2040 cells, so its cell centres were at −179.958 + n/12 and −79.958 + n/12, half a cell (1/24°) east and north of the points.

- **Regional files.** `region_info` (`set_region_data.jl`) matches the file to the native cells by coordinates. For a 43–90°N file (567 rows) on 565 native cells it gives `dj = 2, di = 0`: native cell (i, j) holds file point (i, j + 2) exactly, but that cell's centre is 1/24° east and 1/24° south of the point. So every value sits half a cell east and half a cell south of where GLORYS has it.
- **The global file** (2041 rows on 2040 cells) gets `AverageNorthSouth`, pairwise averages of rows, and the same longitude offset.
- **Vertical.** `z_interfaces` puts the interfaces halfway between GLORYS's levels, so the cell centres (halfway between interfaces) are up to 6.39 m off GLORYS's depths.

Interpolated back onto GLORYS's own points, a field was the mean of a 2 × 2 block of GLORYS's values, not GLORYS. In a regional Arctic model (PanArcticShenanigans), on GLORYS's own grid and sea floor, the initial state (as `nested_ocean_model` sets it) differed from GLORYS by up to 7.4 °C and 11 g/kg in cells where GLORYS has values, e.g. 18.49 °C in GLORYS vs 12.86 °C on the Baltic coast (16.92°E, 57.25°N, 18 m). The same path feeds the open-boundary values, relaxation bands, sea surface height and sea ice.

### Change (`src/DataWrangling/GLORYS/GLORYS.jl` only)

- `longitude_interfaces` = (−180 − 1/24, 180 − 1/24); `latitude_interfaces` = the interfaces of cells centred on −80, −80 + 1/12, …, 90, the northernmost cut at the pole; `size` (4320, 2041, 50). A regional file is then matched to cells centred on its own points, and the global file needs no row averaging.
- `z_interfaces`: from the surface down, each interface is the mirror of the one above about the level between them, so every cell centre is at GLORYS's level depth. For GLORYS's 50 levels the interfaces stay increasing (thinnest cell 0.99 m) and the thicknesses change by at most 5.5 m.
- The cached inpainted data get a new name (`_inpainted_centred.jld2`): caches written before hold shifted data and would otherwise be reused silently.
- Test (`test_glorys_downloading.jl`): every native cell centre is at one of the file's longitudes, latitudes and depths, and holds the file's value there.

### Checked

Same Arctic test (GLORYS's own grid, 43–90°N, T and S on 2004-09-01), with this change:
- native cells vs the file: max |Δ| = 3e-5° in longitude, 1.2e-4 m in depth; values identical (9.5e-7, Float32);
- initial state vs GLORYS, where GLORYS has values: max |ΔT| 9e-5 to 7e-4 °C, |ΔS| 7e-5 to 1e-3 g/kg per region (was up to 7.4 °C and 11 g/kg), i.e. Float32 rounding.

### MWE

For every native cell, the file's point holding the same column (all levels, so unique) and its offset from the cell's centre. On `main`, every cell holds the column of the point half a cell west and half a cell north of its centre; with this PR, of the point at its centre.

```julia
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
```

### Not changed here

Other datasets with hard-coded interfaces may have the same issue if their files' points are not cell centres of those interfaces (e.g. `ORCA` also uses (−80, 90)); not checked.
