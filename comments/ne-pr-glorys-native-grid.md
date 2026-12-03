GLORYS's points are at −180 + n/12 °E and −80 + n/12 °N (4320 × **2041**), but the native grid used interfaces (−180, 180) × (−80, 90) with 4320 × 2040 cells, so every cell centre sat half a cell (1/24°) from the point whose value it holds. Level centres were also up to 6.4 m off GLORYS's depths (interfaces halfway between levels).

In a regional Arctic model on GLORYS's own grid, the initial state differed from GLORYS by up to 7.4 °C and 11 g/kg where GLORYS has values. The same path feeds open boundaries, relaxation, sea surface height and sea ice.

**Change** (`GLORYS.jl` only)
- Interfaces centred on GLORYS's points (last latitude row cut at the pole); `size` 2041.
- `z_interfaces` such that cell centres are GLORYS's depths.
- New name for cached inpainted data (old caches hold shifted values).
- Test: native cell centres at the file's points, holding the file's values.

With this change, the same Arctic test agrees with GLORYS to Float32 rounding (≤ 7e-4 °C, ≤ 1e-3 g/kg).

**MWE**: NumericalEarth's own placement, with `main`'s and this PR's interfaces.

```julia
# Which GLORYS point does each cell of NumericalEarth's native grid take its value from? NumericalEarth's own placement
# (restrict: the native cells over the region; compute_bounding_indices with region_info's clamp: the file point of the
# first cell), with GLORYS's native interfaces as on `main` and as in this PR. Correct: every cell at its point.
using NumericalEarth, Dates, CopernicusMarine
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets, restrict, compute_bounding_indices
using NumericalEarth.DataWrangling.GLORYS: GLORYSDaily
import Downloads

region = BoundingBox(longitude = (0, 2), latitude = (70, 72))
md = Metadatum(:temperature; dataset = GLORYSDaily(), date = DateTime(2004, 9, 1), region)
Downloads.download(md)
λf, φf = NCDatasets.Dataset(metadata_path(md)) do ds
    Float64.(ds["longitude"][:]), Float64.(ds["latitude"][:])
end

main_interfaces = (λ = ((-180, 180), 4320), φ = ((-80, 90), 2040))
pr_interfaces   = (λ = ((-180 - 1/24, 180 - 1/24), 4320),
                   φ = (vcat(range(-80 - 1/24, step = 1/12, length = 2041), 90), 2041))

# The native cells' centres over `bounds`, and the file point each cell takes its value from
function centres_and_points(bounds, (interfaces, N), points)
    faces, n = restrict(bounds, interfaces, N)
    faces    = faces isa Tuple ? collect(range(faces[1], faces[2], length = n + 1)) : faces
    centres  = (faces[1:end-1] .+ faces[2:end]) ./ 2
    i₁, _    = compute_bounding_indices(extrema(centres), points)
    i₁       = clamp(i₁, 1, max(length(points) - n + 1, 1))
    return centres, points[i₁ .+ (0:n-1)]
end

for (name, interfaces) in (("main", main_interfaces), ("this PR", pr_interfaces))
    λc, λp = centres_and_points(region.longitude, interfaces.λ, λf)
    φc, φp = centres_and_points(region.latitude,  interfaces.φ, φf)
    println(rpad(name, 8), "cell centre ", round.((λc[10], φc[10]), digits = 4),
            " takes GLORYS's value at ", round.((λp[10], φp[10]), digits = 4),
            "; largest |offset| in the box (λ, φ): ", round.((maximum(abs, λp .- λc), maximum(abs, φp .- φc)), digits = 4), "°")
end
```

Output:
```
main    cell centre (0.7083, 70.7083) takes GLORYS's value at (0.75, 70.75); largest |offset| in the box (λ, φ): (0.0417, 0.0417)°
this PR cell centre (0.75, 70.75) takes GLORYS's value at (0.75, 70.75); largest |offset| in the box (λ, φ): (0.0, 0.0)°
```
