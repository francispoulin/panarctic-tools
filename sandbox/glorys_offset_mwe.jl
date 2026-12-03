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
    first, _ = compute_bounding_indices(extrema(centres), points)
    first    = clamp(first, 1, max(length(points) - n + 1, 1))
    return centres, points[first .+ (0:n-1)]
end

for (name, interfaces) in (("main", main_interfaces), ("this PR", pr_interfaces))
    λc, λp = centres_and_points(region.longitude, interfaces.λ, λf)
    φc, φp = centres_and_points(region.latitude,  interfaces.φ, φf)
    println(rpad(name, 8), "cell centre ", round.((λc[10], φc[10]), digits = 4),
            " takes GLORYS's value at ", round.((λp[10], φp[10]), digits = 4),
            "; largest |offset| in the box (λ, φ): ", round.((maximum(abs, λp .- λc), maximum(abs, φp .- φc)), digits = 4), "°")
end
