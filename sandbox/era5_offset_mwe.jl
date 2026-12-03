# Where does each cell of NumericalEarth's native ERA5 grid take its value from? Builds the native field
# (Field(metadatum), no inpainting) for one hour of 2 m temperature, globally and over two boxes, and finds, for every
# native cell, the ERA5 point (or the mean of two ERA5 rows) whose value it holds, then prints the largest offset
# between the cell's centre and that source. Correct: offset 0 everywhere (a two-row mean counts at its midpoint).
#
# Same question as GLORYS in NumericalEarth #995: ERA5's points are at 0.25° multiples (721 latitudes), its native
# cells are 1440 × 720 over (−0.125, 359.875) × (−90, 90), so cell centres sit on odd multiples of 0.125° in latitude.
#
# Needs CDS credentials (~/.cdsapirc) and CopernicusClimateDataStore, which PanArcticShenanigans does not list: run it
# in NumericalEarth's test environment (software/NumericalEarth.jl, --project=test).

using NumericalEarth, Dates, CopernicusClimateDataStore
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets
using NumericalEarth.DataWrangling.ERA5: ERA5HourlySingleLevel
using Oceananigans
import Downloads

function era5_offsets(region; date = DateTime(2005, 1, 1))
    md = Metadatum(:temperature; dataset = ERA5HourlySingleLevel(), date, region)
    Downloads.download(md)
    native = Field(md; inpainting = nothing)

    λf, φf, data = NCDatasets.Dataset(metadata_path(md)) do ds
        Float64.(ds["longitude"][:]), Float64.(ds["latitude"][:]), Float64.(coalesce.(ds["t2m"][:, :, 1], NaN))
    end
    λc = Array(λnodes(native.grid, Center()))
    φc = Array(φnodes(native.grid, Center()))
    native_values = Array(interior(native))[:, :, 1]

    # The source of one native value: a file point at latitude φf[j], or the mean of rows j and j′ at their midpoint
    function source_latitude(v, i, φ)
        nearest = sortperm(abs.(φf .- φ))[1:4]
        for j in nearest
            v ≈ data[i, j] && return φf[j]
        end
        for j in nearest, j′ in nearest
            abs(j - j′) == 1 && v ≈ (data[i, j] + data[i, j′]) / 2 && return (φf[j] + φf[j′]) / 2
        end
        return NaN
    end

    Δλ, Δφ, unmatched = 0.0, 0.0, 0
    stride = length(λc) > 200 ? 7 : 1   # every 7th column of the global grid is enough
    for n in 1:stride:length(λc), (m, φ) in enumerate(φc)
        λ = λc[n]
        i = argmin(abs.(mod.(λf .- λ .+ 180, 360) .- 180))
        Δλ = max(Δλ, abs(mod(λf[i] - λ + 180, 360) - 180))
        φsource = source_latitude(native_values[n, m], i, φ)
        isnan(φsource) ? (unmatched += 1) : (Δφ = max(Δφ, abs(φsource - φ)))
    end
    n, m = cld(length(λc), 2), cld(length(φc), 2)
    i = argmin(abs.(mod.(λf .- λc[n] .+ 180, 360) .- 180))
    return (; file = (length(λf), length(φf)), native = (length(λc), length(φc)),
              example = (round(λc[n], digits = 4), round(φc[m], digits = 4)),
              example_source = round(source_latitude(native_values[n, m], i, φc[m]), digits = 4),
              Δλ = round(Δλ, digits = 4), Δφ = round(Δφ, digits = 4), unmatched)
end

for (name, region) in (("global", nothing),
                       ("box 0–2°E, 70–72°N", BoundingBox(longitude = (0, 2), latitude = (70, 72))),
                       ("Arctic 0–10°E, 45–90°N", BoundingBox(longitude = (0, 10), latitude = (45, 90))))
    r = era5_offsets(region)
    println(rpad(name, 24), "file ", r.file, ", native ", r.native, "; cell centre ", r.example,
            " holds ERA5 at latitude ", r.example_source, "; largest |offset| (λ, φ): (", r.Δλ, ", ", r.Δφ, ")°",
            r.unmatched > 0 ? "; $(r.unmatched) cells match no file value" : "")
end
