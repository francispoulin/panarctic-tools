# Slide 15, "too much momentum through the ice?": the twins against the reference hindcast, on the Arctic ice pack only.
# Replaces twin_maps / twin_fields for the slide (those stay as extras).
#
#   twin_story_maps_<yyyy-mm>   2 rows × (1 + twins) columns, cropped to the ice pack north of 66°N (mean ice cover
#                               ≥ 15 % in the reference), places labelled:
#                                 row 1: ice speed, reference | each twin − reference
#                                 row 2: sea level η minus its mean over the pack, reference (with the path of the
#                                        head line drawn) | each twin − reference
#                               Open water (Nordic Seas, Labrador Sea) is left out: their eddies differ between runs and
#                               only add speckle to the differences.
#   twin_story_head_<yyyy-mm>   η along one path, Beaufort Gyre → Amundsen Gulf → Parry Channel → Lancaster Sound →
#                               northern Baffin Bay, relative to the northern-Baffin box (so each curve ends at 0 and its
#                               value at the Beaufort box is the head that drives the Lancaster outflow), one line per run
#   twin_story_<yyyy-mm>.md     per run: days, mean ice speed over the pack, head (Beaufort east − Baffin north box), for
#                               the speaker notes
#
# Monthly means of the daily output, on the model's own grid (the same in every run: no regridding). Runs that do not
# exist yet, or have no days in the month, are skipped with a warning; the continuation of the 1.4e-3 twin (253) stands
# in for it from January 2005. The month: twin_story_month = Date(2004, 12) before the include (default December 2004).
# The boxes are archipelago.jl's (beaufort_east, baffin_north), so the heads compare with its report.

include(joinpath(@__DIR__, "common.jl"))
using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode          # not exported
using Oceananigans.Operators: Azᶜᶜᶜ

const ts_root  = "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-098/output"
const ts_start = DateTime(2004, 9, 1)            # every run's clock starts on 1 Sep 2004 (the continuation's too)
const ts_month = isdefined(Main, :twin_story_month) ? Main.twin_story_month : Date(2004, 12)

# key, title, folders (the first with days in the month is used), colour, marker, line style
const ts_runs = [
    ("reference", "Reference hindcast\nC = 1.63 × 10⁻³, P* = 2 × 10⁴ N/m²",
     ["hindcast_2004_2006_7p5km_nz50_albedo_ib_cd1e-3"], "#000000", :circle, :solid),
    ("airice", "air–ice C = 1.4 × 10⁻³\n(NEMO 3.6 / LIM2: momentum, heat, vapour)",
     ["sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_airice1p4e-3", "dec2004_apr2005_7p5km_nz50_albedo_ib_cd1e-3_airice1p4e-3"],
     "#0072B2", :rect, :dash),
    ("pstar", "ice strength P* = 4 × 10⁴ N/m²\n(twice as strong)",
     ["sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_pstar4e4"], "#E69F00", :diamond, :dot),
    ("airicemom", "wind stress on ice halved\n(momentum C = 0.8 × 10⁻³ only)",
     ["sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_airicemom0p8e-3",
      "dec2004_apr2005_7p5km_nz50_albedo_ib_cd1e-3_airicemom0p8e-3",
      "apr2005_aug2006_7p5km_nz50_albedo_ib_cd1e-3_airicemom0p8e-3"], "#D55E00", :utriangle, :dashdot)]

# archipelago.jl's sea-level boxes (longitude range, latitude range)
const ts_boxes = (beaufort_east = ((-135.0, -122.0), (72.0, 75.0)), baffin_north = ((-78.0, -62.0), (74.5, 77.0)))

# The head line: waypoints (longitude, latitude, label or "")
const ts_path = [(-150.0, 75.0, "Beaufort\nGyre"), (-128.5, 73.5, "Beaufort\nbox"), (-123.0, 74.4, ""),
                 (-117.0, 74.6, "M'Clure\nStrait"), (-107.0, 74.3, "Viscount\nMelville"), (-94.0, 74.3, "Barrow\nStrait"),
                 (-84.0, 74.2, "Lancaster\nSound"), (-76.0, 74.9, ""), (-70.0, 75.7, "Baffin\nbox")]

# Places named on the maps
const ts_places = [("Beaufort Gyre", -148.0, 76.5), ("Alaska", -152.0, 69.5), ("Canadian\nArchipelago", -103.0, 76.5),
                   ("Lancaster\nSound", -84.0, 73.2), ("Baffin\nBay", -66.0, 72.5), ("Greenland", -40.0, 76.0),
                   ("Fram\nStrait", 0.0, 79.5), ("Siberia", 120.0, 70.0), ("Chukchi\nSea", -170.0, 71.5)]

#####
##### Reading: monthly means of 2D daily output
#####

function ts_month_mean(path, name)
    isfile(path) || return nothing
    fts = FieldTimeSeries(path, name; backend = OnDisk())
    days = [ts_start + Second(round(Int, t)) - Hour(12) for t in fts.times]   # middle of each daily average
    picks = findall(d -> Date(year(d), month(d)) == ts_month && d > ts_start, days)
    isempty(picks) && return nothing
    total = zeros(size(interior(fts[first(picks)]), 1), size(interior(fts[first(picks)]), 2))
    for n in picks
        total .+= Float64.(interior(fts[n])[:, :, 1])
    end
    return (; mean = total ./ length(picks), grid = fts.grid, ndays = length(picks))
end

ts_centre_x(a, Nx) = size(a, 1) == Nx + 1 ? (a[1:end-1, :] .+ a[2:end, :]) ./ 2 : a
ts_centre_y(a, Ny) = size(a, 2) == Ny + 1 ? (a[:, 1:end-1] .+ a[:, 2:end]) ./ 2 : a

function ts_read(folder)
    ocean, ice = joinpath(ts_root, folder, "arctic_ocean.jld2"), joinpath(ts_root, folder, "arctic_sea_ice.jld2")
    η = ts_month_mean(ocean, "η")
    isnothing(η) && return nothing
    u, v, a = ts_month_mean(ice, "uᵢ"), ts_month_mean(ice, "vᵢ"), ts_month_mean(ice, "ℵ")
    any(isnothing, (u, v, a)) && return nothing
    Nx, Ny = size(η.mean)
    speed = 100 .* hypot.(ts_centre_x(u.mean, Nx), ts_centre_y(v.mean, Ny))   # cm/s
    return (; η = 100 .* η.mean, speed, ℵ = a.mean, grid = η.grid, ndays = η.ndays, folder)
end

ts = Dict{String, Any}()
for r in ts_runs
    key, folders = r[1], r[3]
    for folder in folders
        d = ts_read(folder)
        isnothing(d) && continue
        ts[key] = d
        @info "$key: $(d.ndays) days of $(Dates.format(ts_month, "u yyyy")) from $folder"
        break
    end
    haskey(ts, key) || @warn "$key: no run with days in $(Dates.format(ts_month, "u yyyy")) (skipped): $(join(folders, ", "))"
end
haskey(ts, "reference") || error("The reference hindcast has no days in $(Dates.format(ts_month, "u yyyy"))")
ts_shown = [r for r in ts_runs if haskey(ts, r[1])]
ts_twins = filter(r -> r[1] != "reference", ts_shown)

#####
##### Grid: coordinates, land, the pack, the crop window
#####

ref  = ts["reference"]
grid = ref.grid
Nx, Ny = size(ref.η)
Λ = [mod(λnode(i, j, 1, grid, Center(), Center(), Center()) + 180, 360) - 180 for i in 1:Nx, j in 1:Ny]
Φ = [φnode(i, j, 1, grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]
A = [Azᶜᶜᶜ(i, j, 1, grid) for i in 1:Nx, j in 1:Ny]
zb = grid.immersed_boundary.bottom_height
const land = [zb[i, j, 1] >= 0 for i in 1:Nx, j in 1:Ny]
pack = .!land .& (ref.ℵ .>= 0.15) .& (Φ .>= 66)
any(pack) || error("No ice pack in the reference in $(Dates.format(ts_month, "u yyyy"))")

ts_unit(λ, φ) = (cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ))
const ts_X = [ts_unit(Λ[i, j], Φ[i, j]) for i in 1:Nx, j in 1:Ny]
# Nearest cell centre to (λ, φ) (wet cells only if `wet`), and its distance (km)
function ts_nearest(λ, φ; wet = false)
    p = ts_unit(λ, φ)
    best, I = -2.0, CartesianIndex(1, 1)
    for J in CartesianIndices(ts_X)
        wet && land[J] && continue
        x = ts_X[J]
        c = p[1] * x[1] + p[2] * x[2] + p[3] * x[3]
        c > best && (best = c; I = J)
    end
    return I, 6371 * acos(clamp(best, -1.0, 1.0))
end

ts_box(b) = .!land .& (b[1][1] .<= Λ .<= b[1][2]) .& (b[2][1] .<= Φ .<= b[2][2])
ts_box_mask = Dict(k => ts_box(getproperty(ts_boxes, k)) for k in keys(ts_boxes))
ts_box_mean(field, k) = (m = ts_box_mask[k] .& isfinite.(field); sum(field[m] .* A[m]) / sum(A[m]))
ts_pack_mean(field) = (m = pack .& isfinite.(field); sum(field[m] .* A[m]) / sum(A[m]))

# Crop to the pack, 10 cells of margin
Ip = findall(pack)
ts_irange = max(1, minimum(I[1] for I in Ip) - 10):min(Nx, maximum(I[1] for I in Ip) + 10)
ts_jrange = max(1, minimum(I[2] for I in Ip) - 10):min(Ny, maximum(I[2] for I in Ip) + 10)
crop(a) = a[ts_irange, ts_jrange]

#####
##### The head line
#####

# Samples every ~5 km along straight lines in longitude–latitude between the waypoints; each on its nearest wet cell
# (dropped if that is more than 20 km away); consecutive repeats of a cell dropped
function ts_path_cells()
    cells, distance, ticks = CartesianIndex{2}[], Float64[], Tuple{Float64, String}[]
    travelled = 0.0
    previous = nothing
    for s in 1:length(ts_path) - 1
        (λ₁, φ₁, label₁), (λ₂, φ₂, _) = ts_path[s], ts_path[s + 1]
        length_km = 6371 * acos(clamp(sum(ts_unit(λ₁, φ₁) .* ts_unit(λ₂, φ₂)), -1.0, 1.0))
        isempty(label₁) || push!(ticks, (travelled, label₁))
        n = max(2, ceil(Int, length_km / 5))
        for q in 0:n-1
            λ, φ = λ₁ + (λ₂ - λ₁) * q / n, φ₁ + (φ₂ - φ₁) * q / n
            here = (λ, φ)
            isnothing(previous) ||
                (travelled += 6371 * acos(clamp(sum(ts_unit(previous...) .* ts_unit(here...)), -1.0, 1.0)))
            previous = here
            I, d = ts_nearest(λ, φ; wet = true)
            d > 20 && continue
            (!isempty(cells) && cells[end] == I) && continue
            push!(cells, I); push!(distance, travelled)
        end
    end
    λₑ, φₑ, labelₑ = ts_path[end]
    travelled += 6371 * acos(clamp(sum(ts_unit(previous...) .* ts_unit(λₑ, φₑ)), -1.0, 1.0))
    push!(ticks, (travelled, labelₑ))
    return cells, distance, ticks
end
ts_cells, ts_distance, ts_ticks = ts_path_cells()
@info "Head line: $(length(ts_cells)) cells over $(round(Int, last(ts_distance))) km"

for r in ts_shown
    key = r[1]
    d = ts[key]
    η = copy(d.η); η[land] .= NaN
    ηb = ts_box_mean(η, :baffin_north)
    ts[key] = merge(d, (; along = [η[I] - ηb for I in ts_cells],
                          head = ts_box_mean(η, :beaufort_east) - ηb,
                          ice_speed = ts_pack_mean(ifelse.(d.ℵ .>= 0.15, d.speed, NaN))))
end
ref = ts["reference"]   # with its head line and head

#####
##### GLORYS12 along the same line: monthly mean zos from its domain-wide daily files (analysis/download_glorys.jl,
##### the files arctic_budget.jl reads), nearest GLORYS point to each model cell of the line; boxes as archipelago.jl
#####

using NumericalEarth
using NumericalEarth.DataWrangling: BoundingBox, Metadatum, NCDatasets, metadata_path, default_download_directory
using NumericalEarth.DataWrangling.GLORYS: GLORYSDaily, GLORYS_dataset_variable_names

const ts_glorys_region = BoundingBox(longitude = (-180, 180), latitude = (43, 90))   # domain.jl's φ_south = 43
const ts_glorys_dir = default_download_directory(GLORYSDaily())    # NUMERICALEARTH_DATA_DIRECTORY (ocean_setup)

function ts_glorys_month()
    days = Date(year(ts_month), month(ts_month), 1):Day(1):lastdayofmonth(ts_month)
    total, n, lon, lat = nothing, 0, nothing, nothing
    for d in days
        path = metadata_path(Metadatum(:free_surface; dataset = GLORYSDaily(), date = DateTime(d), region = ts_glorys_region,
                                       dir = ts_glorys_dir))
        isfile(path) || (@warn "GLORYS zos not on disk for $d (skipped): $path"; continue)
        NCDatasets.Dataset(path) do ds
            var = ds[GLORYS_dataset_variable_names[:free_surface]]
            data = Float64.(coalesce.(ndims(var) == 3 ? var[:, :, 1] : var[:, :], NaN))
            isnothing(lon) && (lon = Float64.(ds["longitude"][:]); lat = Float64.(ds["latitude"][:]))
            total = isnothing(total) ? data : total .+ data
        end
        n += 1
    end
    n == 0 && return nothing
    @info "GLORYS zos: $n days of $(Dates.format(ts_month, "u yyyy"))"
    return (; lon, lat, η = 100 .* total ./ n, ndays = n)   # cm
end

# Value at the GLORYS point nearest (λ, φ), or the nearest wet one within 3 points
function ts_glorys_at(g, λ, φ)
    i, j = argmin(abs.(g.lon .- λ)), argmin(abs.(g.lat .- φ))
    best, value = Inf, NaN
    for di in -3:3, dj in -3:3
        ii, jj = clamp(i + di, 1, length(g.lon)), clamp(j + dj, 1, length(g.lat))
        isfinite(g.η[ii, jj]) || continue
        d = hypot((g.lon[ii] - λ) * cosd(φ), g.lat[jj] - φ)
        d < best && (best = d; value = g.η[ii, jj])
    end
    return value
end

function ts_glorys_box(g, b)
    total = area = 0.0
    for (j, φ) in enumerate(g.lat), (i, λ) in enumerate(g.lon)
        (b[1][1] <= λ <= b[1][2] && b[2][1] <= φ <= b[2][2] && isfinite(g.η[i, j])) || continue
        total += g.η[i, j] * cosd(φ); area += cosd(φ)
    end
    return total / area
end

#####
##### The model's inverse barometer. The runs feel JRA55's air pressure, so their η carries the static response
##### −(pᵃ − ⟨pᵃ⟩)/(ρ₀g) (about −1 cm per hPa); GLORYS's η does not (no pressure forcing). What drives the flow is
##### η + pᵃ/(ρ₀g), so the model's profile is shown as that (relative to the Baffin box, ⟨pᵃ⟩ cancels): the same
##### correction for every run (same weather), so twin − reference is unchanged. JRA55's 3-hourly sea-level pressure,
##### the month's mean, nearest JRA55 point (1.25°: pressure is smooth).
#####

using Downloads: Downloads
using NumericalEarth: MultiYearJRA55

const ts_ρ₀g = 1026 * 9.81

function ts_jra55_pressure_month()
    metadatum = Metadatum(:sea_level_pressure; dataset = MultiYearJRA55(), date = DateTime(year(ts_month), month(ts_month), 1))
    path = Downloads.download(metadatum)   # NumericalEarth's cache: only if missing
    path = path isa AbstractVector ? first(path) : path
    NCDatasets.NCDataset(path) do ds
        λ, φ = Float64.(ds["lon"][:]), Float64.(ds["lat"][:])
        times = DateTime.(ds["time"][:])
        n = findall(t -> Date(year(t), month(t)) == ts_month, times)
        isempty(n) && error("JRA55 $path has no times in $(Dates.format(ts_month, "u yyyy"))")
        js = findall(>=(60), φ)
        psl = Float64.(ds["psl"][:, first(js):last(js), first(n):last(n)])
        @info "JRA55 pressure: $(length(n)) times of $(Dates.format(ts_month, "u yyyy")) from $path"
        return (; lon = λ, lat = φ[first(js):last(js)], p = dropdims(sum(psl; dims = 3); dims = 3) ./ size(psl, 3))
    end
end
ts_p = ts_jra55_pressure_month()
ts_p_at(λ, φ) = ts_p.p[argmin(abs.(ts_p.lon .- mod(λ, 360))), argmin(abs.(ts_p.lat .- φ))]
function ts_p_box(b)
    total = area = 0.0
    for (j, φ) in enumerate(ts_p.lat), (i, λ) in enumerate(ts_p.lon)
        λ180 = mod(λ + 180, 360) - 180
        (b[1][1] <= λ180 <= b[1][2] && b[2][1] <= φ <= b[2][2]) || continue
        total += ts_p.p[i, j] * cosd(φ); area += cosd(φ)
    end
    return total / area
end
ts_pb = ts_p_box(ts_boxes.baffin_north)
ts_ib_along = [100 * (ts_p_at(Λ[I], Φ[I]) - ts_pb) / ts_ρ₀g for I in ts_cells]   # cm, added to the model's η
ts_ib_head  = 100 * (ts_p_box(ts_boxes.beaufort_east) - ts_pb) / ts_ρ₀g
@info @sprintf("Inverse barometer: mean pressure Beaufort box − Baffin box = %.1f hPa, so the model's head gains %+.1f cm",
               ts_ib_head * ts_ρ₀g / 1e4, ts_ib_head)
for r in ts_shown
    d = ts[r[1]]
    ts[r[1]] = merge(d, (; along_raw = d.along, head_raw = d.head,
                          along = d.along .+ ts_ib_along, head = d.head + ts_ib_head))
end
ref = ts["reference"]

ts_glorys_field = ts_glorys_month()
ts_glorys = let g = ts_glorys_field
    if isnothing(g)
        @warn "No GLORYS zos for $(Dates.format(ts_month, "u yyyy")): the sea-level profile without GLORYS12"
        nothing
    else
        ηb = ts_glorys_box(g, ts_boxes.baffin_north)
        (; along = [ts_glorys_at(g, Λ[I], Φ[I]) - ηb for I in ts_cells],
           head = ts_glorys_box(g, ts_boxes.beaufort_east) - ηb, ndays = g.ndays)
    end
end

#####
##### Figure 1: maps
#####

set_theme!(slide_theme())
month_label = Dates.format(ts_month, "U yyyy")
ts_title = Dict(r[1] => r[2] for r in ts_runs)

function ts_map!(fig, r, c, title, field, colorrange, colormap)
    ax = Axis(fig[r, c]; aspect = DataAspect(), title, titlesize = 20)
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, crop(Float64.(land)); colormap = [:white, :grey80], colorrange = (0, 1))
    hm = heatmap!(ax, crop(field); colormap, colorrange, nan_color = :transparent)
    return ax, hm
end
function ts_label_places!(ax)
    for (name, λ, φ) in ts_places
        I, _ = ts_nearest(λ, φ)
        (I[1] in ts_irange && I[2] in ts_jrange) || continue
        text!(ax, I[1] - first(ts_irange) + 1, I[2] - first(ts_jrange) + 1; text = name, align = (:center, :center),
              fontsize = 15, font = :bold, color = :black)
    end
end
on_pack(field) = ifelse.(pack, field, NaN)

# Columns: reference, its colour bar, the twins, their colour bar. Which twins: twin_story_maps_twins = ["airice",
# "airicemom"] before the include (keys of ts_runs; default all that have the month); the colour range of the
# differences: twin_story_maps_range = 6 (cm/s and cm; default 4)
ts_map_keys  = isdefined(Main, :twin_story_maps_twins) ? Main.twin_story_maps_twins : [r[1] for r in ts_twins]
ts_map_twins = filter(r -> r[1] in ts_map_keys, ts_twins)
ts_map_range = isdefined(Main, :twin_story_maps_range) ? Float64(Main.twin_story_maps_range) : 4.0
ntw = length(ts_map_twins)
fig = Figure(size = (430 * (1 + ntw) + 260, 1000))
hm_diff = nothing
# Row 1: ice speed
ax, hm = ts_map!(fig, 1, 1, ts_title["reference"] * "\nice speed", on_pack(ref.speed), (0, 20), :viridis)
ts_label_places!(ax)
Colorbar(fig[1, 2], hm; label = "ice speed |ū| (cm/s)", height = Relative(0.75))
for (c, r) in enumerate(ts_map_twins)
    global hm_diff
    _, hm_diff = ts_map!(fig, 1, 2 + c, ts_title[r[1]] * "\nminus reference", on_pack(ts[r[1]].speed .- ref.speed),
                         (-ts_map_range, ts_map_range), Reverse(:RdBu))
end
isnothing(hm_diff) || Colorbar(fig[1, 3 + ntw], hm_diff; label = "twin − reference (cm/s)", height = Relative(0.75))
# Row 2: sea level, each run minus its own mean over the pack
η_rel(d) = (η = on_pack(d.η); η .- ts_pack_mean(η))
ax, hm = ts_map!(fig, 2, 1, "sea level η\nminus its mean over the pack", η_rel(ref), (-30, 30), Reverse(:RdBu))
lines!(ax, [I[1] - first(ts_irange) + 1 for I in ts_cells], [I[2] - first(ts_jrange) + 1 for I in ts_cells];
       color = :black, linewidth = 2.5, linestyle = :dash)
Colorbar(fig[2, 2], hm; label = "η (cm)", height = Relative(0.75))
for (c, r) in enumerate(ts_map_twins)
    global hm_diff
    _, hm_diff = ts_map!(fig, 2, 2 + c, "", η_rel(ts[r[1]]) .- η_rel(ref), (-ts_map_range, ts_map_range), Reverse(:RdBu))
end
isnothing(hm_diff) || Colorbar(fig[2, 3 + ntw], hm_diff; label = "twin − reference (cm)", height = Relative(0.75))
Label(fig[0, 1:3 + ntw], "Monthly means, $month_label, where the reference has ≥ 15 % ice. Every run starts from GLORYS12 " *
      "on 1 Sep 2004 and differs from the reference in one setting.\nDashed: the line of the sea-level profile"; fontsize = 18)
colgap!(fig.layout, 10); rowgap!(fig.layout, 6)
ts_name = Dates.format(ts_month, "yyyy-mm")
save_slide("twin_story_maps_$ts_name", fig)

# The same maps for the slide (twin_story_maps_slide_<yyyy-mm>): short titles, a row label per row, one heading over
# the differences, fewer place names in white with a dark outline, no caption (what each run is goes in the speaker
# notes). Same runs, colour ranges and crop as above.
const ts_short_title = Dict("reference" => "Reference", "airice" => "NEMO's drag\nC = 1.4 × 10⁻³",
                            "pstar" => "Ice twice as strong\nP* = 4 × 10⁴ N/m²", "airicemom" => "Half the wind stress\nC = 0.8 × 10⁻³")
const ts_slide_places = [("Beaufort\nGyre", -148.0, 76.5), ("Archipelago", -103.0, 76.5),
                         ("Fram\nStrait", 0.0, 79.5), ("Siberia", 125.0, 74.0)]
function ts_slide_map!(fig, r, c, title, field, colorrange, colormap)
    ax = Axis(fig[r, c]; aspect = DataAspect(), title, titlesize = 40, titlegap = 10)
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, crop(Float64.(land)); colormap = [:white, :grey80], colorrange = (0, 1))
    hm = heatmap!(ax, crop(field); colormap, colorrange, nan_color = :transparent)
    return ax, hm
end
function ts_slide_places!(ax)
    for (name, λ, φ) in ts_slide_places
        I, _ = ts_nearest(λ, φ)
        (I[1] in ts_irange && I[2] in ts_jrange) || continue
        text!(ax, I[1] - first(ts_irange) + 1, I[2] - first(ts_jrange) + 1; text = name, align = (:center, :center),
              fontsize = 34, font = :bold, color = :white, strokecolor = (:black, 0.9), strokewidth = 3)
    end
end
# Colour ranges of the differences on the slide, one per row (ice speed cm/s, sea level cm):
# twin_story_maps_slide_range = (8, 8) before the include; default (8, 8), wider than the extras' ±4 so the
# half-stress twin does not saturate. Column titles in each run's colour (as its bars and lines on the other slides);
# the reference's title in the deck's navy (its colour on the gateway and profile slides).
ts_slide_range = isdefined(Main, :twin_story_maps_slide_range) ? Float64.(Tuple(Main.twin_story_maps_slide_range)) : (8.0, 8.0)
ts_slide_navy = "#1F2A44"
ts_cb(fig, pos, hm, label, ticks) = Colorbar(fig[pos...], hm; label, ticks, height = Relative(0.8), labelsize = 36,
                                             ticklabelsize = 32, width = 28)
ts_sym_ticks(m) = (t = m / 2; [-m, -t, 0, t, m])
fig = Figure(size = (480 * (1 + ntw) + 420, 1080))
hm_diff = nothing
ax, hm = ts_slide_map!(fig, 1, 1, ts_short_title["reference"], on_pack(ref.speed), (0, 20), :viridis)
ax.titlecolor = ts_slide_navy
ts_slide_places!(ax)
ts_cb(fig, (1, 2), hm, "ice speed (cm/s)", [0, 5, 10, 15, 20])
for (c, r) in enumerate(ts_map_twins)
    global hm_diff
    ax_t, hm_diff = ts_slide_map!(fig, 1, 2 + c, get(ts_short_title, r[1], r[1]), on_pack(ts[r[1]].speed .- ref.speed),
                                  (-ts_slide_range[1], ts_slide_range[1]), Reverse(:RdBu))
    ax_t.titlecolor = r[4]
end
isnothing(hm_diff) || ts_cb(fig, (1, 3 + ntw), hm_diff, "change (cm/s)\nblue = slower", ts_sym_ticks(ts_slide_range[1]))
ax, hm = ts_slide_map!(fig, 2, 1, "", η_rel(ref), (-30, 30), Reverse(:RdBu))
lines!(ax, [I[1] - first(ts_irange) + 1 for I in ts_cells], [I[2] - first(ts_jrange) + 1 for I in ts_cells];
       color = :black, linewidth = 3, linestyle = :dash)
ts_cb(fig, (2, 2), hm, "sea level (cm)", [-30, -15, 0, 15, 30])
for (c, r) in enumerate(ts_map_twins)
    global hm_diff
    _, hm_diff = ts_slide_map!(fig, 2, 2 + c, "", η_rel(ts[r[1]]) .- η_rel(ref), (-ts_slide_range[2], ts_slide_range[2]),
                               Reverse(:RdBu))
end
isnothing(hm_diff) || ts_cb(fig, (2, 3 + ntw), hm_diff, "change (cm)\nred = higher", ts_sym_ticks(ts_slide_range[2]))
Label(fig[1, 0], "Ice speed"; rotation = π / 2, fontsize = 40, font = :bold, tellheight = false)
Label(fig[2, 0], "Sea level"; rotation = π / 2, fontsize = 40, font = :bold, tellheight = false)
ntw > 0 && Label(fig[0, 3:2 + ntw], "Change from the reference"; fontsize = 40, font = :bold)
colgap!(fig.layout, 12); rowgap!(fig.layout, 8)
save_slide("twin_story_maps_slide_$ts_name", fig)

#####
##### Figure 2: η along the head line
#####

fig = Figure(size = (1500, 700))
ax = Axis(fig[1, 1]; xlabel = "distance along the line (km)",
          ylabel = "sea level − its northern-Baffin value (cm)",
          title = "Sea level from the Beaufort Gyre through Parry Channel to Baffin Bay, $month_label (monthly mean)")
hlines!(ax, [0]; color = (:black, 0.3))
for (x, _) in ts_ticks
    vlines!(ax, [x]; color = (:black, 0.15))
end
every = max(1, length(ts_distance) ÷ 12)
if !isnothing(ts_glorys)
    lines!(ax, ts_distance, ts_glorys.along; color = "#7f7f7f", linestyle = :dash, linewidth = 4, label = "GLORYS12")
    scatter!(ax, ts_distance[1:every:end], ts_glorys.along[1:every:end]; color = "#7f7f7f", marker = :star5,
             markersize = 16)
end
for (key, _, _, color, marker, linestyle) in ts_shown
    d = ts[key]
    label = replace(ts_title[key], "\n" => " ")
    lines!(ax, ts_distance, d.along; color, linestyle, linewidth = 3, label)
    scatter!(ax, ts_distance[1:every:end], d.along[1:every:end]; color, marker, markersize = 13)
end
ymax = maximum(vcat([maximum(filter(isfinite, ts[r[1]].along)) for r in ts_shown],
                    isnothing(ts_glorys) ? Float64[] : [maximum(filter(isfinite, ts_glorys.along))]))
for (x, label) in ts_ticks
    text!(ax, x, ymax; text = label, align = (:center, :bottom), fontsize = 15)
end
ylims!(ax, nothing, ymax * 1.25 + 1)
axislegend(ax; position = :lb, labelsize = 16, merge = true)
Label(fig[2, 1], "Model: η + pᵃ/(ρ₀g), its sea level without the inverse-barometer response to JRA55's pressure " *
      @sprintf("(here %+.1f cm at the Beaufort box), as GLORYS12's η has none.\n", ts_ib_head) *
      "Each run's monthly mean; GLORYS12 at its point nearest each model cell"; fontsize = 15, tellwidth = false)
save_slide("twin_story_head_$ts_name", fig)

#####
##### Figure 2b: the profile for the slide (twin_story_head_slide_<yyyy-mm>). Reference and GLORYS12 bold, the maps'
##### twins (twin_story_maps_twins) thin; place names as the x ticks; the drop from the gyre centre onto the Beaufort
##### shelf marked for the reference and GLORYS12; the gap between them downstream of the shelf shaded. No title, no
##### markers, no caption (the inverse-barometer note goes in the speaker notes). GLORYS12 not smoothed.
##### The two drop brackets sit twin_story_drop_dx = (60, 230) km right of the shelf tick (reference, GLORYS12).
#####

const ts_slide_tick_names = Dict("Beaufort\nGyre" => "Beaufort\nGyre", "Beaufort\nbox" => "Beaufort\nshelf",
                                 "M'Clure\nStrait" => "M'Clure\nStrait", "Viscount\nMelville" => "Viscount\nMelville",
                                 "Barrow\nStrait" => "Barrow\nStrait", "Lancaster\nSound" => "Lancaster\nSound",
                                 "Baffin\nbox" => "Baffin\nBay")
# The gateway slide's colours (runs.toml, common.jl): reference navy, GLORYS12 grey; GLORYS12's numbers in a darker
# grey so they read on a slide
ts_navy, ts_grey, ts_grey_text = "#1F2A44", glorys_c, "#555555"
ts_drop_dx = isdefined(Main, :twin_story_drop_dx) ? Main.twin_story_drop_dx : (60.0, 230.0)
ts_k_at(x) = argmin(abs.(ts_distance .- x))
ts_k_gyre, ts_k_shelf = ts_k_at(ts_ticks[1][1]), ts_k_at(ts_ticks[2][1])
ts_x_shelf = ts_distance[ts_k_shelf]

fig = Figure(size = (1500, 760))
ax = Axis(fig[1, 1]; ylabel = "sea level relative to Baffin (cm)",
          xticks = ([x for (x, _) in ts_ticks], [get(ts_slide_tick_names, l, l) for (_, l) in ts_ticks]),
          xgridvisible = true, xgridcolor = (:black, 0.08), xticklabelsize = 28, yticklabelsize = 28, ylabelsize = 30)
hlines!(ax, [0]; color = (:black, 0.3))
ts_has_glorys = !isnothing(ts_glorys)
if ts_has_glorys     # the reference's deficit downstream of the shelf
    ts_ks = ts_k_shelf:length(ts_distance)
    band!(ax, ts_distance[ts_ks], ref.along[ts_ks], max.(ref.along[ts_ks], ts_glorys.along[ts_ks]); color = (ts_navy, 0.10))
end
# twin_story_head_slide_twins = false before the include: the reference and GLORYS12 only (the observation, before the
# hypothesis); default true (the twins too)
ts_head_twins = (isdefined(Main, :twin_story_head_slide_twins) ? Main.twin_story_head_slide_twins : true) ? ts_map_twins : []
for r in ts_head_twins
    lines!(ax, ts_distance, ts[r[1]].along; color = r[4], linewidth = 2, linestyle = r[6],
           label = replace(get(ts_short_title, r[1], r[1]), "\n" => " "))
end
ts_has_glorys && lines!(ax, ts_distance, ts_glorys.along; color = ts_grey, linewidth = 4, label = "GLORYS12")
lines!(ax, ts_distance, ref.along; color = ts_navy, linewidth = 4.5, label = "Model, 7.5 km (reference)")

# The drop from the gyre centre onto the shelf: a bracket per curve, its size above it
function ts_drop_bracket!(ax, x, along, color, textcolor)
    top, bottom = along[ts_k_gyre], along[ts_k_shelf]
    cap = 18.0   # km
    linesegments!(ax, [Point2f(x, top), Point2f(x, bottom), Point2f(x - cap, top), Point2f(x + cap, top),
                       Point2f(x - cap, bottom), Point2f(x + cap, bottom)]; color, linewidth = 3)
    text!(ax, x, top; text = @sprintf("%.0f cm", top - bottom), align = (:center, :bottom), offset = (0, 6),
          fontsize = 32, font = :bold, color = textcolor)
    return top - bottom
end
ts_drop_ref = ts_drop_bracket!(ax, ts_x_shelf + ts_drop_dx[1], ref.along, ts_navy, ts_navy)
ts_drop_glorys = ts_has_glorys ? ts_drop_bracket!(ax, ts_x_shelf + ts_drop_dx[2], ts_glorys.along, ts_grey, ts_grey_text) : NaN

# How far the reference is below GLORYS12 at the named places between the shelf and Baffin (both excluded)
# The "model a–b cm low" label inside the plot: off by default (it overlapped the curves; the slide's bullet says it);
# twin_story_head_slide_gap_label = true before the include draws it. The range is printed either way.
ts_gap_label = isdefined(Main, :twin_story_head_slide_gap_label) && Main.twin_story_head_slide_gap_label
if ts_has_glorys
    ts_gap = [ts_glorys.along[ts_k_at(x)] - ref.along[ts_k_at(x)] for (x, _) in ts_ticks[3:end-1]]
    @info @sprintf("Slide profile: reference below GLORYS12 by %.1f–%.1f cm between the shelf and Baffin", minimum(ts_gap), maximum(ts_gap))
end
if ts_has_glorys && ts_gap_label
    ts_x_mid = ts_ticks[clamp(4, 1, length(ts_ticks))][1]
    ts_k_mid = ts_k_at(ts_x_mid)
    text!(ax, ts_x_mid, minimum(filter(isfinite, [ref.along[ts_k_mid]; [ts[r[1]].along[ts_k_mid] for r in ts_head_twins]]));
          text = @sprintf("model %.0f–%.0f cm low", minimum(ts_gap), maximum(ts_gap)), align = (:center, :top),
          offset = (0, -14), fontsize = 21, color = ts_navy)
end
ts_ymax = maximum(filter(isfinite, vcat(ref.along, ts_has_glorys ? ts_glorys.along : Float64[])))
ts_ymin = minimum(filter(isfinite, vcat(ref.along, ts_has_glorys ? ts_glorys.along : Float64[])))
ylims!(ax, min(-3, ts_ymin - 2), ts_ymax + 8)
axislegend(ax; position = :rt, labelsize = 28)
save_slide("twin_story_head_slide_$(ts_name)$(isempty(ts_head_twins) ? "_notwins" : "")", fig)
@info @sprintf("Slide profile: drop gyre → shelf %.1f cm (reference), %.1f cm (GLORYS12)", ts_drop_ref, ts_drop_glorys)

#####
##### Figure 3: where the line is, on the sea level it samples (reference and GLORYS12, same colour scale)
#####

# Crop around the line, 40 cells of margin
ts_li = max(1, minimum(I[1] for I in ts_cells) - 40):min(Nx, maximum(I[1] for I in ts_cells) + 40)
ts_lj = max(1, minimum(I[2] for I in ts_cells) - 40):min(Ny, maximum(I[2] for I in ts_cells) + 40)
# Reference: η + pᵃ/(ρ₀g) relative to the Baffin box (as the profile); GLORYS12 at its nearest point to each cell
ts_ref_η = copy(ref.η); ts_ref_η[land] .= NaN
ts_ref_ηb = ts_box_mean(ts_ref_η, :baffin_north)
ts_map_model = [land[i, j] ? NaN : ts_ref_η[i, j] - ts_ref_ηb + 100 * (ts_p_at(Λ[i, j], Φ[i, j]) - ts_pb) / ts_ρ₀g
                for i in ts_li, j in ts_lj]
ts_map_glorys = if isnothing(ts_glorys_field)
    nothing
else
    g = ts_glorys_field
    gb = ts_glorys_box(g, ts_boxes.baffin_north)
    Δλ, Δφ = g.lon[2] - g.lon[1], g.lat[2] - g.lat[1]
    [land[i, j] ? NaN :
         g.η[clamp(round(Int, (Λ[i, j] - g.lon[1]) / Δλ) + 1, 1, length(g.lon)),
             clamp(round(Int, (Φ[i, j] - g.lat[1]) / Δφ) + 1, 1, length(g.lat))] - gb
     for i in ts_li, j in ts_lj]
end
ts_tick_cells = [(label, ts_cells[argmin(abs.(ts_distance .- x))]) for (x, label) in ts_ticks]

function ts_line_map!(fig, c, title, field)
    ax = Axis(fig[1, c]; aspect = DataAspect(), title, titlesize = 20)
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, Float64.(land[ts_li, ts_lj]); colormap = [:white, :grey80], colorrange = (0, 1))
    hm = heatmap!(ax, field; colormap = :viridis, colorrange = (-5, 40), nan_color = :transparent)
    xs = [I[1] - first(ts_li) + 1 for I in ts_cells]
    ys = [I[2] - first(ts_lj) + 1 for I in ts_cells]
    lines!(ax, xs, ys; color = :white, linewidth = 5)
    lines!(ax, xs, ys; color = :black, linewidth = 2.5, linestyle = :dash)
    for (label, I) in ts_tick_cells
        x, y = I[1] - first(ts_li) + 1, I[2] - first(ts_lj) + 1
        scatter!(ax, [x], [y]; color = :white, strokecolor = :black, strokewidth = 2, markersize = 14)
        text!(ax, x, y; text = replace(label, "\n" => " "), align = (:left, :bottom), offset = (8, 6), fontsize = 15,
              font = :bold, color = :black, glowcolor = (:white, 0.9), glowwidth = 4)
    end
    return hm
end
# One panel (the reference) by default; twin_story_line_glorys = true before the include adds GLORYS12 beside it
ts_line_both = (isdefined(Main, :twin_story_line_glorys) && Main.twin_story_line_glorys) && !isnothing(ts_map_glorys)
fig = Figure(size = ts_line_both ? (1600, 850) : (900, 850))
hm = ts_line_map!(fig, 1, "Reference hindcast, η + pᵃ/(ρ₀g)", ts_map_model)
ts_line_both && ts_line_map!(fig, 2, "GLORYS12, η", ts_map_glorys)
Colorbar(fig[1, ts_line_both ? 3 : 2], hm; label = "sea level − its northern-Baffin value (cm)",
         height = Relative(0.7))
Label(fig[0, :], "Monthly mean, $month_label: the line of the sea-level profile"; fontsize = 22)
colgap!(fig.layout, 10)
save_slide("twin_story_line_$ts_name", fig)

# The map for the slide (twin_story_line_slide_<yyyy-mm>): the reference only, no title, larger place names (the
# slide profile's names), short colour-bar label
fig = Figure(size = (900, 900))
ax = Axis(fig[1, 1]; aspect = DataAspect())
hidedecorations!(ax); hidespines!(ax)
heatmap!(ax, Float64.(land[ts_li, ts_lj]); colormap = [:white, :grey80], colorrange = (0, 1))
ts_line_top = 5 * ceil(maximum(filter(isfinite, ts_map_model)) / 5)
hm = heatmap!(ax, ts_map_model; colormap = :viridis, colorrange = (-5, max(40, min(ts_line_top, 50))), nan_color = :transparent)
ts_xs = [I[1] - first(ts_li) + 1 for I in ts_cells]
ts_ys = [I[2] - first(ts_lj) + 1 for I in ts_cells]
lines!(ax, ts_xs, ts_ys; color = :white, linewidth = 6)
lines!(ax, ts_xs, ts_ys; color = :black, linewidth = 3, linestyle = :dash)
for (k, (label, I)) in enumerate(ts_tick_cells)
    x, y = I[1] - first(ts_li) + 1, I[2] - first(ts_lj) + 1
    scatter!(ax, [x], [y]; color = :white, strokecolor = :black, strokewidth = 2.5, markersize = 18)
    right_edge = k >= length(ts_tick_cells) - 1     # Lancaster Sound, Baffin Bay: label to the left
    text!(ax, x, y; text = replace(get(ts_slide_tick_names, label, label), "\n" => " "),
          align = right_edge ? (:right, :top) : (:left, :bottom),
          offset = right_edge ? (-14, -10) : (12, 10), fontsize = 36, font = :bold, color = :black, glowcolor = (:white, 0.9), glowwidth = 6)
end
Colorbar(fig[1, 2], hm; label = "sea level relative to Baffin (cm)", height = Relative(0.75), labelsize = 34,
         ticklabelsize = 30, width = 26)
colgap!(fig.layout, 10)
save_slide("twin_story_line_slide_$ts_name", fig)

#####
##### Numbers
#####

io = IOBuffer()
println(io, "# twin_story_$ts_name\n\nMonthly means of daily output, $month_label, model grid (7.5 km). Pack: reference ",
        "mean ice cover ≥ 15 %, north of 66°N. Head: area-weighted mean η over archipelago.jl's beaufort_east box ",
        "(135–122°W, 72–75°N) minus its baffin_north box (78–62°W, 74.5–77°N).\n")
# Along the line at the labelled places (nearest sample), relative to the Baffin box
ts_tick_index = [(label, argmin(abs.(ts_distance .- x))) for (x, label) in ts_ticks]
ts_at_ticks(along) = join([@sprintf("%.1f", along[k]) for (_, k) in ts_tick_index], " | ")
println(io, "| Run | folder | days | mean ice speed over the pack (cm/s) | box head (cm) | box head − reference (cm) |")
println(io, "|---|---|---|---|---|---|")
for r in ts_shown
    key = r[1]
    d = ts[key]
    println(io, @sprintf("| %s | %s | %d | %.2f | %.1f | %+.1f |", replace(ts_title[key], "\n" => " "), d.folder,
                         d.ndays, d.ice_speed, d.head, d.head - ref.head))
end
isnothing(ts_glorys) ||
    println(io, @sprintf("| GLORYS12 | – | %d | – | %.1f | %+.1f |", ts_glorys.ndays, ts_glorys.head, ts_glorys.head - ref.head))
println(io, @sprintf("\nModel heads include the inverse-barometer correction η + pᵃ/(ρ₀g) (JRA55, %+.1f cm at the Beaufort box); ", ts_ib_head),
        "without it: ", join([@sprintf("%s %.1f cm", replace(ts_title[r[1]], "\n" => " "), ts[r[1]].head_raw) for r in ts_shown], "; "), ".")
println(io, "\nSea level − its Baffin-box value along the line (cm, model with the same correction) at the labelled places\n")
println(io, "| Run | ", join([replace(l, "\n" => " ") for (l, _) in ts_tick_index], " | "), " |")
println(io, "|---|", repeat("---|", length(ts_tick_index)))
for r in ts_shown
    println(io, "| ", replace(ts_title[r[1]], "\n" => " "), " | ", ts_at_ticks(ts[r[1]].along), " |")
end
isnothing(ts_glorys) || println(io, "| GLORYS12 | ", ts_at_ticks(ts_glorys.along), " |")
write(joinpath(slides_figs, "twin_story_$ts_name.md"), String(take!(io)))
print(read(joinpath(slides_figs, "twin_story_$ts_name.md"), String))
