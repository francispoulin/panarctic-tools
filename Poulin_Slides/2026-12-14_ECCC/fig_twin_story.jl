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
     ["sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_airicemom0p8e-3"], "#D55E00", :utriangle, :dashdot)]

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
              fontsize = 14, color = :black, strokecolor = :white, strokewidth = 2)
    end
end
on_pack(field) = ifelse.(pack, field, NaN)

# Columns: reference, its colour bar, the twins, their colour bar
ntw = length(ts_twins)
fig = Figure(size = (430 * (1 + ntw) + 260, 1000))
hm_diff = nothing
# Row 1: ice speed
ax, hm = ts_map!(fig, 1, 1, ts_title["reference"] * "\nice speed", on_pack(ref.speed), (0, 20), :viridis)
ts_label_places!(ax)
Colorbar(fig[1, 2], hm; label = "ice speed |ū| (cm/s)", height = Relative(0.75))
for (c, r) in enumerate(ts_twins)
    global hm_diff
    _, hm_diff = ts_map!(fig, 1, 2 + c, ts_title[r[1]] * "\nminus reference", on_pack(ts[r[1]].speed .- ref.speed),
                         (-4, 4), Reverse(:RdBu))
end
isnothing(hm_diff) || Colorbar(fig[1, 3 + ntw], hm_diff; label = "twin − reference (cm/s)", height = Relative(0.75))
# Row 2: sea level, each run minus its own mean over the pack
η_rel(d) = (η = on_pack(d.η); η .- ts_pack_mean(η))
ax, hm = ts_map!(fig, 2, 1, "sea level η\nminus its mean over the pack", η_rel(ref), (-30, 30), Reverse(:RdBu))
lines!(ax, [I[1] - first(ts_irange) + 1 for I in ts_cells], [I[2] - first(ts_jrange) + 1 for I in ts_cells];
       color = :black, linewidth = 2.5, linestyle = :dash)
Colorbar(fig[2, 2], hm; label = "η (cm)", height = Relative(0.75))
for (c, r) in enumerate(ts_twins)
    global hm_diff
    _, hm_diff = ts_map!(fig, 2, 2 + c, "", η_rel(ts[r[1]]) .- η_rel(ref), (-4, 4), Reverse(:RdBu))
end
isnothing(hm_diff) || Colorbar(fig[2, 3 + ntw], hm_diff; label = "twin − reference (cm)", height = Relative(0.75))
Label(fig[0, 1:2 + ntw], "Monthly means, $month_label, where the reference has ≥ 15 % ice; every run starts from GLORYS12 " *
      "on 1 Sep 2004 and differs from the reference in one setting (dashed: the head line)"; fontsize = 20)
colgap!(fig.layout, 10); rowgap!(fig.layout, 6)
ts_name = Dates.format(ts_month, "yyyy-mm")
save_slide("twin_story_maps_$ts_name", fig)

#####
##### Figure 2: η along the head line
#####

fig = Figure(size = (1500, 700))
ax = Axis(fig[1, 1]; xlabel = "distance along the line (km)",
          ylabel = "η − η(northern Baffin box) (cm)",
          title = "Sea level from the Beaufort Gyre through Parry Channel to Baffin Bay, $month_label (monthly mean)")
hlines!(ax, [0]; color = (:black, 0.3))
for (x, _) in ts_ticks
    vlines!(ax, [x]; color = (:black, 0.15))
end
for (key, _, _, color, marker, linestyle) in ts_shown
    d = ts[key]
    label = replace(ts_title[key], "\n" => " ") * @sprintf(": head %.1f cm", d.head)
    lines!(ax, ts_distance, d.along; color, linestyle, linewidth = 3, label)
    every = max(1, length(ts_distance) ÷ 12)
    scatter!(ax, ts_distance[1:every:end], d.along[1:every:end]; color, marker, markersize = 13)
end
ymax = maximum(maximum(filter(isfinite, ts[r[1]].along)) for r in ts_shown)
for (x, label) in ts_ticks
    text!(ax, x, ymax; text = label, align = (:center, :bottom), fontsize = 15)
end
ylims!(ax, nothing, ymax * 1.25 + 1)
axislegend(ax; position = :rt, labelsize = 16, merge = true)
save_slide("twin_story_head_$ts_name", fig)

#####
##### Numbers
#####

io = IOBuffer()
println(io, "# twin_story_$ts_name\n\nMonthly means of daily output, $month_label, model grid (7.5 km). Pack: reference ",
        "mean ice cover ≥ 15 %, north of 66°N. Head: area-weighted mean η over archipelago.jl's beaufort_east box ",
        "(135–122°W, 72–75°N) minus its baffin_north box (78–62°W, 74.5–77°N).\n")
println(io, "| Run | folder | days | mean ice speed over the pack (cm/s) | head (cm) | head − reference (cm) |")
println(io, "|---|---|---|---|---|---|")
for r in ts_shown
    key = r[1]
    d = ts[key]
    println(io, @sprintf("| %s | %s | %d | %.2f | %.1f | %+.1f |", replace(ts_title[key], "\n" => " "), d.folder,
                         d.ndays, d.ice_speed, d.head, d.head - ref.head))
end
write(joinpath(slides_figs, "twin_story_$ts_name.md"), String(take!(io)))
print(read(joinpath(slides_figs, "twin_story_$ts_name.md"), String))
