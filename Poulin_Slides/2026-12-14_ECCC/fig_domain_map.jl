# The model domain (slide 4): bathymetry in the model's own projection (polar stereographic, λ₀ = 40°W, the
# rectangle of domain.jl), the two open boundaries (Atlantic, Pacific), and the transport sections (sections.toml).
#
#   domain_map   map, with a 0–5000 m depth colour scale
#
# Bathymetry: GEBCO 2026 (15″; IBCAO v4 north of 64°N is part of it), averaged onto 5 km pixels. Needs the
# PanArcticShenanigans project (Oceananigans for the projection, NumericalEarth for NCDatasets) and ~4 GB of memory.

include(joinpath(@__DIR__, "common.jl"))
using NumericalEarth.DataWrangling: NCDatasets

const dm_repo = slides_setup["paths"]["repo"]
include(joinpath(dm_repo, "domain.jl"))      # domain_x, domain_y, domain_mapping, geographic_to_conformal_conic

set_theme!(slide_theme())

#####
##### Bathymetry on 5 km pixels of the domain's projection
#####

dm_gebco_dir = slides_setup["paths"]["gebco_dir"]
dm_files = filter(f -> endswith(f, ".nc") && occursin("GEBCO", uppercase(f)), readdir(dm_gebco_dir))
isempty(dm_files) && error("No GEBCO .nc file in $dm_gebco_dir: ", readdir(dm_gebco_dir))
dm_file = joinpath(dm_gebco_dir, first(dm_files))
@info "Bathymetry from $dm_file"

const dm_res    = 5e3            # pixel (m)
const dm_stride = 4              # GEBCO points: every 4th (1′)
(dm_x1, dm_x2), (dm_y1, dm_y2) = domain_x, domain_y
dm_nx = ceil(Int, (dm_x2 - dm_x1) / dm_res)
dm_ny = ceil(Int, (dm_y2 - dm_y1) / dm_res)
# Averages GEBCO's points (every `stride`-th) onto the pixels: ocean depth sum and counts of ocean and land points
function dm_bin(elevation, lon, lat, stride, x1, y1, res, nx, ny)
    depth_sum = zeros(Float64, nx, ny)
    ocean_n   = zeros(Int, nx, ny)
    land_n    = zeros(Int, nx, ny)
    for jj in 1:stride:size(elevation, 2)
        φ = lat[jj]
        for ii in 1:stride:size(elevation, 1)
            e = elevation[ii, jj]
            ismissing(e) && continue
            x, y = geographic_to_conformal_conic(domain_mapping, lon[ii], φ)
            i = floor(Int, (x - x1) / res) + 1
            j = floor(Int, (y - y1) / res) + 1
            (1 ≤ i ≤ nx && 1 ≤ j ≤ ny) || continue
            if e < 0
                depth_sum[i, j] -= e
                ocean_n[i, j]   += 1
            else
                land_n[i, j] += 1
            end
        end
    end
    return depth_sum, ocean_n, land_n
end

dm_ds = NCDatasets.Dataset(dm_file)
@info "GEBCO variables: $(keys(dm_ds))"
dm_lat = Float64.(dm_ds["lat"][:])
dm_lon = Float64.(dm_ds["lon"][:])
dm_rows = findall(≥(φ_south - 1), dm_lat)
dm_j1, dm_j2 = first(dm_rows), last(dm_rows)
@info "Reading GEBCO rows $dm_j1:$dm_j2 (latitude ≥ $(φ_south - 1)°), binning onto $dm_nx × $dm_ny pixels"
dm_elevation = dm_ds["elevation"][:, dm_j1:dm_j2]          # (lon, lat)
close(dm_ds)
dm_depth_sum, dm_ocean_n, dm_land_n = dm_bin(dm_elevation, dm_lon, dm_lat[dm_j1:dm_j2], dm_stride,
                                             dm_x1, dm_y1, dm_res, dm_nx, dm_ny)
dm_elevation = nothing; GC.gc()

dm_depth = [dm_ocean_n[i, j] > dm_land_n[i, j] ? dm_depth_sum[i, j] / dm_ocean_n[i, j] : NaN for i in 1:dm_nx, j in 1:dm_ny]
dm_land  = [dm_land_n[i, j] ≥ dm_ocean_n[i, j] && dm_land_n[i, j] > 0 ? 1.0 : NaN for i in 1:dm_nx, j in 1:dm_ny]
dm_xc = ((1:dm_nx) .- 0.5) .* dm_res ./ 1e3 .+ dm_x1 / 1e3   # km
dm_yc = ((1:dm_ny) .- 0.5) .* dm_res ./ 1e3 .+ dm_y1 / 1e3

#####
##### Lines on the map
#####

dm_project(λ, φ) = (p = geographic_to_conformal_conic(domain_mapping, λ, φ); (p[1] / 1e3, p[2] / 1e3))

function dm_line(λs, φs)
    pts = [dm_project(λ, φ) for (λ, φ) in zip(λs, φs)]
    return first.(pts), last.(pts)
end

# Great circle through the waypoints, as sections.toml defines them
function dm_great_circle(λs, φs; n = 60)
    unit(λ, φ) = (cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ))
    λo, φo = Float64[], Float64[]
    for k in 1:length(λs) - 1
        a, b = unit(λs[k], φs[k]), unit(λs[k + 1], φs[k + 1])
        ω = acos(clamp(sum(a .* b), -1, 1))
        for t in range(0, 1; length = n)
            p = ω < 1e-12 ? a : (sin((1 - t) * ω) .* a .+ sin(t * ω) .* b) ./ sin(ω)
            push!(λo, atand(p[2], p[1])); push!(φo, asind(clamp(p[3], -1, 1)))
        end
    end
    return dm_line(λo, φo)
end

dm_sections = TOML.parsefile(joinpath(dm_repo, "sections.toml"))
const dm_gateway_labels = Dict("fram_strait" => "Fram", "barents_sea_opening" => "BSO", "bering_strait" => "Bering",
                               "davis_strait" => "Davis")

#####
##### Figure
#####

# Labels: black, no outline (Makie's outline eats into the glyphs), placed on land or light shelf where they read well
const dm_label_at = Dict("bering_strait" => (-163.0, 63.0), "fram_strait" => (-22.0, 80.5),
                         "barents_sea_opening" => (24.0, 68.8), "davis_strait" => (-50.0, 68.2))

const dm_obc = "#CC79A7"   # open boundaries

function dm_figure(; clean)
fig = Figure(size = clean ? (1450, 1300) : (1500, 1350))
if clean   # slide version: no title or captions (the slide says them); boundary names on the map
    ax = Axis(fig[1, 1]; aspect = DataAspect(), limits = (dm_x1 / 1e3, dm_x2 / 1e3, dm_y1 / 1e3, dm_y2 / 1e3))
else
Label(fig[1, 1:2], "Model domain and gateways: polar stereographic (λ₀ = 40°W), 15 to 4 km";
      fontsize = 32, font = :bold, color = :black)
Label(fig[2, 1], "Pacific open boundary (GLORYS12)"; fontsize = 28, color = :black)
ax = Axis(fig[3, 1]; aspect = DataAspect(), limits = (dm_x1 / 1e3, dm_x2 / 1e3, dm_y1 / 1e3, dm_y2 / 1e3))
Label(fig[4, 1], "Atlantic open boundary (GLORYS12)        bathymetry: GEBCO 2026 (IBCAO v4 north of 64°N)";
      fontsize = 28, color = :black)
end
hidedecorations!(ax)
hm = heatmap!(ax, dm_xc, dm_yc, dm_depth; colormap = :deep, colorrange = (0, 5000), rasterize = 2)
heatmap!(ax, dm_xc, dm_yc, dm_land; colormap = [RGBf(0.80, 0.78, 0.74), RGBf(0.80, 0.78, 0.74)], colorrange = (0, 2), rasterize = 2)

# Graticule
for φ in 50:10:80
    x, y = dm_line(range(-180, 180; length = 721), fill(φ, 721))
    lines!(ax, x, y; color = (:white, 0.45), linewidth = 1)
end
for λ in -180:30:150
    x, y = dm_line(fill(λ, 200), range(40, 90; length = 200))
    lines!(ax, x, y; color = (:white, 0.45), linewidth = 1)
end

# Open boundaries: the Atlantic (south, j = 1) and Pacific (north, j = Ny) edges of the rectangle
lines!(ax, [dm_x1, dm_x2] ./ 1e3, fill(dm_y1 / 1e3, 2); color = dm_obc, linewidth = 12)
lines!(ax, [dm_x1, dm_x2] ./ 1e3, fill(dm_y2 / 1e3, 2); color = dm_obc, linewidth = 12)

# The four gateways (sections.toml), labelled
for (name, label) in dm_gateway_labels
    s = dm_sections[name]
    x, y = dm_great_circle(Float64.(s["lon"]), Float64.(s["lat"]))
    lines!(ax, x, y; color = "#F0E442", linewidth = 7)
    lx, ly = dm_project(dm_label_at[name]...)
    text!(ax, lx, ly; text = label, fontsize = clean ? 54 : 36, font = :bold, color = :black, align = (:center, :center))
end

if clean
    # The open boundaries named on the map, at the ends where the background is light (top right: land; bottom
    # right: shelf and land), just inside the pink edges
    text!(ax, dm_x2 / 1e3 - 40, dm_y2 / 1e3 - 40; text = "Pacific open boundary", fontsize = 44, font = :bold,
          color = :black, align = (:right, :top))
    text!(ax, dm_x2 / 1e3 - 40, dm_y1 / 1e3 + 40; text = "Atlantic open boundary", fontsize = 44, font = :bold,
          color = :black, align = (:right, :bottom))
    Colorbar(fig[1, 2], hm; label = "depth (m)", height = Relative(0.6), labelsize = 44, ticklabelsize = 40, width = 28,
             labelcolor = :black, ticklabelcolor = :black, ticks = 0:1000:5000)
else
    Colorbar(fig[3, 2], hm; label = "depth (m)", height = Relative(0.7), labelsize = 30, ticklabelsize = 26,
             labelcolor = :black, ticklabelcolor = :black)
    rowgap!(fig.layout, 8)
end
return fig
end

save_slide("domain_map", dm_figure(clean = false))
save_slide("domain_map_clean", dm_figure(clean = true))
