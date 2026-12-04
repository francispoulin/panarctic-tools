# Geometry check for the Greenland island-rule test (patch 178): the coastline and sea floor that
# greenland_island_rule.jl uses (GEBCO 2026 regridded as setup.jl does), drawn like Joyce & Proshutinsky (2007) Fig. 1
# (100 m contours to 500 m, then every 1000 m; 120°W–0°, 72–86°N), with the sections, and four connectivity tests:
#
#   T1 Fram, BSO and Davis closed: the Atlantic edge must not be reachable from the pole (else a leak, e.g. Fury and
#      Hecla Strait → Hudson Bay → Hudson Strait, bypasses Davis).
#   T2 Nares, Jones, Lancaster, Fram and BSO closed: northern Baffin Bay must not be reachable from the pole (else a
#      channel west of Greenland that our three sections miss).
#   T3 Bering closed: the Pacific edge must not be reachable from the pole.
#   T4 each of Nares, Jones, Lancaster alone open (the other two, Fram and BSO closed): northern Baffin Bay must be
#      reachable (the channel is open on this grid).
#
# Cells reached in T1 and T2 are drawn on the map, so a leak shows where it goes. Per section: open faces, wet width
# (km, true lengths), deepest and mean depth. CPU only, no model. Run from a PanArcticShenanigans folder:
#
#     empty!(ARGS); push!(ARGS, "A1_flat_normal.toml")
#     @eval module IslandRuleGeometry1; include("../panarctic-tools/sandbox/greenland_island_rule/geometry_check.jl"); end
#
# Uses the config's [grid] (spacing_km, model_levels, model_depth). Output in <output_dir>/island_rule/geometry/:
# geometry_<spacing>km.png, geometry_<spacing>km.md, and geometry_<spacing>km_fig1.png (patch 179: the wedge of their
# Fig. 1, 120°W–0°, 72–88°N, turned 20° so that 60°W points down as in theirs, for a side-by-side comparison). Untested.

using Oceananigans
using Oceananigans.Units
using Oceananigans.Operators: Δyᶠᶜᶜ, Δxᶜᶠᶜ
using Oceananigans.Grids: λnode, φnode
using NumericalEarth
using NumericalEarth.DataWrangling: GEBCO2026
using CairoMakie, Printf, TOML

geo_panarctic_dir = pwd()
isfile(joinpath(geo_panarctic_dir, "domain.jl")) ||
    error("Run from a PanArcticShenanigans folder: there is no domain.jl in $geo_panarctic_dir")
geo_config_file = isempty(ARGS) ? joinpath(@__DIR__, "A1_flat_normal.toml") :
                  isfile(ARGS[1]) ? ARGS[1] : joinpath(@__DIR__, ARGS[1])
geo_config = TOML.parsefile(geo_config_file)

include(joinpath(geo_panarctic_dir, "domain.jl"))      # domain_x, domain_y, domain_projection, domain_mapping
include(joinpath(geo_panarctic_dir, "paths.jl"))       # paths, dir_kw
include(joinpath(geo_panarctic_dir, "transports.jl"))  # section_waypoints, section_faces

geo_grid_settings = get(geo_config, "grid", Dict{String, Any}())
geo_spacing_km = get(geo_grid_settings, "spacing_km", 15)
geo_levels     = get(geo_grid_settings, "model_levels", 50)
geo_depth      = get(geo_grid_settings, "model_depth", 5000)
geo_output_dir = mkpath(joinpath(paths["output_dir"], "island_rule", "geometry"))

#####
##### The sea floor, exactly as greenland_island_rule.jl gets it
#####

(geo_x₁, geo_x₂), (geo_y₁, geo_y₂) = domain_x, domain_y
geo_Nx = round(Int, (geo_x₂ - geo_x₁) / (geo_spacing_km * kilometers))
geo_Ny = round(Int, (geo_y₂ - geo_y₁) / (geo_spacing_km * kilometers))
geo_z = ExponentialDiscretization(geo_levels, -geo_depth, 0; scale = geo_depth / 4, mutable = true)
geo_grid = ConformalConicGrid(CPU(); size = (geo_Nx, geo_Ny, geo_levels), x = domain_x, y = domain_y,
                              domain_projection..., z = geo_z, halo = (7, 7, 7))
geo_h = Float64.(Array(interior(regrid_bathymetry(geo_grid, Metadatum(:bottom_height; dataset = GEBCO2026(), dir_kw...);
                                                  minimum_depth = 15, interpolation_passes = 2, major_basins = 1), :, :, 1)))
geo_wet = geo_h .< 0
geo_D = ifelse.(geo_wet, min.(-geo_h, geo_depth), NaN)   # depth (m), clipped like the model; NaN on land

# Projected coordinates of the cell centres and faces (km): the grid is uniform in the projection
geo_Δx = (geo_x₂ - geo_x₁) / geo_Nx
geo_Δy = (geo_y₂ - geo_y₁) / geo_Ny
geo_xc = [(geo_x₁ + (i - 0.5) * geo_Δx) / 1e3 for i in 1:geo_Nx]
geo_yc = [(geo_y₁ + (j - 0.5) * geo_Δy) / 1e3 for j in 1:geo_Ny]
geo_project(λ, φ) = Point2f(geographic_to_conformal_conic(domain_mapping, λ, φ) ./ 1e3)

#####
##### Sections: faces, open faces, widths and depths
#####

geo_channels = Dict("nares_strait"    => ([-62.0, -72.0], [80.6, 80.3]),   # patch 163's Archipelago sections
                    "jones_sound"     => ([-84.0, -84.0], [77.0, 75.7]),
                    "lancaster_sound" => ([-88.0, -88.0], [75.3, 73.0]))
geo_waypoints = Dict(name => (Float64.(s["lon"]), Float64.(s["lat"])) for (name, s) in section_waypoints())
merge!(geo_waypoints, geo_channels)
geo_faces = Dict(name => section_faces(geo_grid, lons, lats) for (name, (lons, lats)) in geo_waypoints)

geo_open_u(i, j) = 2 ≤ i ≤ geo_Nx && geo_wet[i-1, j] && geo_wet[i, j]
geo_open_v(i, j) = 2 ≤ j ≤ geo_Ny && geo_wet[i, j-1] && geo_wet[i, j]
geo_face_depth_u(i, j) = min(geo_D[i-1, j], geo_D[i, j])
geo_face_depth_v(i, j) = min(geo_D[i, j-1], geo_D[i, j])

function geo_section_geometry(name)
    sᵘ, sᵛ = geo_faces[name]
    u_open = [(i, j) for (i, j) in Tuple.(findall(!=(0), sᵘ)) if geo_open_u(i, j)]
    v_open = [(i, j) for (i, j) in Tuple.(findall(!=(0), sᵛ)) if geo_open_v(i, j)]
    widths = vcat([Δyᶠᶜᶜ(i, j, 1, geo_grid) for (i, j) in u_open], [Δxᶜᶠᶜ(i, j, 1, geo_grid) for (i, j) in v_open])
    depths = vcat([geo_face_depth_u(i, j) for (i, j) in u_open], [geo_face_depth_v(i, j) for (i, j) in v_open])
    n = length(widths)
    return (faces = n, width_km = sum(widths; init = 0.0) / 1e3,
            deepest = n > 0 ? maximum(depths) : NaN,
            mean_depth = n > 0 ? sum(depths .* widths) / sum(widths) : NaN,
            area_km2 = sum(depths .* widths; init = 0.0) / 1e6)
end

#####
##### Connectivity: flood fill from the pole through wet cells, not across the faces of closed sections
#####

geo_nearest(λ, φ) = Tuple(argmin([sum(abs2, geo_project(λ, φ) .- Point2f(geo_xc[i], geo_yc[j])) for i in 1:geo_Nx, j in 1:geo_Ny]))

function geo_flood(closed)
    blocked_u = falses(geo_Nx + 1, geo_Ny)
    blocked_v = falses(geo_Nx, geo_Ny + 1)
    for name in closed
        sᵘ, sᵛ = geo_faces[name]
        blocked_u .|= sᵘ .!= 0
        blocked_v .|= sᵛ .!= 0
    end
    reached = falses(geo_Nx, geo_Ny)
    start = geo_nearest(0.0, 90.0)
    geo_wet[start...] || error("The pole cell is not wet")
    reached[start...] = true
    queue = [start]
    while !isempty(queue)
        i, j = pop!(queue)
        for (di, dj, blocked) in ((1, 0, blocked_u[i+1, j]), (-1, 0, blocked_u[i, j]),
                                  (0, 1, blocked_v[i, j+1]), (0, -1, blocked_v[i, j]))
            a, b = i + di, j + dj
            (1 ≤ a ≤ geo_Nx && 1 ≤ b ≤ geo_Ny) || continue
            (blocked || reached[a, b] || !geo_wet[a, b]) && continue
            reached[a, b] = true
            push!(queue, (a, b))
        end
    end
    return reached
end

geo_baffin = geo_nearest(-68.0, 75.5)   # northern Baffin Bay
geo_wet[geo_baffin...] || @warn "The northern Baffin Bay cell is dry"
geo_atlantic_reached(r) = any(r[:, 1])
geo_pacific_reached(r)  = any(r[:, geo_Ny])

geo_T1 = geo_flood(["fram_strait", "barents_sea_opening", "davis_strait"])
geo_T2 = geo_flood(["nares_strait", "jones_sound", "lancaster_sound", "fram_strait", "barents_sea_opening"])
geo_T3 = geo_flood(["bering_strait"])
geo_trio = ["nares_strait", "jones_sound", "lancaster_sound"]
geo_T4 = Dict(c => geo_flood(vcat(setdiff(geo_trio, [c]), ["fram_strait", "barents_sea_opening"]))[geo_baffin...] for c in geo_trio)

geo_tests = [("T1 Fram, BSO, Davis closed: Atlantic edge not reached", !geo_atlantic_reached(geo_T1)),
             ("T2 Nares, Jones, Lancaster, Fram, BSO closed: northern Baffin Bay not reached", !geo_T2[geo_baffin...]),
             ("T3 Bering closed: Pacific edge not reached", !geo_pacific_reached(geo_T3))]
for c in geo_trio
    push!(geo_tests, ("T4 only $c open (of the three): northern Baffin Bay reached", geo_T4[c]))
end

#####
##### Report
#####

geo_name = @sprintf("geometry_%gkm", geo_spacing_km)
geo_report = joinpath(geo_output_dir, geo_name * ".md")
geo_order = ["bering_strait", "nares_strait", "jones_sound", "lancaster_sound", "davis_strait", "fram_strait",
             "barents_sea_opening", "denmark_strait", "iceland_scotland", "north_sea"]
open(geo_report, "w") do io
    println(io, @sprintf("# Island-rule geometry, %g km (%d × %d), GEBCO 2026 as setup.jl\n", geo_spacing_km, geo_Nx, geo_Ny))
    println(io, "## Connectivity\n")
    for (test, passed) in geo_tests
        println(io, "- ", passed ? "PASS" : "**FAIL**", ": ", test)
    end
    println(io, "\n## Sections (open faces between two wet cells; real sea floor clipped at $geo_depth m)\n")
    println(io, "| Section | open faces | wet width (km) | deepest (m) | mean depth (m) | area (km²) |\n|---|---|---|---|---|---|")
    for name in filter(n -> haskey(geo_faces, n), geo_order)
        g = geo_section_geometry(name)
        println(io, @sprintf("| %s | %d | %.0f | %.0f | %.0f | %.2f |", name, g.faces, g.width_km, g.deepest, g.mean_depth, g.area_km2))
    end
    println(io, "\nFor scale (approximate): Bering Strait ≈ 85 km wide, ≈ 50 m deep; Nares at Kennedy Channel ≈ 35 km. " *
                "Their 13.89 km model had 5 points across the narrowest part of Nares.")
end
print(read(geo_report, String))

#####
##### Figure: their Fig. 1 region, and the whole domain with T1/T2's reached cells
#####

geo_fig = Figure(size = (1500, 750))

function geo_map!(ax; reached = nothing)
    land = ifelse.(geo_wet, NaN, 1.0)
    heatmap!(ax, geo_xc, geo_yc, land; colormap = [:grey70, :grey70], colorrange = (0, 1), nan_color = :transparent)
    if !isnothing(reached)
        heatmap!(ax, geo_xc, geo_yc, ifelse.(reached, 1.0, NaN); colormap = [(:gold, 0.35), (:gold, 0.35)],
                 colorrange = (0, 1), nan_color = :transparent)
    end
    contour!(ax, geo_xc, geo_yc, geo_D; levels = 100:100:500, color = :steelblue, linewidth = 0.6)
    contour!(ax, geo_xc, geo_yc, geo_D; levels = 1000:1000:5000, color = :navy, linewidth = 1.2)
    for φ in 60:5:85   # parallels and meridians as in their Fig. 1
        lines!(ax, [geo_project(λ, φ) for λ in -180:1:180]; color = (:black, 0.25), linewidth = 0.5)
    end
    for λ in -180:20:160
        lines!(ax, [geo_project(λ, φ) for φ in 55:0.5:90]; color = (:black, 0.25), linewidth = 0.5)
    end
    for (name, (sᵘ, sᵛ)) in geo_faces   # section faces: red open, black closed (on land)
        segments_open, segments_closed = Point2f[], Point2f[]
        for (i, j) in Tuple.(findall(!=(0), sᵘ))
            x = (geo_x₁ + (i - 1) * geo_Δx) / 1e3
            append!(geo_open_u(i, j) ? segments_open : segments_closed,
                    [Point2f(x, geo_yc[j] - geo_Δy / 2e3), Point2f(x, geo_yc[j] + geo_Δy / 2e3)])
        end
        for (i, j) in Tuple.(findall(!=(0), sᵛ))
            y = (geo_y₁ + (j - 1) * geo_Δy) / 1e3
            append!(geo_open_v(i, j) ? segments_open : segments_closed,
                    [Point2f(geo_xc[i] - geo_Δx / 2e3, y), Point2f(geo_xc[i] + geo_Δx / 2e3, y)])
        end
        isempty(segments_closed) || linesegments!(ax, segments_closed; color = :black, linewidth = 1.5)
        isempty(segments_open) || linesegments!(ax, segments_open; color = :red, linewidth = 2.5)
    end
    return ax
end

# Their Fig. 1: 120°W–0°, 72–86°N
geo_box = [geo_project(λ, φ) for λ in -120:5:0, φ in (72, 86)]
geo_ax1 = Axis(geo_fig[1, 1]; title = @sprintf("%g km: sea floor (100 m contours to 500 m, then every 1000 m), sections", geo_spacing_km),
               aspect = DataAspect(), xlabel = "x (km)", ylabel = "y (km)")
geo_map!(geo_ax1)
limits!(geo_ax1, minimum(p[1] for p in geo_box), maximum(p[1] for p in geo_box),
                 minimum(p[2] for p in geo_box), maximum(p[2] for p in geo_box))
for (label, λ, φ) in (("Greenland", -40, 76), ("Ellesmere I.", -80, 80), ("Baffin Bay", -66, 73.5),
                      ("Fram Strait", -5, 79.5), ("M'Clure Str.", -120, 75.5), ("Lancaster Sd.", -84, 74.2))
    text!(geo_ax1, geo_project(λ, φ); text = label, fontsize = 12, align = (:center, :center))
end

geo_ax2 = Axis(geo_fig[1, 2]; title = "Whole domain; gold: reached from the pole with Fram, BSO, Davis closed (T1)",
               aspect = DataAspect(), xlabel = "x (km)", ylabel = "y (km)")
geo_map!(geo_ax2; reached = geo_T1)

geo_ax3 = Axis(geo_fig[1, 3]; title = "Archipelago; gold: reached with Nares, Jones, Lancaster, Fram, BSO closed (T2)",
               aspect = DataAspect(), xlabel = "x (km)", ylabel = "y (km)")
geo_map!(geo_ax3; reached = geo_T2)
geo_caa = [geo_project(λ, φ) for λ in -130:5:-55, φ in (62, 84)]
limits!(geo_ax3, minimum(p[1] for p in geo_caa), maximum(p[1] for p in geo_caa),
                 minimum(p[2] for p in geo_caa), maximum(p[2] for p in geo_caa))

save(joinpath(geo_output_dir, geo_name * ".png"), geo_fig)

#####
##### Their Fig. 1 on its own: the wedge 120°W–0°, 72–88°N, turned so that 60°W points down as in theirs
#####
#
# Our projection has its central meridian at 40°W; theirs is vertical at about 60°W, a turn of 20° counterclockwise.
# Land and contours are turned by Makie (rotate!), lines and labels by geo_rotate; the limits come from the turned wedge.

geo_turn = deg2rad(20)
geo_rotate(p) = Point2f(p[1] * cos(geo_turn) - p[2] * sin(geo_turn), p[1] * sin(geo_turn) + p[2] * cos(geo_turn))
geo_ccc = (Center(), Center(), Center())
geo_λ = [mod(λnode(i, j, 1, geo_grid, geo_ccc...) + 180, 360) - 180 for i in 1:geo_Nx, j in 1:geo_Ny]
geo_φ = [φnode(i, j, 1, geo_grid, geo_ccc...) for i in 1:geo_Nx, j in 1:geo_Ny]
geo_in_wedge = (-120 .≤ geo_λ .≤ 0) .& (72 .≤ geo_φ .≤ 88)
# One cell further than the wedge, so that the contours reach its edge
geo_near_wedge = (-125 .≤ geo_λ .≤ 5) .& (70 .≤ geo_φ .≤ 89)

geo_fig1 = Figure(size = (1300, 900))
geo_ax = Axis(geo_fig1[1, 1]; aspect = DataAspect(),
              title = @sprintf("Our %g km sea floor as in Joyce & Proshutinsky (2007) Fig. 1: 100 m contours to 500 m, then every 1000 m", geo_spacing_km))
hidedecorations!(geo_ax)
hidespines!(geo_ax)

# Land and contours drawn on the projected grid, then turned by Makie (rotate! about the pole at the origin)
geo_land_wedge = ifelse.(geo_in_wedge .& .!geo_wet, 1.0, NaN)
geo_D_wedge = ifelse.(geo_near_wedge, geo_D, NaN)   # one cell beyond the wedge, so the contours reach its edge
geo_turned = [heatmap!(geo_ax, geo_xc, geo_yc, geo_land_wedge; colormap = [:grey70, :grey70], colorrange = (0, 1),
                       nan_color = :transparent),
              contour!(geo_ax, geo_xc, geo_yc, geo_D_wedge; levels = 100:100:500, color = :steelblue, linewidth = 0.7),
              contour!(geo_ax, geo_xc, geo_yc, geo_D_wedge; levels = 1000:1000:5000, color = :black, linewidth = 1.4)]
for geo_plot in geo_turned
    rotate!(geo_plot, Vec3f(0, 0, 1), geo_turn)
end

# The wedge's edges, parallels and meridians as in theirs
geo_edge = vcat([geo_project(-120.0, φ) for φ in 72:0.5:88], [geo_project(λ, 88.0) for λ in -120:1:0],
                [geo_project(0.0, φ) for φ in 88:-0.5:72], [geo_project(λ, 72.0) for λ in 0:-1:-120])
lines!(geo_ax, geo_rotate.(geo_edge); color = :black, linewidth = 3)
geo_frame = geo_rotate.(geo_edge)
limits!(geo_ax, minimum(p[1] for p in geo_frame) - 150, maximum(p[1] for p in geo_frame) + 150,
                minimum(p[2] for p in geo_frame) - 150, maximum(p[2] for p in geo_frame) + 100)
for φ in (75, 80, 85)
    lines!(geo_ax, geo_rotate.([geo_project(λ, φ) for λ in -120:1:0]); color = (:black, 0.3), linewidth = 0.5)
    text!(geo_ax, geo_rotate(geo_project(-123.0, φ)); text = "$(φ)°N", fontsize = 13, align = (:center, :center))
end
for λ in -120:20:0
    lines!(geo_ax, geo_rotate.([geo_project(λ, φ) for φ in 72:0.5:88]); color = (:black, 0.3), linewidth = 0.5)
    text!(geo_ax, geo_rotate(geo_project(λ, 70.8)); text = λ == 0 ? "0°" : "$(-λ)°W", fontsize = 13, align = (:center, :center))
end

# Sections inside the wedge (red open faces, black on land), and their labels
for (name, (sᵘ, sᵛ)) in geo_faces
    segments_open, segments_closed = Point2f[], Point2f[]
    for (i, j) in Tuple.(findall(!=(0), sᵘ))
        x = (geo_x₁ + (i - 1) * geo_Δx) / 1e3
        append!(geo_open_u(i, j) ? segments_open : segments_closed,
                geo_rotate.([Point2f(x, geo_yc[j] - geo_Δy / 2e3), Point2f(x, geo_yc[j] + geo_Δy / 2e3)]))
    end
    for (i, j) in Tuple.(findall(!=(0), sᵛ))
        y = (geo_y₁ + (j - 1) * geo_Δy) / 1e3
        append!(geo_open_v(i, j) ? segments_open : segments_closed,
                geo_rotate.([Point2f(geo_xc[i] - geo_Δx / 2e3, y), Point2f(geo_xc[i] + geo_Δx / 2e3, y)]))
    end
    isempty(segments_closed) || linesegments!(geo_ax, segments_closed; color = :black, linewidth = 1.5)
    isempty(segments_open) || linesegments!(geo_ax, segments_open; color = :red, linewidth = 3)
end
for (label, λ, φ, label_size) in (("Greenland", -40, 77, 26), ("Ellesmere Island", -80, 80.5, 14), ("Nares Strait", -66, 80.0, 13),
                            ("Fram Strait", -5, 80.5, 14), ("M'Clure Strait", -118, 75.2, 13), ("Barrow Strait", -97, 74.5, 13),
                            ("Lancaster Sound", -82, 74.0, 13), ("Baffin Bay", -66, 73.0, 14))
    text!(geo_ax, geo_rotate(geo_project(λ, φ)); text = label, fontsize = label_size, align = (:center, :center), font = :bold)
end

save(joinpath(geo_output_dir, geo_name * "_fig1.png"), geo_fig1)
@info "Geometry report and figure in $geo_output_dir: $geo_name.md, $geo_name.png"
