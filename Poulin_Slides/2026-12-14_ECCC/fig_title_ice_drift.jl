# GLORYS12 mean sea-ice drift, Sep 2005 – Aug 2006, cleaned up for the title slide (slide 1) and a body slide. Reads the
# polar-grid means that analysis/ice_drift.jl already wrote (ice_drift_glorys_2005-09-01_2006-08-31.jld2); no GLORYS
# files are read again, so it runs in seconds.
#
#   title_ice_drift_light   no text, no frame, no colour bar; outside the 65°N circle transparent; land light grey,
#                           ice-free ocean white; for a white or light title slide
#   title_ice_drift_dark    the same for the navy template (1F2A44): ice-free ocean in the slide's navy (it disappears
#                           into the slide), land a lighter slate
#   ice_drift_glorys_clean  body-slide version: short title, slim colour bar, no frame
#
# Colour: cmocean "ice", sequential (readable in grey and by colour-blind viewers), 0–10 cm/s, faster at the top
# colour; dark version slow → fast = blue-grey → white, light version reversed (pale blue → dark navy). Arrows in
# Okabe–Ito orange, visible on both. Body slide: arrows ∝ speed (10 cm/s ≈ 100 km) every
# ~150 km. Title slide: fewer, thicker arrows (~250 km apart, length ∝ √speed, at most 220 km; direction only; the version on the slide). Arrows
# whose tip would leave the 65°N circle are dropped. Same criteria as ice_drift.jl: mean over days with ice ≥ 15 %,
# shown where ice on ≥ 30 % of days.
#
# The .jld2 is looked for in the run folders under the roots below (the first found is used); to give it directly:
#   title_ice_drift_file = "/path/to/ice_drift_glorys_2005-09-01_2006-08-31.jld2"
# before the include (or make_all.jl with slides_only = ["fig_title_ice_drift.jl"]).

include(joinpath(@__DIR__, "common.jl"))
using JLD2

const tid_name  = "ice_drift_glorys_2005-09-01_2006-08-31.jld2"
const tid_roots = ["/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-098/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-figures/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-ne-glorys/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-prc/output"]

function tid_find()
    isdefined(Main, :title_ice_drift_file) && return Main.title_ice_drift_file
    for root in tid_roots
        isdir(root) || continue
        isfile(joinpath(root, tid_name)) && return joinpath(root, tid_name)
        for run in readdir(root; join = true)
            f = joinpath(run, tid_name)
            isfile(f) && return f
        end
    end
    error("$tid_name not found in any run folder under $(join(tid_roots, ", ")). Find it with\n" *
          "  find /mnt/autofs/bow.math/scratch/fpoulin/software -maxdepth 4 -name '$tid_name'\n" *
          "and set title_ice_drift_file = \"<that path>\" before the include.")
end

tid_file = tid_find()
@info "Reading $tid_file"
tid_x, tid_vx, tid_vy, tid_speed, tid_a = jldopen(tid_file) do f
    Float64.(f["x_km"]), Float64.(f["vx"]), Float64.(f["vy"]), Float64.(f["speed_cm_s"]), Float64.(f["concentration"])
end
tid_n    = length(tid_x)
tid_rmax = maximum(tid_x)                                          # the 65°N circle (ice_drift.jl's grid edge)
tid_in   = [hypot(x, y) ≤ tid_rmax for x in tid_x, y in tid_x]
# ice_drift.jl stores the mean concentration: NaN on land and outside the circle, finite over the ocean
tid_land  = [tid_in[i, j] && !isfinite(tid_a[i, j]) ? 1.0 : NaN for i in 1:tid_n, j in 1:tid_n]
tid_ocean = [tid_in[i, j] &&  isfinite(tid_a[i, j]) ? 1.0 : NaN for i in 1:tid_n, j in 1:tid_n]

tc(s) = CairoMakie.Makie.to_color(s)   # "#RRGGBB" → colour
# cmocean "ice" (black-navy → white), trimmed so the slowest ice does not vanish into the background:
#   dark slides: slow = blue-grey, fast = white;   light slides: reversed, slow = pale blue, fast = dark navy
tid_ice = try CairoMakie.Makie.resample_cmap(:ice, 256) catch; CairoMakie.Makie.resample_cmap(:viridis, 256) end
tid_colormaps = (dark = tid_ice[70:end], light = reverse(tid_ice)[35:end])
const tid_km_per_cm_s = 10.0
tid_dx = step(range(first(tid_x), last(tid_x); length = tid_n))

# Arrows every `spacing_km` where the ice moves (> 0.5 cm/s), tip inside the circle. `length_km(speed)` gives the
# arrow length: ∝ speed on the body slide (10 cm/s ≈ 100 km); on the title slide ∝ √speed, capped, so the slow
# interior (Transpolar Drift, Beaufort Gyre) shows its direction too (no scale is shown there).
function tid_arrow_set(spacing_km, length_km)
    s = max(1, round(Int, spacing_km / tid_dx))
    xs, ys, us, vs = Float64[], Float64[], Float64[], Float64[]
    for i in 1:s:tid_n, j in 1:s:tid_n
        sp = tid_speed[i, j]
        (isfinite(sp) && sp > 0.5) || continue
        L = length_km(sp) / sp                       # km per (cm/s) along the drift
        u, v = L * 100 * tid_vx[i, j], L * 100 * tid_vy[i, j]
        hypot(tid_x[i] + u, tid_x[j] + v) < tid_rmax || continue
        push!(xs, tid_x[i]); push!(ys, tid_x[j]); push!(us, u); push!(vs, v)
    end
    return (; xs, ys, us, vs)
end
tid_body_arrows  = tid_arrow_set(150, sp -> tid_km_per_cm_s * sp)
tid_title_arrows = tid_arrow_set(250, sp -> min(220.0, 90 * sqrt(sp)))

function tid_map!(ax; land, ocean, arrow_colour, colormap, arrows = tid_body_arrows,
                  shaftwidth = 1.5, tipwidth = 7, tiplength = 7)
    hidedecorations!(ax); hidespines!(ax)
    ax.backgroundcolor = :transparent
    heatmap!(ax, tid_x, tid_x, tid_ocean; colormap = [ocean, ocean], colorrange = (0, 2), nan_color = :transparent)
    heatmap!(ax, tid_x, tid_x, tid_land;  colormap = [land, land],   colorrange = (0, 2), nan_color = :transparent)
    hm = heatmap!(ax, tid_x, tid_x, tid_speed; colormap, colorrange = (0, 10),
                  nan_color = :transparent)   # faster than 10 cm/s: the top colour
    arrows2d!(ax, arrows.xs, arrows.ys, arrows.us, arrows.vs; color = arrow_colour, shaftwidth, tipwidth, tiplength)
    limits!(ax, -tid_rmax, tid_rmax, -tid_rmax, tid_rmax)
    return hm
end

# Title slide, light and dark: square, nothing but the map
for (name, land, ocean, arrow_colour, colormap) in
        (("title_ice_drift_light", tc("#D4D4D4"), tc("#FFFFFF"), (tc("#E69F00"), 0.95), tid_colormaps.light),
         ("title_ice_drift_dark",  tc("#3A4766"), tc("#1F2A44"), (tc("#E69F00"), 0.95), tid_colormaps.dark))
    fig = Figure(size = (1000, 1000), backgroundcolor = :transparent, figure_padding = 0)
    tid_map!(Axis(fig[1, 1]; aspect = DataAspect()); land, ocean, arrow_colour, colormap,
             arrows = tid_title_arrows, shaftwidth = 5, tipwidth = 18, tiplength = 16)
    save_slide(name, fig)
end

# Body slide: short title, slim colour bar
set_theme!(slide_theme())
fig = Figure(size = (1000, 1120), figure_padding = (10, 10, 10, 10))
hm = tid_map!(Axis(fig[1, 1]; aspect = DataAspect(), title = "GLORYS12 mean sea-ice drift, Sep 2005 – Aug 2006");
              land = tc("#D4D4D4"), ocean = tc("#FFFFFF"), arrow_colour = (tc("#E69F00"), 0.95),
              colormap = tid_colormaps.light)
Colorbar(fig[2, 1], hm; vertical = false, flipaxis = false, width = Relative(0.6), height = 12,
         label = "ice speed (cm/s); arrows: 10 cm/s ≈ 100 km")
rowgap!(fig.layout, 8)
save_slide("ice_drift_glorys_clean", fig)

write(joinpath(slides_figs, "title_ice_drift.md"),
      "# title_ice_drift (slide 1), ice_drift_glorys_clean\n\n" *
      "Source: $tid_file\n\n" *
      "Credit line for the slide: \"Mean sea-ice drift, Sep 2005 – Aug 2006, GLORYS12 (Copernicus Marine Service)\".\n" *
      "Arrows: title $(length(tid_title_arrows.xs)) (~250 km apart, length 90√speed km, at most 220 km); " *
      "body $(length(tid_body_arrows.xs)) (~150 km apart, 10 cm/s ≈ 100 km).\n")
