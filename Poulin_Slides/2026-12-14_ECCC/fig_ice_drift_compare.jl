# Slide 8: mean sea-ice drift over the validation year (Sep 2005 – Aug 2006), model beside GLORYS12, for a slide: no
# frame, short panel titles, one colour scale and colour bar, arrows ∝ speed every ~150 km.
#
#   ice_drift_compare      the two maps
#   ice_drift_compare_caa  the same, zoomed on the Archipelago and Nares Strait (0–5 cm/s, arrows for direction)
#   ice_drift_compare.md   mean speeds over the pixels where both have ice, for the speaker notes
#
# Reads the .jld2 that analysis/ice_drift.jl --model wrote (ice_drift_2005-09-01_2006-08-31.jld2, in the run's folder):
# GLORYS's and the model's mean drift on the same polar grid (same criteria: days with ice ≥ 15 %, shown where ice on
# ≥ 30 % of days). Land: where GLORYS has no ocean. To give the file directly:
#   ice_drift_compare_file = "/path/to/ice_drift_2005-09-01_2006-08-31.jld2"
# before the include (or make_all.jl with slides_only = ["fig_ice_drift_compare.jl"]).

include(joinpath(@__DIR__, "common.jl"))
using JLD2

# The period: the validation year by default; another one with, before the include,
#   ice_drift_compare_period = ("2006-01-01", "2006-04-30")
# (needs analysis/ice_drift.jl --model run for those dates); its figures get the dates in their names
const idc_period = isdefined(Main, :ice_drift_compare_period) ? Main.ice_drift_compare_period : ("2005-09-01", "2006-08-31")
const idc_name   = "ice_drift_$(idc_period[1])_$(idc_period[2]).jld2"
const idc_suffix = idc_period == ("2005-09-01", "2006-08-31") ? "" : "_$(idc_period[1])_$(idc_period[2])"
const idc_label  = idc_period == ("2005-09-01", "2006-08-31") ? "Sep 2005 – Aug 2006" :
                   "$(Dates.format(Date(idc_period[1]), "u yyyy")) – $(Dates.format(Date(idc_period[2]), "u yyyy"))"
const idc_roots = ["/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-ne-glorys/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-098/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-figures/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-prc/output"]

function idc_find()
    isdefined(Main, :ice_drift_compare_file) && return Main.ice_drift_compare_file
    for root in idc_roots     # the talk's reference run (runs.toml) first
        f = joinpath(root, slides_setup["reference_run"], idc_name)
        isfile(f) && return f
    end
    for root in idc_roots
        isdir(root) || continue
        for run in readdir(root; join = true)
            f = joinpath(run, idc_name)
            isfile(f) && return f
        end
    end
    error("$idc_name not found in any run folder under $(join(idc_roots, ", ")). Find it with\n" *
          "  find /mnt/autofs/bow.math/scratch/fpoulin/software -maxdepth 4 -name '$idc_name'\n" *
          "and set ice_drift_compare_file = \"<that path>\" before the include.")
end

idc_file = idc_find()
@info "Reading $idc_file"
idc = jldopen(idc_file) do f
    haskey(f, "model") || error("$idc_file has no model fields: it was made without --model")
    (; x = Float64.(f["x_km"]), a = Float64.(f["concentration"]),
       gvx = Float64.(f["vx"]), gvy = Float64.(f["vy"]), gs = Float64.(f["speed_cm_s"]),
       mvx = Float64.(f["model/vx"]), mvy = Float64.(f["model/vy"]), ms = Float64.(f["model/speed_cm_s"]))
end
idc_n, idc_rmax = length(idc.x), maximum(idc.x)

# The model's map has empty pixels in a regular pattern where its grid (7.5–15 km) is coarser than the ~9 km pixels.
# Fill them from their filled neighbours (mean of ≥ 2 of the 8), a few passes, only where GLORYS has ocean: a
# display fix, the means are unchanged where the model had data.
function idc_fill(vx, vy, ocean; passes = 4)
    vx, vy = copy(vx), copy(vy)
    for _ in 1:passes
        nx, ny = copy(vx), copy(vy)
        for i in 2:size(vx, 1)-1, j in 2:size(vx, 2)-1
            (isfinite(vx[i, j]) || !ocean[i, j]) && continue
            around = [(i + a, j + b) for a in -1:1, b in -1:1 if (a, b) != (0, 0) && isfinite(vx[i + a, j + b])]
            length(around) ≥ 2 || continue
            nx[i, j] = sum(vx[p...] for p in around) / length(around)
            ny[i, j] = sum(vy[p...] for p in around) / length(around)
        end
        vx, vy = nx, ny
    end
    return vx, vy
end
idc_filled = idc_fill(idc.mvx, idc.mvy, isfinite.(idc.a))
idc = merge(idc, (; mvx = idc_filled[1], mvy = idc_filled[2], ms = 100 .* hypot.(idc_filled[1], idc_filled[2]),
                    ms_raw = idc.ms))   # ms_raw: the unfilled speeds, for the numbers
idc_in   = [hypot(x, y) ≤ idc_rmax for x in idc.x, y in idc.x]
idc_land = [idc_in[i, j] && !isfinite(idc.a[i, j]) ? 1.0 : NaN for i in 1:idc_n, j in 1:idc_n]
idc_sea  = [idc_in[i, j] &&  isfinite(idc.a[i, j]) ? 1.0 : NaN for i in 1:idc_n, j in 1:idc_n]

# Arrows ∝ speed every `spacing` km (`km_per_ms` km of arrow per m/s), tip inside the circle and the limits
idc_dx = step(range(first(idc.x), last(idc.x); length = idc_n))
function idc_arrows(vx, vy, speed; spacing = 150, km_per_ms = 1000, lims = (-idc_rmax, idc_rmax, -idc_rmax, idc_rmax),
                    length_km = nothing)
    s = max(1, round(Int, spacing / idc_dx))
    xs, ys, us, vs = Float64[], Float64[], Float64[], Float64[]
    for i in 1:s:idc_n, j in 1:s:idc_n
        (isfinite(speed[i, j]) && speed[i, j] > 0.1) || continue
        x, y = idc.x[i], idc.x[j]
        (lims[1] ≤ x ≤ lims[2] && lims[3] ≤ y ≤ lims[4]) || continue
        u, v = km_per_ms * vx[i, j], km_per_ms * vy[i, j]
        if !isnothing(length_km)   # direction only: length length_km(speed in cm/s)
            L = length_km(speed[i, j]) / hypot(u, v)
            u, v = L * u, L * v
        end
        hypot(x + u, y + v) < idc_rmax || continue
        push!(xs, x); push!(ys, y); push!(us, u); push!(vs, v)
    end
    return xs, ys, us, vs
end

function idc_panel!(ax, vx, vy, speed; colorrange = (0, 10), spacing = 150, km_per_ms = 1000,
                    lims = (-idc_rmax, idc_rmax, -idc_rmax, idc_rmax), shaftwidth = 1.8, tip = 8, length_km = nothing)
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, idc.x, idc.x, idc_sea;  colormap = [:white, :white],     colorrange = (0, 2), nan_color = :transparent)
    heatmap!(ax, idc.x, idc.x, idc_land; colormap = [:grey80, :grey80],   colorrange = (0, 2), nan_color = :transparent)
    hm = heatmap!(ax, idc.x, idc.x, speed; colormap = :viridis, colorrange, highclip = :yellow,
                  nan_color = :transparent)
    arrows2d!(ax, idc_arrows(vx, vy, speed; spacing, km_per_ms, lims, length_km)...; color = :black, shaftwidth,
              tipwidth = tip, tiplength = tip)
    limits!(ax, lims...)
    return hm
end

# Mean speed over the pixels where both have ice
idc_both  = isfinite.(idc.ms_raw) .& isfinite.(idc.gs)
idc_mmean = sum(idc.ms_raw[idc_both]) / count(idc_both)
idc_gmean = sum(idc.gs[idc_both]) / count(idc_both)

set_theme!(slide_theme())
fig = Figure(size = (1800, 1000), figure_padding = (10, 10, 10, 10))
idc_panel!(Axis(fig[1, 1]; aspect = DataAspect(), title = "Model", titlefont = :bold, titlesize = 34),
           idc.mvx, idc.mvy, idc.ms)
hm = idc_panel!(Axis(fig[1, 2]; aspect = DataAspect(), title = "GLORYS12", titlefont = :bold, titlesize = 34),
                idc.gvx, idc.gvy, idc.gs)
Colorbar(fig[2, 1:2], hm; vertical = false, flipaxis = false, width = Relative(0.5), height = 16,
         label = "mean ice speed, $idc_label (cm/s); arrows: 10 cm/s ≈ 100 km", labelsize = 26, ticklabelsize = 24)
colgap!(fig.layout, 20); rowgap!(fig.layout, 10)
save_slide("ice_drift_compare" * idc_suffix, fig)

# The Archipelago and Nares Strait: 0–5 cm/s; arrows every ~90 km showing direction (length grows with √speed, at most
# 70 km), so the fast Baffin Bay ice does not swamp the channels
idc_polar(λ, φ) = (r = 2 * 6371.0 * tand((90 - φ) / 2); (r * sind(λ), -r * cosd(λ)))
idc_box = [idc_polar(λ, φ) for λ in range(-135, -55; length = 30), φ in (69.0, 84.0)]
idc_zoom = (minimum(first.(idc_box)), maximum(first.(idc_box)), minimum(last.(idc_box)), maximum(last.(idc_box)))
idc_zoom_aspect = (idc_zoom[2] - idc_zoom[1]) / (idc_zoom[4] - idc_zoom[3])
zfig = Figure(size = (round(Int, 2 * 850 * idc_zoom_aspect) + 60, 1000), figure_padding = (10, 10, 10, 10))
zkw = (; colorrange = (0, 5), spacing = 90, lims = idc_zoom, shaftwidth = 1.6, tip = 7,
         length_km = sp -> min(70.0, 30 * sqrt(sp)))
idc_panel!(Axis(zfig[1, 1]; aspect = DataAspect(), title = "Model", titlefont = :bold, titlesize = 34),
           idc.mvx, idc.mvy, idc.ms; zkw...)
zhm = idc_panel!(Axis(zfig[1, 2]; aspect = DataAspect(), title = "GLORYS12", titlefont = :bold, titlesize = 34),
                 idc.gvx, idc.gvy, idc.gs; zkw...)
Colorbar(zfig[2, 1:2], zhm; vertical = false, flipaxis = false, width = Relative(0.8), height = 16,
         label = "mean ice speed, $idc_label (cm/s); arrows show direction", labelsize = 26, ticklabelsize = 24)
colgap!(zfig.layout, 15); rowgap!(zfig.layout, 10)
save_slide("ice_drift_compare_caa" * idc_suffix, zfig)

write(joinpath(slides_figs, "ice_drift_compare$(idc_suffix).md"),
      "# ice_drift_compare (slide 8)\n\nSource: $idc_file\n\n" *
      @sprintf("Mean ice speed over the %d pixels (~9 km) where both have ice: model %.2f cm/s, GLORYS12 %.2f cm/s (ratio %.2f).\n",
               count(idc_both), idc_mmean, idc_gmean, idc_mmean / idc_gmean))
@info @sprintf("Mean speed where both have ice: model %.2f, GLORYS %.2f cm/s (×%.2f)", idc_mmean, idc_gmean, idc_mmean / idc_gmean)
