# Slide 8: mean sea-ice drift over the validation year (Sep 2005 – Aug 2006), model beside GLORYS12, for a slide: no
# frame, short panel titles, one colour scale and colour bar, arrows ∝ speed every ~150 km.
#
#   ice_drift_compare      the two maps
#   ice_drift_compare.md   mean speeds over the pixels where both have ice, for the speaker notes
#
# Reads the .jld2 that analysis/ice_drift.jl --model wrote (ice_drift_2005-09-01_2006-08-31.jld2, in the run's folder):
# GLORYS's and the model's mean drift on the same polar grid (same criteria: days with ice ≥ 15 %, shown where ice on
# ≥ 30 % of days). Land: where GLORYS has no ocean. To give the file directly:
#   ice_drift_compare_file = "/path/to/ice_drift_2005-09-01_2006-08-31.jld2"
# before the include (or make_all.jl with slides_only = ["fig_ice_drift_compare.jl"]).

include(joinpath(@__DIR__, "common.jl"))
using JLD2

const idc_name  = "ice_drift_2005-09-01_2006-08-31.jld2"
const idc_roots = ["/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-ne-glorys/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-098/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-figures/output",
                   "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-prc/output"]

function idc_find()
    isdefined(Main, :ice_drift_compare_file) && return Main.ice_drift_compare_file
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
idc_in   = [hypot(x, y) ≤ idc_rmax for x in idc.x, y in idc.x]
idc_land = [idc_in[i, j] && !isfinite(idc.a[i, j]) ? 1.0 : NaN for i in 1:idc_n, j in 1:idc_n]
idc_sea  = [idc_in[i, j] &&  isfinite(idc.a[i, j]) ? 1.0 : NaN for i in 1:idc_n, j in 1:idc_n]

# Arrows ∝ speed (10 cm/s ≈ 100 km) every ~150 km, tip inside the circle
idc_dx = step(range(first(idc.x), last(idc.x); length = idc_n))
function idc_arrows(vx, vy, speed)
    s = max(1, round(Int, 150 / idc_dx))
    xs, ys, us, vs = Float64[], Float64[], Float64[], Float64[]
    for i in 1:s:idc_n, j in 1:s:idc_n
        (isfinite(speed[i, j]) && speed[i, j] > 0.3) || continue
        u, v = 1000 * vx[i, j], 1000 * vy[i, j]          # 10 cm/s = 0.1 m/s → 100 km
        hypot(idc.x[i] + u, idc.x[j] + v) < idc_rmax || continue
        push!(xs, idc.x[i]); push!(ys, idc.x[j]); push!(us, u); push!(vs, v)
    end
    return xs, ys, us, vs
end

function idc_panel!(ax, vx, vy, speed)
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, idc.x, idc.x, idc_sea;  colormap = [:white, :white],     colorrange = (0, 2), nan_color = :transparent)
    heatmap!(ax, idc.x, idc.x, idc_land; colormap = [:grey80, :grey80],   colorrange = (0, 2), nan_color = :transparent)
    hm = heatmap!(ax, idc.x, idc.x, speed; colormap = :viridis, colorrange = (0, 10), highclip = :yellow,
                  nan_color = :transparent)
    arrows2d!(ax, idc_arrows(vx, vy, speed)...; color = :black, shaftwidth = 1.8, tipwidth = 8, tiplength = 8)
    limits!(ax, -idc_rmax, idc_rmax, -idc_rmax, idc_rmax)
    return hm
end

# Mean speed over the pixels where both have ice
idc_both  = isfinite.(idc.ms) .& isfinite.(idc.gs)
idc_mmean = sum(idc.ms[idc_both]) / count(idc_both)
idc_gmean = sum(idc.gs[idc_both]) / count(idc_both)

set_theme!(slide_theme())
fig = Figure(size = (1800, 1000), figure_padding = (10, 10, 10, 10))
idc_panel!(Axis(fig[1, 1]; aspect = DataAspect(), title = "Model", titlefont = :bold, titlesize = 34),
           idc.mvx, idc.mvy, idc.ms)
hm = idc_panel!(Axis(fig[1, 2]; aspect = DataAspect(), title = "GLORYS12", titlefont = :bold, titlesize = 34),
                idc.gvx, idc.gvy, idc.gs)
Colorbar(fig[2, 1:2], hm; vertical = false, flipaxis = false, width = Relative(0.5), height = 16,
         label = "mean ice speed, Sep 2005 – Aug 2006 (cm/s); arrows: 10 cm/s ≈ 100 km", labelsize = 26, ticklabelsize = 24)
colgap!(fig.layout, 20); rowgap!(fig.layout, 10)
save_slide("ice_drift_compare", fig)

write(joinpath(slides_figs, "ice_drift_compare.md"),
      "# ice_drift_compare (slide 8)\n\nSource: $idc_file\n\n" *
      @sprintf("Mean ice speed over the %d pixels (~9 km) where both have ice: model %.2f cm/s, GLORYS12 %.2f cm/s (ratio %.2f).\n",
               count(idc_both), idc_mmean, idc_gmean, idc_mmean / idc_gmean))
@info @sprintf("Mean speed where both have ice: model %.2f, GLORYS %.2f cm/s (×%.2f)", idc_mmean, idc_gmean, idc_mmean / idc_gmean)
