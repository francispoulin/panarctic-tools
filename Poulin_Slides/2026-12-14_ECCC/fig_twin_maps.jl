# The two twins of 10 Dec (patch 251) against the reference hindcast (250), as maps on the model's own grid (the same
# grid in all three runs, so no regridding): sea level η and ice speed, a monthly mean.
#
#   twin_fields_<yyyy-mm>    2 rows (η, ice speed) × 3 columns (reference, air–ice twin, P* twin): the fields themselves,
#                            one colour scale per row
#   twin_maps_<yyyy-mm>      2 rows (η, ice speed) × 3 columns (reference; air–ice drag 1.4e-3 − reference;
#                            P* 4e4 − reference); the reference on its own colour scale, both differences on one
#   twin_maps_<yyyy-mm>.md   domain means (ice speed where ice), for the speaker notes
#
# Reads arctic_ocean.jld2 (η) and arctic_sea_ice.jld2 (uᵢ, vᵢ, ℵ) of each run, daily means, one 2D field at a time
# (OnDisk). The reference is still running: it is read as it is written (read-only); if a read fails, run again.
# The month: twin_maps_month = Date(2004, 12) before the include (default December 2004, the last full month).

include(joinpath(@__DIR__, "common.jl"))
using Oceananigans
using Oceananigans.OutputReaders: OnDisk

const tw_root = "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-098/output"
const tw_runs = [("reference", "hindcast_2004_2006_7p5km_nz50_albedo_ib_cd1e-3"),
                 ("air–ice drag 1.4 × 10⁻³", "sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_airice1p4e-3"),
                 ("ice strength P* = 4 × 10⁴ N/m²", "sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_pstar4e4")]
const tw_month = isdefined(Main, :twin_maps_month) ? Main.twin_maps_month : Date(2004, 12)
const tw_start = DateTime(2004, 9, 1)   # all three runs start on 1 Sep 2004

# Monthly mean of a 2D output (index ranges trimmed to the cell centres)
function tw_month_mean(path, name)
    isfile(path) || error("Not found: $path")
    fts = FieldTimeSeries(path, name; backend = OnDisk())
    days = [tw_start + Second(round(Int, t)) - Hour(12) for t in fts.times]   # middle of each daily average
    picks = findall(d -> Date(year(d), month(d)) == tw_month, days)
    isempty(picks) && error("$path has no days in $(Dates.format(tw_month, "yyyy-mm")) (last: $(Date(last(days))))")
    total = zeros(size(interior(fts[first(picks)]), 1), size(interior(fts[first(picks)]), 2))
    for n in picks
        total .+= Float64.(interior(fts[n])[:, :, 1])
    end
    return total ./ length(picks), fts.grid, length(picks)
end

# Face-to-centre averages, so u and v meet at cell centres (a face field has one more point along its own direction)
tw_centre_x(a, Nx) = size(a, 1) == Nx + 1 ? (a[1:end-1, :] .+ a[2:end, :]) ./ 2 : a
tw_centre_y(a, Ny) = size(a, 2) == Ny + 1 ? (a[:, 1:end-1] .+ a[:, 2:end]) ./ 2 : a

tw = Dict{String, Any}()
for (label, run) in tw_runs
    ocean, ice = joinpath(tw_root, run, "arctic_ocean.jld2"), joinpath(tw_root, run, "arctic_sea_ice.jld2")
    η, grid, ndays = tw_month_mean(ocean, "η")
    Nx, Ny = size(η)
    u, _, _ = tw_month_mean(ice, "uᵢ")
    v, _, _ = tw_month_mean(ice, "vᵢ")
    a, _, _ = tw_month_mean(ice, "ℵ")
    speed = 100 .* hypot.(tw_centre_x(u, Nx), tw_centre_y(v, Ny))       # cm/s
    zb = grid.immersed_boundary.bottom_height              # an offset array (halos), not a Field
    land = [zb[i, j, 1] >= 0 for i in 1:Nx, j in 1:Ny]
    η[land] .= NaN
    speed[land .| (a .< 0.15)] .= NaN                                    # ice speed where the mean ice cover ≥ 15 %
    tw[label] = (; η = 100 .* (η .- sum(filter(isfinite, η)) / count(isfinite, η)),   # cm, relative to its domain mean
                   speed, land, ndays)
    @info "$label: $ndays days of $(Dates.format(tw_month, "u yyyy"))"
end

ref = tw["reference"]
set_theme!(slide_theme())
month_label = Dates.format(tw_month, "U yyyy")
const tw_titles = Dict("reference" => "Reference hindcast\nair–ice C = 1.63 × 10⁻³, P* = 2 × 10⁴ N/m²",
                       "air–ice drag 1.4 × 10⁻³" => "Twin: air–ice C = 1.4 × 10⁻³\n(NEMO 3.6 / LIM2)",
                       "ice strength P* = 4 × 10⁴ N/m²" => "Twin: P* = 4 × 10⁴ N/m²\n(ice twice as strong)")
const tw_rows = (("η", "sea level η (cm, minus its domain mean)", (-40, 40), 8.0, Reverse(:RdBu)),
                 ("speed", "ice speed |ū| (cm/s), mean ice cover ≥ 15 %", (0, 15), 4.0, :viridis))
tw_labels = first.(tw_runs)

function tw_panel!(fig, r, c, title, field, colorrange, colormap)
    ax = Axis(fig[r, c]; aspect = DataAspect(), title, titlesize = 22)
    hidedecorations!(ax); hidespines!(ax)
    heatmap!(ax, Float64.(ref.land); colormap = [:white, :grey80], colorrange = (0, 1))
    return heatmap!(ax, field; colormap, colorrange, nan_color = :transparent)
end

# 1. The fields themselves: each run's monthly mean, one colour scale per row
fig = Figure(size = (1900, 1200))
for (r, (key, what, range_ref, _, cmap)) in enumerate(tw_rows)
    local hm
    for (c, label) in enumerate(tw_labels)
        hm = tw_panel!(fig, r, c, r == 1 ? tw_titles[label] : "", getproperty(tw[label], Symbol(key)), range_ref, cmap)
    end
    Colorbar(fig[r, 4], hm; label = what, height = Relative(0.8))
end
Label(fig[0, 1:3], "Monthly means, $month_label (day 92–122 of each run, all started from GLORYS12 on 1 Sep 2004; 7.5 km, 50 levels)";
      fontsize = 22)
colgap!(fig.layout, 12); rowgap!(fig.layout, 8)
save_slide("twin_fields_$(Dates.format(tw_month, "yyyy-mm"))", fig)

# 2. The differences: twin minus reference, the same month, cell by cell
fig = Figure(size = (1900, 1150))
for (r, (key, what, range_ref, range_diff, cmap_ref)) in enumerate(tw_rows)
    hm_ref = tw_panel!(fig, r, 1, r == 1 ? tw_titles["reference"] : "", getproperty(ref, Symbol(key)), range_ref, cmap_ref)
    Colorbar(fig[r, 2], hm_ref; label = what, height = Relative(0.8))
    local hm_diff
    for (k, label) in enumerate(tw_labels[2:3])
        diff = getproperty(tw[label], Symbol(key)) .- getproperty(ref, Symbol(key))
        hm_diff = tw_panel!(fig, r, 2 + k, r == 1 ? replace(tw_titles[label], "\n" => "\n") * "\nminus reference" : "",
                            diff, (-range_diff, range_diff), Reverse(:RdBu))
    end
    Colorbar(fig[r, 5], hm_diff; label = "twin − reference ($(key == "η" ? "cm" : "cm/s"))", height = Relative(0.8))
end
Label(fig[0, 1:4], "Monthly means, $month_label; the twins differ from the reference in one setting only"; fontsize = 22)
colgap!(fig.layout, 12); rowgap!(fig.layout, 8)
name = "twin_maps_$(Dates.format(tw_month, "yyyy-mm"))"
save_slide(name, fig)

io = IOBuffer()
println(io, "# $name\n\nMonthly means of daily output, on the model grid (7.5 km). Ice speed where the mean ice cover ≥ 15 %.\n")
println(io, "| Run | days | mean ice speed (cm/s) | η range (cm, rel. to domain mean) |\n|---|---|---|---|")
for (label, _) in tw_runs
    d = tw[label]; s = filter(isfinite, d.speed); e = filter(isfinite, d.η)
    println(io, @sprintf("| %s | %d | %.2f | %.0f to %.0f |", label, d.ndays, sum(s) / length(s), minimum(e), maximum(e)))
end
write(joinpath(slides_figs, "$name.md"), String(take!(io)))
@info "Wrote $(joinpath(slides_figs, "$name.md"))"
