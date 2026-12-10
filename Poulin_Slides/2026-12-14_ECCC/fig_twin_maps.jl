# The two twins of 10 Dec (patch 251) against the reference hindcast (250), as maps on the model's own grid (the same
# grid in all three runs, so no regridding): sea level η and ice speed, a monthly mean.
#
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
fig = Figure(size = (1900, 1150))
month_label = Dates.format(tw_month, "U yyyy")
rows = (("η", "sea level (cm, relative to the domain mean)", (-40, 40), 8.0, :RdBu),
        ("speed", "ice speed (cm/s)", (0, 15), 4.0, :viridis))
for (r, (key, what, range_ref, range_diff, cmap_ref)) in enumerate(rows)
    function panel(c, title, field, colorrange, colormap)
        ax = Axis(fig[r, c]; aspect = DataAspect(), title, titlesize = 24)
        hidedecorations!(ax); hidespines!(ax)
        heatmap!(ax, Float64.(ref.land); colormap = [:white, :grey80], colorrange = (0, 1))
        return heatmap!(ax, field; colormap, colorrange, nan_color = :transparent)
    end
    hm_ref = panel(1, r == 1 ? "Reference, $month_label" : "", getproperty(ref, Symbol(key)), range_ref,
                   key == "η" ? Reverse(:RdBu) : :viridis)
    Colorbar(fig[r, 2], hm_ref; label = what, height = Relative(0.8))
    local hm_diff
    for (k, label) in enumerate(("air–ice drag 1.4 × 10⁻³", "ice strength P* = 4 × 10⁴ N/m²"))
        diff = getproperty(tw[label], Symbol(key)) .- getproperty(ref, Symbol(key))
        hm_diff = panel(2 + k, r == 1 ? "$label\nminus reference" : "", diff, (-range_diff, range_diff), Reverse(:RdBu))
    end
    Colorbar(fig[r, 5], hm_diff; label = "difference ($(key == "η" ? "cm" : "cm/s"))", height = Relative(0.8))
end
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
