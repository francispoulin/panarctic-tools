# Slide 7, sea ice vs observations: three regions, one story each (Kara Sea right, Nordic Seas too much, Amerasian
# Basin too thin), monthly means over the reference hindcast (Sep 2004 – Aug 2006).
#
#   sea_ice_regions   top row: extent (concentration > threshold), the model on the satellite's own columns against
#                     the NOAA/NSIDC CDR (same pole hole and coasts left out of both); bottom row: volume, the model
#                     against GLORYS12 (the CDR has no thickness). Each column titled with its region and verdict; the
#                     mean ratio model / reference written in each panel.
#   sea_ice_regions.md  the monthly numbers behind it, for the speaker notes
#
# Reads the run's sea_ice_pan.jld2 and sea_ice_cdr_pan.jld2 (analysis/sea_ice_diagnostics.jl) and GLORYS's daily PAN
# sea ice (analysis/validation_diagnostics.jl GLORYS: <validation_dir>/GLORYS/sea_ice/pan/). No model output is read.

include(joinpath(@__DIR__, "common.jl"))
using JLD2

# The run: the talk's reference hindcast (250) by default; another with sea_ice_run_dir = "/path/to/run" before the include
const si_run_dir    = isdefined(Main, :sea_ice_run_dir) ? Main.sea_ice_run_dir :
                      "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-098/output/hindcast_2004_2006_7p5km_nz50_albedo_ib_cd1e-3"
const si_glorys_dir = "/mnt/autofs/bow.math/scratch/fpoulin/ocean_data/validation/GLORYS/sea_ice/pan"
const si_regions    = [("KARA", "Kara Sea", "extent right"), ("NRDS", "Nordic Seas", "too much ice"),
                       ("AMBA", "Amerasian Basin", "thinning")]

# All entries of a JLD2 file, groups flattened ("regions/codes" → regions_codes), as in plotting/runs.jl
function si_read(path)
    isfile(path) || error("Not found: $path")
    entries = Pair{Symbol, Any}[]
    jldopen(path) do file
        function walk(group, prefix)
            for key in keys(group)
                value = group[key]
                name = isempty(prefix) ? key : "$(prefix)_$key"
                value isa JLD2.Group ? walk(value, name) : push!(entries, Symbol(name) => value)
            end
        end
        walk(file, "")
    end
    return (; entries...)
end

function si_index(codes, code)
    i = findfirst(==(code), codes)
    isnothing(i) && error("Region $code not in $(codes)")
    return i
end
# A file's region codes; files without their own (the CDR comparison) share the run's order
si_codes(d, fallback) = hasproperty(d, :regions_codes) ? d.regions_codes : fallback

# Monthly means of a series given at `times` (DateTime): months (first days) and means; NaN where no finite value
function si_monthly(times, values)
    months = Date.(year.(times), month.(times))
    keys_sorted = sort(unique(months))
    means = map(keys_sorted) do m
        v = filter(isfinite, values[months .== m])
        isempty(v) ? NaN : sum(v) / length(v)
    end
    return keys_sorted, means
end

# The run: daily (or average_hours) means, drawn at the middle of each window
run_data = si_read(joinpath(si_run_dir, "sea_ice_pan.jld2"))
cdr_data = si_read(joinpath(si_run_dir, "sea_ice_cdr_pan.jld2"))
run_times = DateTime.(run_data.dates) .+ Millisecond(round(Int, run_data.average_hours * 3600_000 / 2))
cdr_times = DateTime.(cdr_data.dates) .+ Hour(12)

# GLORYS: one file per day, its regions in regions.jld2 (same codes, its own masks)
glorys_regions = si_read(joinpath(si_glorys_dir, "regions.jld2"))
glorys_files = sort(filter(f -> endswith(f, ".jld2") && f != "regions.jld2", readdir(si_glorys_dir)))
first_day, last_day = minimum(run_times), maximum(run_times)
glorys_days = [si_read(joinpath(si_glorys_dir, f)) for f in glorys_files]
glorys_days = filter(p -> first_day - Day(1) ≤ DateTime(only(p.dates)) ≤ last_day + Day(1), glorys_days)
isempty(glorys_days) && error("No GLORYS sea ice in $si_glorys_dir for $(Date(first_day)) to $(Date(last_day))")
glorys_times  = [DateTime(only(p.dates)) + Hour(12) for p in glorys_days]
glorys_volume = stack(p.volume[:, 1] for p in glorys_days)   # (region, day)

set_theme!(slide_theme())
const si_model_colour, si_ref_colour, si_cdr_colour = "#D55E00", "#0072B2", "#404040"   # Okabe–Ito vermilion, blue; grey

fig = Figure(size = (1700, 1000), figure_padding = (10, 40, 10, 10))
months_axis(ms) = [12 * (year(m) - year(first_day)) + month(m) - month(first_day) for m in ms]
tick_months = [Date(2004, 9), Date(2005, 3), Date(2005, 9), Date(2006, 3), Date(2006, 9)]
tick_labels = ["Sep\n2004", "Mar\n2005", "Sep\n2005", "Mar\n2006", "Sep\n2006"]
ratio_text(r) = isfinite(r) ? @sprintf("extent, model / satellite  %.2f", r) : "extent"
mean_finite(x) = (v = filter(isfinite, x); isempty(v) ? NaN : sum(v) / length(v))

io = IOBuffer()
println(io, "# Sea ice, three regions (slide 7)\n\nRun: $(basename(si_run_dir)). Monthly means. Extent: model on the CDR's columns / ",
        "NOAA/NSIDC CDR (10⁶ km²). Volume: model / GLORYS12 (10³ km³).\n")

for (c, (code, name, verdict)) in enumerate(si_regions)
    r_run = si_index(run_data.regions_codes, code)
    r_cdr = si_index(si_codes(cdr_data, run_data.regions_codes), code)
    r_gl  = si_index(si_codes(glorys_regions, run_data.regions_codes), code)
    Label(fig[1, c], "$name: $verdict"; font = :bold, fontsize = 28, tellwidth = false)

    # Extent: model on the CDR's columns vs the CDR
    m_months, m_ext = si_monthly(cdr_times, cdr_data.model_extent[r_cdr, :] ./ 1e12)
    o_months, o_ext = si_monthly(cdr_times, cdr_data.observed_extent[r_cdr, :] ./ 1e12)
    ax1 = Axis(fig[2, c]; ylabel = c == 1 ? "extent (10⁶ km²)" : "", xticks = (months_axis(tick_months), tick_labels),
               title = ratio_text(mean_finite(m_ext) / mean_finite(o_ext)), titlealign = :left, titlesize = 22,
               titlefont = :regular)
    h_cdr = scatterlines!(ax1, months_axis(o_months), o_ext; color = si_cdr_colour, marker = :rect, markersize = 11,
                  linestyle = :dash, linewidth = 2.5, label = "satellite (NOAA/NSIDC CDR)")
    h_model = scatterlines!(ax1, months_axis(m_months), m_ext; color = si_model_colour, marker = :circle, markersize = 11,
                  linewidth = 3, label = "model")
    ylims!(ax1, 0, nothing)

    # Volume: model vs GLORYS
    mv_months, m_vol = si_monthly(run_times, run_data.volume[r_run, :] ./ 1e12)
    gv_months, g_vol = si_monthly(glorys_times, glorys_volume[r_gl, :] ./ 1e12)
    ax2 = Axis(fig[3, c]; ylabel = c == 1 ? "volume (10³ km³)" : "", xticks = (months_axis(tick_months), tick_labels),
               title = @sprintf("volume, model / GLORYS  %.2f", mean_finite(m_vol) / mean_finite(g_vol)),
               titlealign = :left, titlesize = 22, titlefont = :regular)
    h_glorys = scatterlines!(ax2, months_axis(gv_months), g_vol; color = si_ref_colour, marker = :utriangle, markersize = 12,
                  linestyle = :dash, linewidth = 2.5, label = "GLORYS12")
    scatterlines!(ax2, months_axis(mv_months), m_vol; color = si_model_colour, marker = :circle, markersize = 11,
                  linewidth = 3, label = "model")
    ylims!(ax2, 0, nothing)
    linkxaxes!(ax1, ax2)

    println(io, "## $name ($code): $verdict\n\n| Month | Extent model / CDR | Volume model / GLORYS |\n|---|---|---|")
    for (k, m) in enumerate(m_months)
        ov = (i = findfirst(==(m), o_months); isnothing(i) ? NaN : o_ext[i])
        mv = (i = findfirst(==(m), mv_months); isnothing(i) ? NaN : m_vol[i])
        gv = (i = findfirst(==(m), gv_months); isnothing(i) ? NaN : g_vol[i])
        println(io, @sprintf("| %s | %.2f / %.2f | %.2f / %.2f |", Dates.format(m, "yyyy-mm"), m_ext[k], ov, mv, gv))
    end
    println(io, @sprintf("\nMeans: extent ratio %.2f, volume ratio %.2f\n", mean_finite(m_ext) / mean_finite(o_ext),
                         mean_finite(m_vol) / mean_finite(g_vol)))
    c == 1 && (global si_handles = (h_model, h_cdr, h_glorys))
end

# One legend for both rows: model, satellite, GLORYS
Legend(fig[4, 1:3], collect(si_handles),
       ["model", "satellite (NOAA/NSIDC CDR), extent", "GLORYS12 reanalysis, volume"];
       orientation = :horizontal, framevisible = false, labelsize = 22)
rowgap!(fig.layout, 10)
save_slide("sea_ice_regions", fig)
write(joinpath(slides_figs, "sea_ice_regions.md"), String(take!(io)))
@info "Wrote $(joinpath(slides_figs, "sea_ice_regions.md"))"
