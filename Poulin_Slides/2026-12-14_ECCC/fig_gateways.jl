# Gateway transports against Tsubouchi et al. (2018), Sep 2005 – Aug 2006 (slides 7–11).
#
#   gateways_annual        annual (day-weighted block) means of volume, heat and freshwater at Davis, Fram, the BSO,
#                          Bering and their sum: every hindcast, GLORYS, Tsubouchi et al.
#   gateway_quad           slide 10: Bering and BSO (inflows) above Davis and Fram (outflows), volume by block
#   gateway_split           Davis and Fram volume by 30-day block side by side, one y scale
#   gateway_blocks_<name>  volume and heat by 30-day block at one gateway: the reference run (bold), the other
#                          hindcasts, GLORYS and Tsubouchi et al. (a curve with a ±0.2 Sv / ±5 TW band: reading
#                          their figures)
#
# Reads each run's tsubouchi_comparison.md (analysis/tsubouchi_comparison.jl) and GLORYS from runs.toml's
# glorys_report.

include(joinpath(@__DIR__, "common.jl"))

set_theme!(slide_theme())

gw_runs = filter(r -> r.kind == "hindcast" && isfile(joinpath(r.folder, "tsubouchi_comparison.md")), find_runs())
isempty(gw_runs) && error("No hindcast with a tsubouchi_comparison.md")
sort!(gw_runs, by = r -> (-r.spacing, -r.levels))
gw_reference = slides_setup["reference_run"]

gw_data   = Dict(r.name => tsubouchi_blocks(joinpath(r.folder, "tsubouchi_comparison.md")) for r in gw_runs)
gw_glorys = tsubouchi_blocks(slides_setup["paths"]["glorys_report"])

const gw_gateways = ["Davis", "Fram", "BSO", "Bering"]
const gw_units    = Dict("volume" => "Sv", "heat" => "TW", "freshwater" => "mSv")
const gw_error    = Dict("volume" => 0.2, "heat" => 5.0, "freshwater" => 5.0)

# Annual means; the sum of the four gateways for "Sum"
function gw_annual(blocks, quantity, field)
    per = Dict(g => block_mean(getfield(blocks[quantity][g], field), blocks[quantity][g].days) for g in gw_gateways)
    per["Sum"] = sum(per[g] for g in gw_gateways)
    return per
end

#####
##### Annual means
#####

gw_names  = [gw_gateways; "Sum"]
# Observations first, then the runs (coarsest first), then GLORYS
gw_series = Any[(label = "Tsubouchi et al. (2018)", color = tsub_c, values = q -> gw_annual(gw_glorys, q, :tsubouchi))]
for r in gw_runs
    push!(gw_series, (label = r.label * (r.name == gw_reference ? " (reference)" : ""), color = run_color(r, gw_runs),
                      values = q -> gw_annual(gw_data[r.name], q, :model)))
end
push!(gw_series, (label = "GLORYS12", color = glorys_c, values = q -> gw_annual(gw_glorys, q, :glorys)))

# Grouped bars, one panel per quantity; the Sum bars carry their values
function gw_annual_figure(name, quantities, title)
    fig = Figure(size = slide_size)
    n = length(gw_series)
    width = 0.8 / n
    for (c, quantity) in enumerate(quantities)
        ax = Axis(fig[1, c]; title = quantity_titles[quantity] * " ($(gw_units[quantity]))",
                  xticks = (1:length(gw_names), gw_names), ylabel = c == 1 ? "transport into the Arctic" : "",
                  yautolimitmargin = (0.12, 0.15))            # room for the numbers on the Sum bars
        hlines!(ax, [0]; color = ink, linewidth = 1)
        for (k, s) in enumerate(gw_series)
            v = s.values(quantity)
            x = (1:length(gw_names)) .+ (k - (n + 1) / 2) * width
            y = [v[g] for g in gw_names]
            barplot!(ax, x, y; width, color = s.color, label = s.label)
            ys = last(y)                                   # Sum
            isnan(ys) && continue
            digits = quantity == "volume" ? 2 : 0
            # written upwards from the bar's end, so that neighbouring numbers do not overlap
            text!(ax, last(x), ys; text = digits == 2 ? @sprintf("%.2f", ys) : @sprintf("%.0f", ys),
                  rotation = π / 2, align = (ys ≥ 0 ? :left : :right, :center), offset = (0, ys ≥ 0 ? 6 : -6),
                  fontsize = 18, color = :black)
        end
    end
    Legend(fig[2, 1:length(quantities)], fig.content[1]; orientation = :horizontal, nbanks = 2, tellheight = true)
    # No title in the figure: the slide has its own (the title argument is kept for the .md and for reference)
    save_slide(name, fig)
end

gw_annual_figure("gateways_annual", ("volume", "heat"), "Gateway transports, Sep 2005 – Aug 2006 (Tsubouchi et al.'s year)")
gw_annual_figure("gateways_annual_freshwater", ("freshwater",), "Freshwater transport, Sep 2005 – Aug 2006 (relative to Tsubouchi et al.'s salinity)")

# The same numbers as a table, for the speaker notes
open(joinpath(slides_figs, "gateways_annual.md"), "w") do io
    println(io, "# Annual means over Tsubouchi et al.'s blocks (day-weighted), Sep 2005 – Aug 2006\n")
    for quantity in ("volume", "heat", "freshwater")
        println(io, "**", quantity_titles[quantity], " (", gw_units[quantity], ")**\n")
        println(io, "| | ", join([s.label for s in gw_series], " | "), " |")
        println(io, "|", repeat("---|", length(gw_series) + 1))
        vals = [s.values(quantity) for s in gw_series]
        for g in gw_names
            digits = quantity == "volume" ? 2 : 0
            println(io, "| $g | ", join([isnan(v[g]) ? "–" : (digits == 2 ? @sprintf("%.2f", v[g]) : @sprintf("%.0f", v[g]))
                                         for v in vals], " | "), " |")
        end
        println(io)
    end
end

#####
##### By block, one gateway per figure
#####

# One panel: one gateway, one quantity, by block: the runs, GLORYS and Tsubouchi et al.
function gw_block_panel!(ax, g, quantity)
    ref = gw_glorys[quantity][g]
    x = 1:length(ref.blocks)
    hlines!(ax, [0]; color = ink, linewidth = 1)
    for r in gw_runs
        b = gw_data[r.name][quantity][g]
        v = copy(b.model); v[b.days .== 0] .= NaN
        main = r.name == gw_reference
        scatterlines!(ax, x[1:length(v)], v; color = run_color(r, gw_runs), linewidth = main ? 4 : 2,
                      linestyle = r.levels == 50 ? :dash : :solid, label = r.label,
                      marker = spacing_marker(r.spacing), markersize = main ? 16 : 12)
    end
    lines!(ax, x, ref.glorys; color = glorys_c, linewidth = 3, linestyle = :dot, label = "GLORYS12")
    # Tsubouchi et al.: a curve like the others, with the reading uncertainty as a band around it
    tlabel = "Tsubouchi et al. (2018) ± reading uncertainty"   # band: ±0.2 Sv, ±5 TW, read off their figures
    band!(ax, x, ref.tsubouchi .- gw_error[quantity], ref.tsubouchi .+ gw_error[quantity];
          color = (tsub_c, 0.15), label = tlabel)
    lines!(ax, x, ref.tsubouchi; color = tsub_c, linewidth = 3, label = tlabel)
    scatter!(ax, x, ref.tsubouchi; color = tsub_c, marker = :hexagon, markersize = 15, label = tlabel)
    return ax
end
gw_block_labels(g, quantity) = [first(b, 3) == "200" ? Dates.format(Date(b, dateformat"yyyy-mm"), "u") : b
                                for b in gw_glorys[quantity][g].blocks]

for g in gw_gateways
    fig = Figure(size = slide_size)
    for (c, quantity) in enumerate(("volume", "heat"))
        labels = gw_block_labels(g, quantity)
        ax = Axis(fig[1, c]; title = "$g: " * lowercase(quantity_titles[quantity]) * " ($(gw_units[quantity]))",
                  xticks = (1:length(labels), labels), xlabel = "30-day block, Sep 2005 – Aug 2006",
                  ylabel = c == 1 ? "transport into the Arctic" : "")
        gw_block_panel!(ax, g, quantity)
    end
    Legend(fig[2, 1:2], fig.content[1]; orientation = :horizontal, nbanks = 2, merge = true)
    save_slide("gateway_blocks_$(lowercase(g))", fig)
end

# Slide 10: the split, Davis and Fram volume by block side by side, one y scale
fig = Figure(size = slide_size)
gw_split_axes = map(enumerate(("Davis", "Fram"))) do (c, g)
    labels = gw_block_labels(g, "volume")
    ax = Axis(fig[1, c]; title = "$g Strait: volume (Sv)", titlesize = 30, titlefont = :bold,
              xticks = (1:length(labels), labels), ylabel = c == 1 ? "transport into the Arctic (Sv)" : "")
    gw_block_panel!(ax, g, "volume")
end
linkyaxes!(gw_split_axes...)
Legend(fig[2, 1:2], fig.content[1]; orientation = :horizontal, nbanks = 2, merge = true)
save_slide("gateway_split", fig)

# Slide 10, 2 × 2: the inflows (Bering, BSO) on top, the outflows (Davis, Fram) below, volume by block. Each row has
# its own y scale (the inflows and outflows differ in size); the two outflows share theirs.
fig = Figure(size = (1600, 1000))
gw_quad = Dict{String, Any}()
for (row, pair, heading) in ((1, ("Bering", "BSO"), "Inflows"), (2, ("Davis", "Fram"), "Outflows"))
    for (c, g) in enumerate(pair)
        labels = gw_block_labels(g, "volume")
        name = g == "BSO" ? "Barents Sea Opening" : "$g Strait"
        ax = Axis(fig[row, c]; title = name, titlesize = 26, titlefont = :bold, titlealign = :left,
                  xticks = (1:length(labels), labels), xticklabelsize = 18,
                  ylabel = c == 1 ? "$heading (Sv)" : "")
        gw_block_panel!(ax, g, "volume")
        gw_quad[g] = ax
    end
end
linkyaxes!(gw_quad["Davis"], gw_quad["Fram"])
hidexdecorations!(gw_quad["Bering"]; ticks = false, grid = false); hidexdecorations!(gw_quad["BSO"]; ticks = false, grid = false)
Legend(fig[3, 1:2], gw_quad["Bering"]; orientation = :horizontal, nbanks = 2, merge = true, labelsize = 19)
rowgap!(fig.layout, 12)
save_slide("gateway_quad", fig)
