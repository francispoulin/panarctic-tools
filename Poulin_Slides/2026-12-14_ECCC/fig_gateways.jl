# Gateway transports against Tsubouchi et al. (2018), Sep 2005 – Aug 2006 (slides 7–11).
#
#   gateways_annual        annual (day-weighted block) means of volume, heat and freshwater at Davis, Fram, the BSO,
#                          Bering and their sum: every hindcast, GLORYS, Tsubouchi et al.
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
gw_series = Any[(label = r.label * (r.name == gw_reference ? " (reference)" : ""), color = spacing_color(r.spacing),
              values = q -> gw_annual(gw_data[r.name], q, :model)) for r in gw_runs]
push!(gw_series, (label = "GLORYS12", color = glorys_c, values = q -> gw_annual(gw_glorys, q, :glorys)))
push!(gw_series, (label = "Tsubouchi et al. (2018)", color = tsub_c, values = q -> gw_annual(gw_glorys, q, :tsubouchi)))

fig = Figure(size = slide_size)
n = length(gw_series)
width = 0.8 / n
for (c, quantity) in enumerate(("volume", "heat", "freshwater"))
    ax = Axis(fig[1, c]; title = quantity_titles[quantity] * " ($(gw_units[quantity]))",
              xticks = (1:length(gw_names), gw_names), xticklabelrotation = 0)
    hlines!(ax, [0]; color = ink, linewidth = 1)
    for (k, s) in enumerate(gw_series)
        v = s.values(quantity)
        x = (1:length(gw_names)) .+ (k - (n + 1) / 2) * width
        barplot!(ax, x, [v[g] for g in gw_names]; width, color = s.color, label = s.label)
    end
    c == 1 && (ax.ylabel = "into the Arctic")
end
Legend(fig[2, 1:3], fig.content[1]; orientation = :horizontal, nbanks = 2, tellheight = true)
Label(fig[0, 1:3], "Gateway transports, Sep 2005 – Aug 2006 (Tsubouchi et al.'s year)"; fontsize = 28, font = :bold)
save_slide("gateways_annual", fig)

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

for g in gw_gateways
    fig = Figure(size = slide_size)
    for (c, quantity) in enumerate(("volume", "heat"))
        ref = gw_glorys[quantity][g]
        labels = [first(b, 3) == "200" ? Dates.format(Date(b, dateformat"yyyy-mm"), "u") : b for b in ref.blocks]
        x = 1:length(labels)
        ax = Axis(fig[1, c]; title = "$g: " * lowercase(quantity_titles[quantity]) * " ($(gw_units[quantity]))",
                  xticks = (x, labels), xlabel = "30-day block, Sep 2005 – Aug 2006",
                  ylabel = c == 1 ? "transport into the Arctic" : "")
        hlines!(ax, [0]; color = ink, linewidth = 1)
        for r in gw_runs
            b = gw_data[r.name][quantity][g]
            v = copy(b.model); v[b.days .== 0] .= NaN
            main = r.name == gw_reference
            lines!(ax, x[1:length(v)], v; color = spacing_color(r.spacing), linewidth = main ? 4 : 2,
                   linestyle = r.levels == 50 ? :dash : :solid, label = r.label)
        end
        lines!(ax, x, ref.glorys; color = glorys_c, linewidth = 3, linestyle = :dot, label = "GLORYS12")
        # Tsubouchi et al.: a curve like the others, with the reading uncertainty as a band around it
        tlabel = "Tsubouchi et al. (2018), band: ±0.2 Sv, ±5 TW (read off their figures)"
        band!(ax, x, ref.tsubouchi .- gw_error[quantity], ref.tsubouchi .+ gw_error[quantity];
              color = (tsub_c, 0.15), label = tlabel)
        lines!(ax, x, ref.tsubouchi; color = tsub_c, linewidth = 3, label = tlabel)
        scatter!(ax, x, ref.tsubouchi; color = tsub_c, markersize = 13, label = tlabel)
    end
    Legend(fig[2, 1:2], fig.content[1]; orientation = :horizontal, nbanks = 2, merge = true)
    save_slide("gateway_blocks_$(lowercase(g))", fig)
end
