# How many EVP substeps the sea ice needs (slide on the sea-ice model, or an extra slide).
#
#   evp_convergence   RMS difference of the ice velocity from the 1200-substep run, as a percentage of the mean ice
#                     speed, against the number of substeps, one line per region. NEMO SI3's reference value
#                     (nn_nevp = 100, adaptive EVP) and ours (150) marked.
#
# The numbers are typed in from the EVP convergence test of 27 Nov 2026 (patch 128; report
# panarctic-098/output/evp_dec2005_n1200/evp_convergence.md): four 2-day runs from GLORYS on 1 Dec 2005, 15 km, nz100,
# differing only in [sea_ice] evp_substeps; day-2 means over cells with concentration > 15 %. The report rounds to
# 0.1 %, so its "0.0 %" is drawn as < 0.05 % (open markers on the bottom line).

include(joinpath(@__DIR__, "common.jl"))

set_theme!(slide_theme())

const evp_substeps = [150, 300, 600]
const evp_floor    = 0.05   # % : below the report's rounding
const evp_regions  = [  # name, RMS Δu / mean speed (%) at 150, 300, 600, colour, marker, line width
    ("Canadian Archipelago", [7.1, 1.2, 0.1], "#D55E00", :rect,      5),
    ("Beaufort Gyre",        [1.4, 0.4, 0.1], "#0072B2", :diamond,   3),
    ("Whole domain",         [1.0, 0.2, 0.0], ink,       :circle,    3),
    ("Central Arctic",       [0.4, 0.1, 0.0], "#009E73", :utriangle, 3),
    ("Greenland Sea",        [0.1, 0.0, 0.0], "#E69F00", :dtriangle, 3),
]

fig = Figure(size = slide_size)
ax = Axis(fig[1, 1]; xscale = log10, yscale = log10,
          xticks = ([100, 150, 300, 600, 1200], ["100", "150", "300", "600", "1200\n(reference)"]),
          yticks = ([0.05, 0.1, 0.3, 1, 3, 10], ["< 0.05", "0.1", "0.3", "1", "3", "10"]),
          xlabel = "EVP substeps per ice time step",
          ylabel = "RMS error of ice velocity (% of mean speed)",
          title = "Ice velocity converges with substeps, slowest in the Archipelago")
xlims!(ax, 50, 1400)
ylims!(ax, 0.035, 12)

lines!(ax, [100, 100], [0.035, 0.075]; color = glorys_c, linestyle = :dash, linewidth = 2)   # short: clear of the labels
text!(ax, 103, 0.038; text = "NEMO SI3\nreference", color = glorys_c, align = (:left, :bottom), fontsize = 20)
vlines!(ax, [150]; color = ink, linestyle = :dot, linewidth = 2)
text!(ax, 155, 0.038; text = "our\nhindcasts", color = ink, align = (:left, :bottom), fontsize = 20)
hlines!(ax, [1]; color = (:black, 0.25), linewidth = 1.5)

# Each line labelled at its left end (no legend to match colours against), each region with its own marker
for (name, values, color, marker, width) in evp_regions
    below = values .< evp_floor
    shown = max.(values, evp_floor)
    lines!(ax, evp_substeps, shown; color, linewidth = width)
    scatter!(ax, evp_substeps[.!below], shown[.!below]; color, marker, markersize = 16 + 2width)
    any(below) && scatter!(ax, evp_substeps[below], shown[below]; color = :white, strokecolor = color, marker,
                           strokewidth = 3, markersize = 16 + 2width)
end
# Labels left of the 150 points, nudged apart where the values are close (Whole domain 1.0, Beaufort 1.4)
for (name, values, color, marker, width) in evp_regions
    y = name == "Beaufort Gyre" ? 1.55 : name == "Whole domain" ? 0.9 : values[1]
    text!(ax, 142, y; text = name, color, align = (:right, :center), fontsize = 21,
          font = width > 3 ? :bold : :regular)
end

Label(fig[2, 1], "2-day runs from GLORYS on 1 Dec 2005, 15 km; difference from 1200 substeps over ice-covered cells " *
                 "(concentration > 15 %), adaptive EVP (ClimaSeaIce)"; fontsize = 18, color = glorys_c)

save_slide("evp_convergence", fig)
