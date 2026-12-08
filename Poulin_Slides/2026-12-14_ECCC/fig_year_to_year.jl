# What a year of spin-up changes, and what resolution changes (slides 12, 16, 19).
#
#   transports_year1_year2  Sep–Oct mean volume transport at Davis, Fram, the BSO and Bering: year 1 (Sep–Oct 2004,
#                           the first two months from GLORYS) against year 2 (Sep–Oct 2005), every hindcast; GLORYS
#                           where the report has it; Tsubouchi et al.'s Sep and Oct 2005 blocks
#   eke_resolution          deep-basin EKE (0–200 m, 50–200 m) and MKE against grid spacing: hindcasts in year 1
#                           and year 2, and the Sep–Oct 2005 twins started from GLORYS
#   eke_resolution_change   the same as percent change from each series' coarsest run, with Wang et al.'s (2020)
#                           change from 4 to 1 km (EKE +40 %, TKE +15 %) for comparison
#
# Reads tsubouchi_comparison.md and eddy_energy_2004-09-01_2004-10-31.md / eddy_energy_2005-09-01_2005-10-31.md in
# each run folder (analysis/eddy_energy.jl --from … --to …). Missing reports: that run is left out (warning).

include(joinpath(@__DIR__, "common.jl"))

set_theme!(slide_theme())

yy_runs = find_runs()
yy_hindcasts = sort(filter(r -> r.kind == "hindcast", yy_runs), by = r -> (-r.spacing, -r.levels))
yy_twins     = sort(filter(r -> r.kind == "twin", yy_runs), by = r -> -r.spacing)
yy_glorys    = slides_setup["paths"]["glorys_report"]

const yy_gateways = ["Davis", "Fram", "BSO", "Bering"]
const yy_years    = (year1 = (Date(2004, 9), Date(2004, 10)), year2 = (Date(2005, 9), Date(2005, 10)))
const yy_c1 = "#56B4E9"   # year 1
const yy_c2 = "#0072B2"   # year 2
const yy_ct = "#E69F00"   # twins from GLORYS

# Sep–Oct mean of a monthly series (NaN if either month is missing)
function yy_sep_oct(months, values, which)
    i = [findfirst(==(m), months) for m in which]
    any(isnothing, i) && return NaN
    return sum(values[j] for j in i) / 2
end

#####
##### Transports
#####

yy_monthly = Dict{String, Any}()
for r in yy_hindcasts
    file = joinpath(r.folder, "tsubouchi_comparison.md")
    isfile(file) ? (yy_monthly[r.name] = tsubouchi_months(file)) : @warn "No tsubouchi_comparison.md in $(r.folder)"
end
yy_tr_runs = filter(r -> haskey(yy_monthly, r.name), yy_hindcasts)
yy_ref_months = tsubouchi_months(yy_glorys)
yy_ref_blocks = tsubouchi_blocks(yy_glorys)

if !isempty(yy_tr_runs)
    fig = Figure(size = slide_size)
    nr = length(yy_tr_runs)
    rows = Vector{String}[]
    for (k, g) in enumerate(yy_gateways)
        ax = Axis(fig[(k - 1) ÷ 2 + 1, (k - 1) % 2 + 1]; title = "$g: volume (Sv), Sep–Oct mean",
                  xticks = (1:nr, [r.label for r in yy_tr_runs]), xticklabelsize = 17,
                  ylabel = isodd(k) ? "into the Arctic" : "")
        hlines!(ax, [0]; color = ink, linewidth = 1)
        for (i, r) in enumerate(yy_tr_runs)
            s = yy_monthly[r.name]["volume"][g]
            v1 = yy_sep_oct(s.months, s.model, yy_years.year1)
            v2 = yy_sep_oct(s.months, s.model, yy_years.year2)
            barplot!(ax, [i - 0.18, i + 0.18], [v1, v2]; width = 0.34, color = [yy_c1, yy_c2])
            g1 = yy_sep_oct(s.months, s.glorys, yy_years.year1)
            g2 = yy_sep_oct(s.months, s.glorys, yy_years.year2)
            scatter!(ax, [i - 0.18, i + 0.18], [g1, g2]; color = glorys_c, marker = :diamond, markersize = 18,
                     strokecolor = :white, strokewidth = 1)
            push!(rows, [g, r.label, @sprintf("%.2f", v1), @sprintf("%.2f", v2), isnan(g1) ? "–" : @sprintf("%.2f", g1),
                         isnan(g2) ? "–" : @sprintf("%.2f", g2)])
        end
        # Tsubouchi et al., mean of their first two blocks (5 Sep – 4 Nov 2005), on year 2
        tb = yy_ref_blocks["volume"][g]
        t2 = (tb.tsubouchi[1] + tb.tsubouchi[2]) / 2
        hlines!(ax, [t2]; color = tsub_c, linestyle = :dash, linewidth = 2)
    end
    elements = [PolyElement(color = yy_c1), PolyElement(color = yy_c2),
                MarkerElement(color = glorys_c, marker = :diamond, markersize = 18),
                LineElement(color = tsub_c, linestyle = :dash)]
    Legend(fig[3, 1:2], elements, ["year 1: Sep–Oct 2004 (months 1–2 from GLORYS)", "year 2: Sep–Oct 2005",
                                   "GLORYS12 (where available)", "Tsubouchi et al. (2018), 5 Sep – 4 Nov 2005"];
           orientation = :horizontal, nbanks = 2)
    save_slide("transports_year1_year2", fig)
    open(joinpath(slides_figs, "transports_year1_year2.md"), "w") do io
        println(io, "# Sep–Oct mean volume transport (Sv, into the Arctic)\n")
        println(io, "| Gateway | Run | 2004 model | 2005 model | 2004 GLORYS | 2005 GLORYS |\n|---|---|---|---|---|---|")
        foreach(r -> println(io, "| ", join(r, " | "), " |"), rows)
    end
end

#####
##### Eddy energy against grid spacing
#####

function yy_eke(r, from, to)
    file = joinpath(r.folder, "eddy_energy_$(from)_$(to).md")
    isfile(file) || (@warn "No $(basename(file)) in $(r.folder)"; return nothing)
    return eddy_energy_summary(file)
end

yy_sets = [(label = "hindcast, year 1 (Sep–Oct 2004)", color = yy_c1, marker = :circle, runs = yy_hindcasts, from = "2004-09-01", to = "2004-10-31"),
           (label = "hindcast, year 2 (Sep–Oct 2005)", color = yy_c2, marker = :rect, runs = yy_hindcasts, from = "2005-09-01", to = "2005-10-31"),
           (label = "twin from GLORYS (Sep–Oct 2005)", color = yy_ct, marker = :utriangle, runs = yy_twins,     from = "2005-09-01", to = "2005-10-31")]

yy_points = [(set = s, run = r, e = yy_eke(r, s.from, s.to)) for s in yy_sets for r in s.runs]
filter!(p -> !isnothing(p.e), yy_points)

if !isempty(yy_points)
    fig = Figure(size = slide_size)
    spacings = sort(unique([p.run.spacing for p in yy_points]); rev = true)
    for (c, (field, title)) in enumerate(((:EKE, "EKE, 0–200 m"), (:EKE_deep, "EKE, 50–200 m (halocline)"),
                                           (:MKE, "MKE, 0–200 m")))
        ax = Axis(fig[1, c]; title, xlabel = "grid spacing (km)", xreversed = true,
                  xticks = (spacings, spacing_text.(spacings)), ylabel = c == 1 ? "deep basin (m³ s⁻²)" : "")
        for s in yy_sets, nz in (100, 50)
            pts = sort(filter(p -> p.set === s && p.run.levels == nz, yy_points), by = p -> p.run.spacing)
            isempty(pts) && continue
            x = [p.run.spacing for p in pts]
            y = [getfield(p.e, field) for p in pts]
            scatterlines!(ax, x, y; color = s.color, marker = s.marker, markersize = 18,   # marker: the set; dash: 50 levels
                          linewidth = 3, linestyle = nz == 100 ? :solid : :dash)
        end
        ylims!(ax, low = 0)
    end
    elements = Any[[LineElement(color = s.color), MarkerElement(color = s.color, marker = s.marker, markersize = 18)]
                   for s in yy_sets]
    push!(elements, [LineElement(color = ink, linestyle = :solid, linewidth = 3)])
    push!(elements, [LineElement(color = ink, linestyle = :dash, linewidth = 3)])
    Legend(fig[2, 1:3], elements, [[s.label for s in yy_sets]; "100 levels"; "50 levels"];
           orientation = :horizontal, nbanks = 2)
    Label(fig[0, 1:3], "Kinetic energy in the deep Arctic basins (> 500 m), monthly means as Wang et al. (2020)";
          fontsize = 26, font = :bold)
    save_slide("eke_resolution", fig)
    open(joinpath(slides_figs, "eke_resolution.md"), "w") do io
        println(io, "# Deep-basin kinetic energy (m³/s²)\n")
        println(io, "| Set | Run | spacing (km) | MKE 0–200 | EKE 0–200 | TKE 0–200 | EKE 50–200 |\n|---|---|---|---|---|---|---|")
        for p in yy_points
            println(io, @sprintf("| %s | %s | %.1f | %.4f | %.4f | %.4f | %.4f |", p.set.label, p.run.label,
                                 p.e.spacing, p.e.MKE, p.e.EKE, p.e.TKE, p.e.EKE_deep))
        end
    end
end

#####
##### Percent change from the coarsest run of each series
#####

if !isempty(yy_points)
    fig = Figure(size = slide_size)
    spacings = sort(unique([p.run.spacing for p in yy_points]); rev = true)
    yy_wang = Dict(:EKE => 40.0, :EKE_deep => NaN, :TKE => 15.0)
    for (c, (field, title)) in enumerate(((:EKE, "EKE, 0–200 m"), (:EKE_deep, "EKE, 50–200 m (halocline)"),
                                           (:TKE, "TKE, 0–200 m")))
        ax = Axis(fig[1, c]; title, xlabel = "grid spacing (km)", xreversed = true,
                  xticks = (spacings, spacing_text.(spacings)), ylabel = c == 1 ? "change from the coarsest run (%)" : "")
        hlines!(ax, [0]; color = ink, linewidth = 1)
        w = yy_wang[field]
        if !isnan(w)
            hlines!(ax, [w]; color = tsub_c, linestyle = :dash, linewidth = 2)
            text!(ax, first(spacings), w; text = "Wang et al. (2020), 4 → 1 km: +$(round(Int, w)) %",
                  align = (:left, :bottom), offset = (4, 4), fontsize = 18, color = :black)
        end
        for s in yy_sets, nz in (100, 50)
            pts = sort(filter(p -> p.set === s && p.run.levels == nz, yy_points), by = p -> -p.run.spacing)
            length(pts) ≥ 2 || continue
            base = getfield(first(pts).e, field)
            x = [p.run.spacing for p in pts]
            y = [100 * (getfield(p.e, field) / base - 1) for p in pts]
            scatterlines!(ax, x, y; color = s.color, marker = s.marker, markersize = 18,   # marker: the set; dash: 50 levels
                          linewidth = 3, linestyle = nz == 100 ? :solid : :dash)
            for (xi, yi) in zip(x[2:end], y[2:end])
                text!(ax, xi, yi; text = @sprintf("%+.0f %%", yi), align = (:center, :bottom), offset = (0, 10),
                      fontsize = 17, color = :black)
            end
        end
    end
    elements = Any[[LineElement(color = s.color), MarkerElement(color = s.color, marker = s.marker, markersize = 18)]
                   for s in yy_sets]
    push!(elements, [LineElement(color = ink, linestyle = :solid, linewidth = 3)])
    push!(elements, [LineElement(color = ink, linestyle = :dash, linewidth = 3)])
    Legend(fig[2, 1:3], elements, [[s.label for s in yy_sets]; "100 levels"; "50 levels"];
           orientation = :horizontal, nbanks = 2)
    Label(fig[0, 1:3], "Eddy energy against grid spacing, deep Arctic basins: change from the coarsest run";
          fontsize = 26, font = :bold)
    save_slide("eke_resolution_change", fig)
end
