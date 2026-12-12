# Slide 15 (with fig_twin_story.jl) and the Lancaster extra, redone with the Cd = 1e-3 runs: the twins' gateway
# transports and the Lancaster head, against the reference hindcast and GLORYS12.
#
#   twin_transports              2 × 2 panels (Lancaster, Davis, Fram, Bering): monthly mean volume transport (Sv,
#                                positive into the Arctic) per run and GLORYS12, from arctic_budget's daily values
#   lancaster_head_conductance   left: model / GLORYS12 for the head, the channel conductance (outflow / head) and the
#                                outflow, Sep–Dec 2004 means, one bar per run; right: head and outflow by month
#   twin_transports.md           the numbers, with each twin's change from the reference
#
# Inputs, in each run folder (no model output is read):
#   arctic_budget_<from>_<to>.jld2   analysis/arctic_budget.jl <config> --from … --to … --output-dir <run folder>
#                                    (all such files of a run are joined by date; GLORYS from the reference's)
#   archipelago.md                   analysis/archipelago.jl <config> --from 2004-09-01 --to 2004-12-31 --output-dir …
#                                    (head = mean η over its beaufort_east box − its baffin_north box, as
#                                    fig_twin_story.jl; Lancaster outflow through its 88°W section)
# A run or file that is not there yet is skipped with a warning.

include(joinpath(@__DIR__, "common.jl"))
using JLD2

const tt_root = "/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-098/output"
# key, label, folders (joined by date), colour, marker, line style: as fig_twin_story.jl
const tt_runs = [
    ("reference", "reference (C = 1.63 × 10⁻³, P* = 2 × 10⁴)", ["hindcast_2004_2006_7p5km_nz50_albedo_ib_cd1e-3"],
     "#000000", :circle, :solid),
    ("airice", "air–ice C = 1.4 × 10⁻³",
     ["sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_airice1p4e-3", "dec2004_apr2005_7p5km_nz50_albedo_ib_cd1e-3_airice1p4e-3"],
     "#0072B2", :rect, :dash),
    ("pstar", "P* = 4 × 10⁴ N/m²", ["sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_pstar4e4"], "#E69F00", :diamond, :dot),
    ("airicemom", "wind stress on ice halved", ["sep2004_122d_7p5km_nz50_albedo_ib_cd1e-3_airicemom0p8e-3",
      "dec2004_apr2005_7p5km_nz50_albedo_ib_cd1e-3_airicemom0p8e-3",
      "apr2005_aug2006_7p5km_nz50_albedo_ib_cd1e-3_airicemom0p8e-3"],
     "#D55E00", :utriangle, :dashdot),
    ("noise", "noise: C + 0.01 % (258)", ["sep2004_apr2005_7p5km_nz50_albedo_ib_cd1e-3_noise"], "#999999", :xcross, :dot)]
const tt_glorys = ("GLORYS12", "#7f7f7f", :star5, :dash)
const tt_sections = [("lancaster_sound", "Lancaster Sound"), ("davis_strait", "Davis Strait"),
                     ("fram_strait", "Fram Strait"), ("bering_strait", "Bering Strait")]

#####
##### Reading
#####

# Daily totals per section from every arctic_budget_*.jld2 of the run's folders, joined by date (first file wins)
function tt_budget(folders; source = "model")
    series = Dict(name => Dict{Date, Float64}() for (name, _) in tt_sections)
    for folder in folders, file in sort(filter(f -> startswith(f, "arctic_budget_") && endswith(f, ".jld2"),
                                               readdir(joinpath(tt_root, folder); join = false)))
        jldopen(joinpath(tt_root, folder, file), "r") do f
            dates = Date.(f["$source/dates"])
            for (name, _) in tt_sections
                for (d, q) in zip(dates, f["$source/$name/total"])
                    haskey(series[name], d) || (series[name][d] = q)
                end
            end
        end
    end
    return series
end

# Monthly means: (months, values) of a Dict date => value
function tt_monthly(daily)
    months = sort(unique(firstdayofmonth.(collect(keys(daily)))))
    values = [(v = [q for (d, q) in daily if firstdayofmonth(d) == m && isfinite(q)]; isempty(v) ? NaN : sum(v) / length(v))
              for m in months]
    return months, values
end

tt_budgets = Dict{String, Any}()
for r in tt_runs
    key, folders = r[1], filter(f -> isdir(joinpath(tt_root, f)), r[3])
    isempty(folders) && (@warn "$key: no run folder yet (skipped)"; continue)
    b = tt_budget(folders)
    all(isempty, values(b)) && (@warn "$key: no arctic_budget_*.jld2 in $(join(folders, ", ")) (skipped)"; continue)
    tt_budgets[key] = b
    @info "$key: arctic_budget from $(join(folders, ", "))"
end
haskey(tt_budgets, "reference") || error("No arctic_budget_*.jld2 for the reference hindcast")
tt_glorys_budget = tt_budget(tt_runs[1][3]; source = "glorys")

# archipelago.md: Dict row => (months, model, glorys) from its "By month" table
function tt_archipelago(folder)
    file = joinpath(tt_root, folder, "archipelago.md")
    isfile(file) || return nothing
    for t in report_tables(file)
        occursin("By month", t.section) || continue
        months = [Date(h, dateformat"yyyy-mm") for h in t.header[2:end]]
        out = Dict{String, Any}()
        for row in t.rows
            cellpairs = [split(c, "/") for c in row[2:end]]
            out[String(strip(first(split(row[1], " ("))))] = (; months,
                model  = [report_number(p[1]) for p in cellpairs],
                glorys = [length(p) > 1 ? report_number(p[2]) : NaN for p in cellpairs])
        end
        return out
    end
    return nothing
end
tt_caa = Dict{String, Any}()
for r in tt_runs
    found = filter(!isnothing, [tt_archipelago(f) for f in r[3] if isdir(joinpath(tt_root, f))])
    isempty(found) ? @warn("$(r[1]): no archipelago.md (left out of lancaster_head_conductance)") : (tt_caa[r[1]] = first(found))
end

#####
##### Figure 1: transports by month
#####

set_theme!(slide_theme())
tt_shown = [r for r in tt_runs if haskey(tt_budgets, r[1])]
tt_xticks(months) = (1:length(months), Dates.format.(months, "u\nyyyy"))

fig = Figure(size = (1600, 950))
for (p, (name, title)) in enumerate(tt_sections)
    ax = Axis(fig[(p - 1) ÷ 2 + 1, (p - 1) % 2 + 1]; title, ylabel = p % 2 == 1 ? "Sv (into the Arctic)" : "")
    gm, gv = tt_monthly(tt_glorys_budget[name])
    allmonths = gm
    for r in tt_shown
        m, v = tt_monthly(tt_budgets[r[1]][name])
        allmonths = sort(unique(vcat(allmonths, m)))
    end
    x(m) = [findfirst(==(d), allmonths) for d in m]
    scatterlines!(ax, x(gm), gv; color = tt_glorys[2], marker = tt_glorys[3], linestyle = tt_glorys[4], linewidth = 3,
                  markersize = 16, label = tt_glorys[1])
    for (key, label, _, color, marker, linestyle) in tt_shown
        m, v = tt_monthly(tt_budgets[key][name])
        scatterlines!(ax, x(m), v; color, marker, linestyle, linewidth = 3, markersize = 14, label)
    end
    hlines!(ax, [0]; color = (:black, 0.25))
    ax.xticks = tt_xticks(allmonths)
    p == 1 && axislegend(ax; position = :lb, labelsize = 15)
end
Label(fig[0, 1:2], "Monthly mean volume transport; every run starts from GLORYS12 on 1 Sep 2004 (7.5 km, 50 levels)";
      fontsize = 22)
save_slide("twin_transports", fig)

#####
##### Figure 2: Lancaster head × conductance = outflow
#####

tt_lanc = [r for r in tt_runs if haskey(tt_caa, r[1]) && haskey(tt_caa[r[1]], "head_jones_lancaster") &&
                                 haskey(tt_caa[r[1]], "lancaster_sound")]
tt_ratios = Dict{String, NTuple{3, Float64}}()
if isempty(tt_lanc)
    @warn "No archipelago.md with head_jones_lancaster and lancaster_sound: lancaster_head_conductance not made"
else
    tt_mean(x) = (y = filter(isfinite, x); isempty(y) ? NaN : sum(y) / length(y))
    for r in tt_lanc
        h, q = tt_caa[r[1]]["head_jones_lancaster"], tt_caa[r[1]]["lancaster_sound"]
        Hm, Hg = tt_mean(h.model), tt_mean(h.glorys)
        Qm, Qg = abs(tt_mean(q.model)), abs(tt_mean(q.glorys))
        tt_ratios[r[1]] = (Hm / Hg, (Qm / Hm) / (Qg / Hg), Qm / Qg)
    end
    fig = Figure(size = (1600, 800))
    ax = Axis(fig[1:2, 1]; ylabel = "model / GLORYS12", title = "head × conductance = outflow (Sep–Dec 2004)",
              xticks = (1:3, ["head\n(Beaufort − Baffin)", "conductance\n(outflow / head)", "Lancaster\noutflow"]))
    nb = length(tt_lanc)
    width = 0.8 / nb
    for (b, (key, label, _, color, marker, _)) in enumerate(tt_lanc)
        xs = (1:3) .+ (b - (nb + 1) / 2) * width
        ys = collect(tt_ratios[key])
        barplot!(ax, xs, ys; width = width * 0.95, color, label)
        scatter!(ax, xs, ys .+ 0.04; marker, color = :white, strokecolor = color, strokewidth = 2, markersize = 14)
        text!(ax, xs, ys .+ 0.07; text = [@sprintf("%.2f", y) for y in ys], align = (:center, :bottom), fontsize = 14)
    end
    hlines!(ax, [1]; color = tt_glorys[2], linestyle = :dash, linewidth = 2)
    ylims!(ax, 0, 1.25)
    axislegend(ax; position = :lt, labelsize = 14)
    ax_h = Axis(fig[1, 2]; ylabel = "head (cm)", title = "by month")
    ax_q = Axis(fig[2, 2]; ylabel = "Lancaster outflow (Sv)")
    months = tt_caa[first(tt_lanc)[1]]["head_jones_lancaster"].months
    g = tt_caa[first(tt_lanc)[1]]
    scatterlines!(ax_h, 1:length(months), g["head_jones_lancaster"].glorys; color = tt_glorys[2], marker = tt_glorys[3],
                  linestyle = tt_glorys[4], linewidth = 3, markersize = 16, label = tt_glorys[1])
    scatterlines!(ax_q, 1:length(months), -g["lancaster_sound"].glorys; color = tt_glorys[2], marker = tt_glorys[3],
                  linestyle = tt_glorys[4], linewidth = 3, markersize = 16)
    for (key, label, _, color, marker, linestyle) in tt_lanc
        c = tt_caa[key]
        mi = [findfirst(==(m), months) for m in c["head_jones_lancaster"].months]
        keep = .!isnothing.(mi)
        mi = Int.(mi[keep])
        scatterlines!(ax_h, mi, c["head_jones_lancaster"].model[keep]; color, marker, linestyle, linewidth = 3,
                      markersize = 14, label)
        scatterlines!(ax_q, mi, -c["lancaster_sound"].model[keep]; color, marker, linestyle, linewidth = 3,
                      markersize = 14)
    end
    for a in (ax_h, ax_q)
        a.xticks = (1:length(months), Dates.format.(months, "u"))
        ylims!(a, 0, nothing)
    end
    hidexdecorations!(ax_h; grid = false)
    save_slide("lancaster_head_conductance", fig)
end

#####
##### Numbers
#####

io = IOBuffer()
println(io, "# twin_transports\n\nMonthly means of arctic_budget's daily totals (every 2 days), Sv, positive into the ",
        "Arctic; GLORYS12 on the same days, from the reference's file. Change = twin − reference, same month.\n")
for (name, title) in tt_sections
    gm, gv = tt_monthly(tt_glorys_budget[name])
    rm, rv = tt_monthly(tt_budgets["reference"][name])
    println(io, "## $title\n\n| Run | ", join(Dates.format.(rm, "u yyyy"), " | "), " |\n|---|", repeat("---|", length(rm)))
    println(io, "| GLORYS12 | ", join([(k = findfirst(==(m), gm); isnothing(k) ? "–" : @sprintf("%.2f", gv[k])) for m in rm], " | "), " |")
    for r in tt_shown
        key, label = r[1], r[2]
        m, v = tt_monthly(tt_budgets[key][name])
        cells = map(rm) do month
            k = findfirst(==(month), m)
            isnothing(k) && return "–"
            key == "reference" ? @sprintf("%.2f", v[k]) : @sprintf("%.2f (%+.2f)", v[k], v[k] - rv[findfirst(==(month), rm)])
        end
        println(io, "| $label | ", join(cells, " | "), " |")
    end
    println(io)
end
if !isempty(tt_ratios)
    println(io, "## Lancaster, Sep–Dec 2004, model / GLORYS12 (archipelago.md)\n\n| Run | head | conductance | outflow |\n|---|---|---|---|")
    for r in tt_lanc
        println(io, @sprintf("| %s | %.2f | %.2f | %.2f |", r[2], tt_ratios[r[1]]...))
    end
end
write(joinpath(slides_figs, "twin_transports.md"), String(take!(io)))
print(read(joinpath(slides_figs, "twin_transports.md"), String))
