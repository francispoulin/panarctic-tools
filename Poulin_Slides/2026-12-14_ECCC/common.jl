# Shared by the talk's figure scripts: the run list (runs.toml), readers for the analysis reports (markdown tables
# written by analysis/tsubouchi_comparison.jl and analysis/eddy_energy.jl), and one plotting style.
#
# Included by each fig_*.jl; run them through make_all.jl (each in a fresh module).

using TOML, Printf, Dates, CairoMakie

const slides_dir   = @__DIR__
const slides_figs  = mkpath(joinpath(slides_dir, "figures"))
const slides_setup = TOML.parsefile(joinpath(slides_dir, "runs.toml"))

#####
##### Runs
#####

# Grid spacing (km) and levels from a run folder's name: "_10km", "_7p5km", "nz50"; no "km": 15 km (the PRC run)
function run_spacing(name)
    m = match(r"_(\d+)(?:p(\d+))?km", name)
    isnothing(m) && return 15.0
    return parse(Float64, m[1]) + (isnothing(m[2]) ? 0.0 : parse(Float64, "0." * m[2]))
end
run_levels(name, kind) = (m = match(r"nz(\d+)", name); isnothing(m) ? (kind == "twin" ? 50 : 100) : parse(Int, m[1]))

spacing_text(s) = isinteger(s) ? string(Int(s)) : string(s)

function find_runs()
    runs = NamedTuple[]
    for source in slides_setup["sources"]
        root = source["root"]
        isdir(root) || (@info "Not there (skipped): $root"; continue)
        for name in sort(readdir(root))
            occursin(Regex(source["pattern"]), name) || continue
            folder = joinpath(root, name)
            isdir(folder) || continue
            any(r -> realpath(r.folder) == realpath(folder), runs) && continue   # the same run through a symlink
            kind = source["kind"]
            Δ  = run_spacing(name)
            nz = run_levels(name, kind)
            label = kind == "twin" ? "$(spacing_text(Δ)) km twin" : "$(spacing_text(Δ)) km, $nz levels"
            label = get(source, "label", label)    # a source may name its run (runs.toml)
            color = get(source, "color", "")       # and give it its own colour
            push!(runs, (; name, folder, kind, spacing = Δ, levels = nz, label, color))
        end
    end
    @info "Runs found:\n" * join(["  $(r.label): $(r.folder)" for r in runs], "\n")
    return runs
end

#####
##### Markdown tables
#####

# Parses a number as written in the reports: "–" or "" → NaN; "−" (U+2212) as a minus sign
function report_number(s)
    t = replace(strip(s), "−" => "-", "%" => "")
    (isempty(t) || t == "–" || t == "-") && return NaN
    v = tryparse(Float64, t)
    return isnothing(v) ? NaN : v
end

"""
    report_tables(file)

All markdown tables in `file`, each as (section = the last `##` heading, title = the last bold line, header, rows),
rows as vectors of strings.
"""
function report_tables(file)
    tables  = NamedTuple[]
    section = ""
    title   = ""
    header  = nothing
    rows    = Vector{Vector{String}}()
    cells(line) = String.(strip.(split(chop(strip(line); head = 1, tail = 1), "|")))
    function finish!()
        isnothing(header) || push!(tables, (; section, title, header, rows = copy(rows)))
        header = nothing
        empty!(rows)
    end
    for line in readlines(file)
        s = strip(line)
        if startswith(s, "|")
            c = cells(s)
            if isnothing(header)
                header = c
            elseif all(x -> all(in(('-', ':')), x) && !isempty(x), c)
                continue                       # the |---|---| line
            else
                push!(rows, c)
            end
        else
            finish!()
            startswith(s, "## ") && (section = String(s[4:end]))
            m = match(r"^\*\*(.+)\*\*$", s)
            isnothing(m) || (title = String(m[1]))
        end
    end
    finish!()
    return tables
end

const quantity_titles = Dict("volume" => "Volume", "heat" => "Heat", "freshwater" => "Freshwater")

"""
    tsubouchi_blocks(file)

From a tsubouchi_comparison.md: Dict quantity => Dict gateway => (blocks, days, model, glorys, tsubouchi), over
Tsubouchi et al.'s 30-day blocks (Sep 2005 – Aug 2006).
"""
function tsubouchi_blocks(file)
    out = Dict{String, Dict{String, NamedTuple}}()
    for t in report_tables(file)
        startswith(t.section, "Against Tsubouchi") || continue
        q = findfirst(k -> startswith(t.title, quantity_titles[k]), collect(keys(quantity_titles)))
        isnothing(q) && continue
        quantity = collect(keys(quantity_titles))[q]
        per = Dict{String, Any}()
        for r in t.rows
            g = r[1]
            d = match(r"(\d+) of (\d+)", r[3])
            entry = get!(per, g, (blocks = String[], days = Int[], model = Float64[], glorys = Float64[], tsubouchi = Float64[]))
            push!(entry.blocks, r[2]); push!(entry.days, isnothing(d) ? 0 : parse(Int, d[1]))
            push!(entry.model, report_number(r[4])); push!(entry.glorys, report_number(r[5]))
            push!(entry.tsubouchi, report_number(r[6]))
        end
        out[quantity] = Dict(String(k) => v for (k, v) in per)
    end
    return out
end

"""
    tsubouchi_months(file)

From a tsubouchi_comparison.md: Dict quantity => Dict gateway => (months::Vector{Date}, model, glorys), calendar-month
means on the run's own reference values (0 °C, 34.8). Incomplete months are left out.
"""
function tsubouchi_months(file)
    out = Dict{String, Dict{String, NamedTuple}}()
    for t in report_tables(file)
        startswith(t.section, "Calendar-month") || continue
        q = findfirst(k -> startswith(t.title, quantity_titles[k]), collect(keys(quantity_titles)))
        isnothing(q) && continue
        quantity = collect(keys(quantity_titles))[q]
        columns = Tuple{Date, Int}[]               # (month, column of its model value)
        for (c, h) in enumerate(t.header)
            m = match(r"^([A-Z][a-z]{2} \d{4}) model$", h)   # complete months only ("[n d]" marks partial ones)
            isnothing(m) || push!(columns, (Date(m[1], dateformat"u yyyy"), c))
        end
        out[quantity] = Dict(r[1] => (months = first.(columns),
                                      model  = [report_number(r[c]) for (_, c) in columns],
                                      glorys = [report_number(r[c + 1]) for (_, c) in columns]) for r in t.rows)
    end
    return out
end

# Day-weighted mean over the blocks the run covers (NaN where the value is NaN)
function block_mean(values, days)
    ok = .!isnan.(values) .& (days .> 0)
    any(ok) || return NaN
    return sum(values[ok] .* days[ok]) / sum(days[ok])
end

"""
    eddy_energy_summary(file)

From an eddy_energy_<from>_<to>.md: the deep-basin means over the period (m³/s²; NaN if a column is missing) and the
mean grid spacing in the deep basin (km).
"""
function eddy_energy_summary(file)
    text = read(file, String)
    m = match(r"([\d.]+) km mean in the deep basin", text)
    spacing = isnothing(m) ? NaN : parse(Float64, m[1])
    for t in report_tables(file)
        startswith(t.section, "Deep basin") || continue
        row = findfirst(r -> r[1] == "mean", t.rows)
        isnothing(row) && continue
        value(col) = (c = findfirst(==(col), t.header); isnothing(c) ? NaN : report_number(t.rows[row][c]))
        return (spacing   = spacing,
                MKE       = value("MKE 0–200 m"), EKE = value("EKE 0–200 m"), TKE = value("TKE 0–200 m"),
                MKE_deep  = value("MKE 50–200 m"), EKE_deep = value("EKE 50–200 m"), TKE_deep = value("TKE 50–200 m"))
    end
    return nothing
end

#####
##### Style
#####

const slide_size = (1600, 900)          # 16:9; saved at twice this in pixels

const ink       = "#222222"
const glorys_c  = "#7f7f7f"
const tsub_c    = "#000000"
# One colour per grid spacing (Okabe–Ito), the same in every figure
const spacing_colors = Dict(15.0 => "#0072B2", 10.0 => "#009E73", 7.5 => "#E69F00", 5.0 => "#D55E00", 4.0 => "#CC79A7")
spacing_color(Δ) = get(spacing_colors, Float64(Δ), "#56B4E9")
# A run's colour: its spacing's, half-way to white for 100 levels when the same spacing also has a 50-level run
# (10 km: dark green 50 levels, light green 100 levels)
function run_color(r, runs)
    isempty(get(r, :color, "")) || return Makie.to_color(r.color)
    base = Makie.to_color(spacing_color(r.spacing))
    twin = any(o -> o.spacing == r.spacing && o.levels != r.levels && isempty(get(o, :color, "")), runs)
    (twin && r.levels == 100) || return base
    return RGBAf(0.5 + 0.5 * base.r, 0.5 + 0.5 * base.g, 0.5 + 0.5 * base.b, 1)
end
# and one marker per grid spacing, so the runs are told apart without colour too (colour-blind readers, grey prints)
const spacing_markers = Dict(15.0 => :circle, 10.0 => :rect, 7.5 => :utriangle, 5.0 => :diamond, 4.0 => :star5)
spacing_marker(Δ) = get(spacing_markers, Float64(Δ), :xcross)

slide_theme() = Theme(fontsize = 24,
                      Axis = (xgridvisible = false, ygridcolor = (:black, 0.08), topspinevisible = false,
                              rightspinevisible = false, titlefont = :regular, titlesize = 26,
                              xlabelsize = 24, ylabelsize = 24, xticklabelsize = 21, yticklabelsize = 21),
                      Legend = (framevisible = false, labelsize = 21, patchsize = (26, 14)),
                      Colorbar = (labelsize = 22, ticklabelsize = 19))

function save_slide(name, fig)
    png = joinpath(slides_figs, "$name.png")
    pdf = joinpath(slides_figs, "$name.pdf")
    save(png, fig; px_per_unit = 2)
    save(pdf, fig)
    @info "Wrote $png and .pdf"
end
