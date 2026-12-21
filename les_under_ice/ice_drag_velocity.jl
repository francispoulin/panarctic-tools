# ice_drag_velocity.jl: which column scheme gets the current under drifting ice right? Against the LES (21 Dec 2026).
#
# Why: in 3-D, our NEMO TKE preset "glorys12" keeps the ice's momentum in the top metre (on GLORYS's levels the top
# metre moves ~2× GLORYS's, and the ice is 10 % faster than on our 50 levels). The slab-ice columns (ice_ekman_column.jl
# mode "nemo", 21 Dec) show that only glorys12 speeds up as the top cell thins, and that NEMO 4.2's under-ice surface
# mixing length (nn_mxlice = 2: 2 × ice thickness) removes it, but the schemes disagree among themselves on thin cells.
# The LES of the ice-drag matrix (les_matrix.jl, 23–24 Nov: prescribed drift, quadratic drag Cd 5e-3 against the top
# cell, sweeps in f, drift speed, brine and melt) is the physical referee. Notes: claude/under-ice-momentum-2026-12-21.md.
#
# For every ice-drag case with a finished LES, and every scheme × grid:
#   schemes  catke_stock, k_epsilon, nemo_reference, nemo_glorys12 (the matrix_columns.jl files are reused when present),
#            nemo_glorys12_ice, nemo_reference_ice (new: the surface mixing-length floor set to NEMO 4.2's under-ice
#            value 2 h̄ᵢ = 3 m, for 1.5 m ice; the case has no ice thickness, the drift is prescribed)
#   grids    4 m, nz50 (7.8 m top cell), glorys50 (0.99 m)
# the mean over the last inertial period of the horizontal current |U| at 0.5, 2 and 8 m depth (the cell holding that
# depth), divided by the run's own u★ = √Cd |Uᵢ − U₁| (U₁: its top cell), for the column and for the LES averaged onto
# the same cells (the LES's u★ from its own top cell). Dividing by each run's u★ compares the shape of the boundary layer
# (what the mixing sets), not the stress, which differs with the top cell because the drag acts on it.
# Error = column / LES − 1.
#
# Prediction: nemo_glorys12 too large near the surface on glorys50 (U(0.5 m)/u★ +30 % or more, as its 0.5 m current
# was 2.8× its 8 m one in the slab columns, against 2.5× for CATKE), close on nz50 (one cell holds 0–7.8 m);
# nemo_*_ice and CATKE within ~15 % at 0.5 and 2 m. If so: NEMO 4.2's under-ice length is the physical fix → 3-D
# twin (closure needs ice thickness and concentration). If glorys12 matches the LES: the 3-D top metre is right and
# GLORYS's is the one too slow (assimilation, its own mixing).
#
# Writes output/ice_drag_velocity.md. CPU, workers (Distributed, one thread each), as matrix_columns.jl.
# In a NEW Julia started in a clone that has nemo_tke_presets.jl (panarctic-seaice or PanArcticShenanigans):
#     empty!(ARGS); push!(ARGS, "24")        # workers
#     include("/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools/les_under_ice/ice_drag_velocity.jl")

using Distributed

iv_workers = length(ARGS) ≥ 1 ? parse(Int, ARGS[1]) : 24
iv_Δt_minutes = 10                  # as matrix_columns.jl's files (…_dt10.jld2), so they are reused
empty!(ARGS)

iv_folder  = @__DIR__
iv_presets = joinpath(dirname(Base.active_project()), "nemo_tke_presets.jl")
isfile(iv_presets) || error("$iv_presets not found: start Julia in panarctic-seaice or PanArcticShenanigans")

iv_existing = workers() == [1] ? 0 : nworkers()
iv_existing < iv_workers &&
    addprocs(iv_workers - iv_existing; exeflags = "--project=$(dirname(Base.active_project()))",
             env = ["JULIA_NUM_THREADS" => "1"])

@everywhere begin
    using Logging
    using Oceananigans, Oceananigans.Units
    using Oceananigans.TurbulenceClosures: CATKEVerticalDiffusivity, TKEDissipationVerticalDiffusivity
    using Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities: CATKEEquation, CATKEMixingLength
    include(joinpath($iv_folder, "cases.jl"))
    include(joinpath($iv_folder, "column_model.jl"))
    include(joinpath($iv_folder, "rotation_cap_override.jl"))
    include($iv_presets)
end

using Printf, Statistics

# NEMO's TKE closure from a preset, with the surface mixing-length floor ℓ₀ᵐⁱⁿ replaced (NEMO 4.2's under-ice length)
@everywhere function iv_nemo_closure(preset_name, ℓ₀ᵐⁱⁿ)
    TKE = Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities
    preset = nemo_tke_preset(preset_name)
    mixing_length = merge(preset.mixing_length, (; ℓ₀ᵐⁱⁿ = Float64(ℓ₀ᵐⁱⁿ)))
    stability_function = TKE.CriticalRichardsonStabilityFunction(; preset.stability_function...)
    mixing_length = TKE.GradientLimitedMixingLength(; mixing_length..., stability_function)
    turbulent_kinetic_energy_equation = TKE.FixedSurfaceTKEEquation(; preset.tke_equation...)
    return TKE.CATKEVerticalDiffusivity(; mixing_length, turbulent_kinetic_energy_equation, minimum_tke = preset.minimum_tke)
end

@everywhere function iv_closure(scheme)
    scheme == "catke_stock"        && return CATKEVerticalDiffusivity()
    scheme == "k_epsilon"          && return TKEDissipationVerticalDiffusivity()
    scheme == "nemo_reference"     && return nemo_tke_closure("reference")
    scheme == "nemo_glorys12"      && return nemo_tke_closure("glorys12")
    scheme == "nemo_glorys12_ice"  && return iv_nemo_closure("glorys12", 3.0)
    scheme == "nemo_reference_ice" && return iv_nemo_closure("reference", 3.0)
    error("Unknown scheme $scheme")
end

@everywhere function iv_run(name, scheme, spacing, Δt_minutes, file)
    case = case_parameters(name)
    try
        set_rotation_cap!(0.0, case.f)          # stock CATKE (no cap) for every scheme here
        with_logger(NullLogger()) do
            run_column(name, case, scheme, iv_closure(scheme), spacing; Δt = Δt_minutes * Oceananigans.Units.minute, file)
        end
        return file
    catch err
        return sprint(showerror, err)
    finally
        set_rotation_cap!(0, 0)
    end
end

iv_schemes  = ["catke_stock", "k_epsilon", "nemo_reference", "nemo_glorys12", "nemo_glorys12_ice", "nemo_reference_ice"]
iv_spacings = (4, "nz50", "glorys50")
iv_depths   = (0.5, 2.0, 8.0)
iv_earlier  = ["arctic_ice_drag", "arctic_ice_drag_brine", "arctic_ice_drag_melt"]

iv_out = output_folder()
iv_columns = mkpath(joinpath(iv_out, "matrix_columns"))       # shared with matrix_columns.jl (same file names)
iv_finished(name) = !(name in les_matrix) || isfile(joinpath(iv_out, "les_matrix", name * ".done"))
iv_names = [n for n in unique(vcat(iv_earlier, les_matrix))
            if occursin("ice_drag", n) && isfile(joinpath(iv_out, n * "_les.jld2")) && iv_finished(n)]
iv_file(name, scheme, spacing) = joinpath(iv_columns, "$(name)_$(scheme)_$(spacing_label(spacing))_dt$(iv_Δt_minutes).jld2")

isempty(iv_names) && error("no finished ice-drag LES in $iv_out")
@info "Ice-drag cases with a finished LES: $(length(iv_names)) ($(join(iv_names, ", ")))"

iv_jobs = [(name, scheme, spacing, iv_Δt_minutes, iv_file(name, scheme, spacing))
           for name in iv_names, spacing in iv_spacings, scheme in iv_schemes if !isfile(iv_file(name, scheme, spacing))]
@info "Columns to run: $(length(iv_jobs)) (the others are reused)"
if !isempty(iv_jobs)
    # Fail fast: the two new schemes on one short case each
    for scheme in ("nemo_glorys12_ice", "nemo_reference_ice")
        check = remotecall_fetch(iv_run, first(workers()), iv_names[1], scheme, "nz50", iv_Δt_minutes,
                                 joinpath(iv_columns, "check_$(scheme)_dt$(iv_Δt_minutes).jld2"))
        endswith(check, ".jld2") || error("$scheme failed on a worker:\n$check")
    end
    iv_results = pmap(j -> iv_run(j...), iv_jobs)
    iv_failures = [r for r in iv_results if !endswith(r, ".jld2")]
    isempty(iv_failures) || @warn "$(length(iv_failures)) columns failed; first:\n$(first(iv_failures))"
end

# Averaged onto a column's cells (as matrix_columns.jl's mc_coarse_grain)
function iv_coarse_grain(values, z_fine, zᶠ)
    return map(1:length(zᶠ)-1) do k
        inside = (z_fine .> zᶠ[k]) .& (z_fine .< zᶠ[k+1])
        any(inside) ? mean(values[inside]) : values[argmin(abs.(z_fine .- (zᶠ[k] + zᶠ[k+1]) / 2))]
    end
end

# Mean complex current profile over the last inertial period (the last 12 h without rotation), on the column's cells
function iv_mean_profile(p, zf, f; coarse = false)
    window = f > 0 ? 2π / f : 12 * 3600.0
    saves = findall(t -> t ≥ p.t[end] - window, p.t)
    profile(n) = coarse ? complex.(iv_coarse_grain(p.u[n], p.zc, zf), iv_coarse_grain(p.v[n], p.zc, zf)) :
                          complex.(p.u[n], p.v[n])
    return mean(profile(n) for n in saves)
end

# The cell holding depth d (faces ascending, the top cell last)
iv_at_depth(U, zf, d) = U[findfirst(k -> zf[k] <= -d < zf[k+1], 1:length(zf)-1)]

iv_ratio = Dict{Tuple{String, String, String}, NTuple{3, Float64}}()     # (case, scheme, grid) → column / LES − 1 at depths
iv_les_shape = Dict{Tuple{String, String}, NTuple{3, Float64}}()        # (case, grid) → LES |U|/u★ at depths
for name in iv_names
    case = case_parameters(name)
    Uᵢ = complex(case.uᵢ, case.vᵢ)
    les = les_profiles(joinpath(iv_out, name * "_les.jld2"))
    U_les_native = iv_mean_profile(les, les.zf, case.f)
    u★_les = sqrt(case.Cd) * abs(Uᵢ - U_les_native[end])
    for spacing in iv_spacings
        grid = spacing_label(spacing)
        for scheme in iv_schemes
            file = iv_file(name, scheme, spacing)
            isfile(file) || continue
            col = try column_profiles(file) catch; continue end
            length(col.t) < 2 && continue
            U_col = iv_mean_profile(col, col.zf, case.f)
            U_les = iv_mean_profile(les, col.zf, case.f; coarse = true)
            u★_col = sqrt(case.Cd) * abs(Uᵢ - U_col[end])
            les_shape = map(d -> abs(iv_at_depth(U_les, col.zf, d)) / u★_les, iv_depths)
            col_shape = map(d -> abs(iv_at_depth(U_col, col.zf, d)) / u★_col, iv_depths)
            iv_les_shape[(name, grid)] = les_shape
            iv_ratio[(name, scheme, grid)] = col_shape ./ les_shape .- 1
        end
    end
end

iv_text = let io = IOBuffer()
    println(io, "# Current under drifting ice: column schemes against the LES ($(length(iv_names)) ice-drag cases)\n")
    println(io, "ice_drag_velocity.jl. |U| at 0.5 / 2 / 8 m (the cell holding the depth) over the last inertial period, ",
                "divided by the run's own u★ (√Cd |Uᵢ − U₁|); LES averaged onto the column's cells. Error = column / LES − 1 (%). ",
                "nemo_*_ice: surface mixing-length floor 3 m (NEMO 4.2 nn_mxlice = 2, 2 × 1.5 m ice).\n")
    println(io, "## Mean |error| over the cases (mean signed error), at 0.5 / 2 / 8 m\n")
    println(io, "| Grid | " * join(iv_schemes, " | ") * " |")
    println(io, "|---|" * repeat("---|", length(iv_schemes)))
    for spacing in iv_spacings
        grid = spacing_label(spacing)
        cells = map(iv_schemes) do scheme
            e = [iv_ratio[(n, scheme, grid)] for n in iv_names if haskey(iv_ratio, (n, scheme, grid))]
            isempty(e) && return "–"
            join([@sprintf("%.0f (%+.0f)", 100mean(abs(x[k]) for x in e), 100mean(x[k] for x in e)) for k in 1:3], " / ")
        end
        println(io, "| $grid | " * join(cells, " | ") * " |")
    end
    println(io, "\n## By case: LES |U|/u★ at 0.5 / 2 / 8 m, then each scheme's error (%)\n")
    println(io, "| Case | grid | LES | " * join(iv_schemes, " | ") * " |")
    println(io, "|---|---|---|" * repeat("---|", length(iv_schemes)))
    for name in iv_names, spacing in iv_spacings
        grid = spacing_label(spacing)
        haskey(iv_les_shape, (name, grid)) || continue
        les = join([@sprintf("%.1f", x) for x in iv_les_shape[(name, grid)]], " / ")
        cells = map(iv_schemes) do scheme
            haskey(iv_ratio, (name, scheme, grid)) || return "–"
            join([@sprintf("%+.0f", 100x) for x in iv_ratio[(name, scheme, grid)]], " / ")
        end
        println(io, "| $name | $grid | $les | " * join(cells, " | ") * " |")
    end
    String(take!(io))
end

print(iv_text)
write(joinpath(iv_out, "ice_drag_velocity.md"), iv_text)
@info "Wrote $(joinpath(iv_out, "ice_drag_velocity.md"))"
