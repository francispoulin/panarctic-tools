# Greenland island-rule test, Phase A (patch 177): Joyce & Proshutinsky (2007), "Greenland's Island Rule and the Arctic
# Ocean circulation", J. Mar. Res. 65, 639–653, on the PanArctic grid. Plan: Project doc claude/island-rule-test-plan.md.
#
# One layer, constant density, no sea ice, no wind. 1 Sv enters through the Pacific edge (Bering Sea; the net transport
# of the edge is pinned, Flather gives its shape) and leaves through the Atlantic edge (Flather, exterior at rest). Same
# horizontal grid, projection and coastline as panarctic.jl: GEBCO 2026 regridded as setup.jl does (same grid and
# settings, so NumericalEarth's cache of the regridding is reused). The sea floor is flat (200 m), flat with the
# shallower parts kept, or the real one (clipped at 5000 m like the model). Friction: Laplacian viscosity (vector
# invariant), no-slip or free-slip coasts, quadratic bottom drag. After `days`, the transports averaged over the last 30
# days are compared with the paper's Table 2 and with the island rule (their Eq. 3).
#
# Run from a PanArcticShenanigans folder (its domain.jl, paths.jl, transports.jl and sections.toml are used), in a REPL
# started there with `julia --project=.`:
#
#     empty!(ARGS); push!(ARGS, "A1_flat_normal.toml")
#     @eval module IslandRuleA1; include("../panarctic-tools/sandbox/greenland_island_rule/greenland_island_rule.jl"); end
#
# A config name without a folder is looked up next to this script. ENV["ISLAND_RULE_ARCHITECTURE"] = "CPU" runs on the
# CPU whatever the config says. Output in <output_dir>/island_rule/<experiment>/:
# island_rule.csv (transports every `diagnostic_hours`), island_rule.md (summary), island_rule.png, final_state.jld2.
# Untested (written without running Julia).

using Oceananigans
using Oceananigans.Units
using Oceananigans.BoundaryConditions: GravityWaveRadiationBoundaryCondition, SurfaceWaveRadiationBoundaryCondition,
                                       NormalRadiation
using Oceananigans.Grids: λnode, φnode
using Oceananigans.Operators: Azᶜᶜᶜ
using NumericalEarth
using NumericalEarth.DataWrangling: GEBCO2026
using NumericalEarth.NestedModels: with_open_sides   # the same opening of the sides as nested_ocean_simulation
using CUDA, JLD2, Printf, TOML, CairoMakie

ir_panarctic_dir = pwd()
isfile(joinpath(ir_panarctic_dir, "domain.jl")) ||
    error("Run from a PanArcticShenanigans folder: there is no domain.jl in $ir_panarctic_dir")

isempty(ARGS) && error("Give the config: empty!(ARGS); push!(ARGS, \"A1_flat_normal.toml\")")
ir_config_file = isfile(ARGS[1]) ? ARGS[1] : joinpath(@__DIR__, ARGS[1])
isfile(ir_config_file) || error("No config $(ARGS[1]) here or in $(@__DIR__)")
ir_config = TOML.parsefile(ir_config_file)

include(joinpath(ir_panarctic_dir, "domain.jl"))      # domain_x, domain_y, domain_projection
include(joinpath(ir_panarctic_dir, "paths.jl"))       # paths, dir_kw
include(joinpath(ir_panarctic_dir, "transports.jl"))  # section_waypoints, gateway_sections, boundary_sections, section_transports

#####
##### Settings
#####

ir_setting(table, key, default) = get(get(ir_config, table, Dict{String, Any}()), key, default)

# ISLAND_RULE_ARCHITECTURE=CPU (environment) overrides the config, e.g. when no GPU is free
ir_arch          = get(ENV, "ISLAND_RULE_ARCHITECTURE", get(ir_config, "architecture", "GPU")) == "GPU" ? GPU() : CPU()
ir_experiment    = ir_config["experiment"]
ir_spacing_km    = ir_setting("grid", "spacing_km", 15)
ir_model_levels  = ir_setting("grid", "model_levels", 50)     # levels of the PanArctic grid whose GEBCO regridding is cached
ir_model_depth   = ir_setting("grid", "model_depth", 5000)    # its depth (m); also where the real sea floor is clipped
ir_sea_floor     = ir_setting("barotropic", "sea_floor", "flat")   # "flat", "flat_shallow_kept" or "real"
ir_flat_depth    = ir_setting("barotropic", "flat_depth", 200)
ir_ν             = Float64(ir_setting("friction", "viscosity", 1e4))     # m² s⁻¹
ir_walls         = ir_setting("friction", "walls", "noslip")             # "noslip" or "freeslip"
ir_Cd            = Float64(ir_setting("friction", "bottom_drag", 0.0026))
ir_advection     = ir_setting("numerics", "momentum_advection", "none")  # "none" (linear) or "weno5"
ir_rotation      = ir_setting("numerics", "coriolis", "sphere")          # "sphere" or "fplane"
ir_fplane_lat    = Float64(ir_setting("numerics", "fplane_latitude", 75))
ir_Δt            = ir_setting("numerics", "dt_minutes", 10) * minutes
ir_inflow        = Float64(ir_setting("forcing", "bering_inflow_Sv", 1.0)) * 1e6   # m³ s⁻¹
ir_stop_days     = ir_setting("time", "days", 180)
ir_sample_hours  = ir_setting("time", "diagnostic_hours", 6)
ir_window_days   = ir_setting("time", "window_days", 30)
ir_target        = get(ir_config, "target", Dict{String, Any}())

ir_sea_floor in ("flat", "flat_shallow_kept", "real") ||
    error("[barotropic] sea_floor must be \"flat\", \"flat_shallow_kept\" or \"real\", not \"$ir_sea_floor\"")
ir_walls in ("noslip", "freeslip") || error("[friction] walls must be \"noslip\" or \"freeslip\", not \"$ir_walls\"")
ir_advection in ("none", "weno5") || error("[numerics] momentum_advection must be \"none\" or \"weno5\", not \"$ir_advection\"")
ir_rotation in ("sphere", "fplane") || error("[numerics] coriolis must be \"sphere\" or \"fplane\", not \"$ir_rotation\"")
ir_walls == "noslip" && ir_ν == 0 && error("No-slip coasts act through the viscosity: set [friction] viscosity > 0")

ir_output_dir = mkpath(joinpath(paths["output_dir"], "island_rule", ir_experiment))
cp(ir_config_file, joinpath(ir_output_dir, "config.toml"); force = true)
@info "Island rule \"$ir_experiment\": output in $ir_output_dir" ir_config

#####
##### The island rule (their Eq. 3 without wind), in units of 2Ω
#####
#
# Fraction of the Bering inflow that leaves west of Greenland = (f₃ − f₂) / (f₁ − f₂ + R L/W), with f₁ at the northern
# entrance of the channel west of Greenland, f₂ where the eastern route crosses the North Atlantic (Greenland's tip to
# Europe), f₃ where the Bering inflow enters. Their convention: 80°N, 60°N, 69.5°N (gives their 0.59 without friction
# and 0.23 with R L/W = 0.2 f₁). A run's effective friction is R L/W = (f₃ − f₂) / fraction − (f₁ − f₂).

const ir_f₁, ir_f₂, ir_f₃ = sind(80), sind(60), sind(69.5)
ir_rule_fraction(r) = (ir_f₃ - ir_f₂) / (ir_f₁ - ir_f₂ + r)
ir_effective_friction(fraction) = (ir_f₃ - ir_f₂) / fraction - (ir_f₁ - ir_f₂)   # R L/W in units of 2Ω

@info @sprintf("Island rule (80°N, 60°N, 69.5°N): %.2f west without friction, %.2f with R L/W = 0.2 f₁",
               ir_rule_fraction(0), ir_rule_fraction(0.2ir_f₁))
for (φ₁, φ₃) in ((74, 66), (74, 69.5), (82, 66), (82, 69.5))
    @info @sprintf("   frictionless with f₁ at %g°N, f₃ at %g°N: %.2f west", φ₁, φ₃, (sind(φ₃) - ir_f₂) / (sind(φ₁) - ir_f₂))
end

#####
##### Grid and sea floor
#####

(ir_x₁, ir_x₂), (ir_y₁, ir_y₂) = domain_x, domain_y
ir_spacing = ir_spacing_km * kilometers
ir_Nx = round(Int, (ir_x₂ - ir_x₁) / ir_spacing)
ir_Ny = round(Int, (ir_y₂ - ir_y₁) / ir_spacing)

# GEBCO 2026 on the PanArctic grid, as setup.jl gets it (same size, levels, depth and settings: the cached regridding)
ir_model_z = ExponentialDiscretization(ir_model_levels, -ir_model_depth, 0; scale = ir_model_depth / 4, mutable = true)
ir_model_grid = ConformalConicGrid(CPU(); size = (ir_Nx, ir_Ny, ir_model_levels), x = domain_x, y = domain_y,
                                   domain_projection..., z = ir_model_z, halo = (7, 7, 7))
ir_gebco = regrid_bathymetry(ir_model_grid, Metadatum(:bottom_height; dataset = GEBCO2026(), dir_kw...);
                             minimum_depth = 15, interpolation_passes = 2, major_basins = 1)
ir_h = Float64.(Array(interior(ir_gebco, :, :, 1)))
ir_wet = ir_h .< 0   # setup.jl's ocean (at least 15 m deep after regridding)

ir_column_depth = ir_sea_floor == "real" ? Float64(ir_model_depth) : Float64(ir_flat_depth)
# "flat": every wet column ir_flat_depth deep; otherwise GEBCO's depth, cut at the layer's depth (200 m, or 5000 m)
ir_zb = ir_sea_floor == "flat" ? ifelse.(ir_wet, -ir_column_depth, 0.0) : ifelse.(ir_wet, max.(ir_h, -ir_column_depth), 0.0)

# One layer from the surface to the deepest floor; partial cells give each column its depth (down to 15 m)
ir_underlying = ConformalConicGrid(ir_arch; size = (ir_Nx, ir_Ny, 1), x = domain_x, y = domain_y,
                                   domain_projection..., z = (-ir_column_depth, 0), halo = (7, 7, 7))
ir_open_grid = with_open_sides(ir_underlying, (:south, :north))   # Atlantic (south) and Pacific (north) edges
ir_ε = 0.5 * 15 / ir_column_depth
ir_grid = ImmersedBoundaryGrid(ir_open_grid, PartialCellBottom(ir_zb; minimum_fractional_cell_height = ir_ε);
                               active_cells_map = true)

@info @sprintf("Grid %d × %d × 1, %g km; sea floor \"%s\" (%d wet columns, %.0f–%.0f m)", ir_Nx, ir_Ny, ir_spacing_km,
               ir_sea_floor, count(ir_wet), minimum(-ir_zb[ir_wet]), maximum(-ir_zb[ir_wet]))

#####
##### Model
#####

ir_coriolis = ir_rotation == "sphere" ? HydrostaticSphericalCoriolis() : FPlane(latitude = ir_fplane_lat)
ir_closure  = ir_ν > 0 ? HorizontalScalarDiffusivity(ν = ir_ν) : nothing
ir_momentum_advection = ir_advection == "none" ? nothing : WENOVectorInvariant(order = 5)

# Coasts: no-slip through the viscous flux (u = 0 on the immersed side facets), or free-slip (no stress, the default).
# Quadratic drag on the sea floor: the immersed bottom facet, and the domain's bottom where a column is full depth.
ir_drag = ir_Cd > 0 ? BulkDrag(coefficient = ir_Cd) : nothing
ir_wall() = ir_walls == "noslip" ? ValueBoundaryCondition(0) : nothing
ir_bottom_kw = isnothing(ir_drag) ? (;) : (; bottom = ir_drag)

# Open edges as in Oceananigans' validation/open_boundaries/targeted_transport_xy_hydrostatic.jl: Flather on the
# barotropic transport (the Pacific edge's net pinned to the inflow), Chapman on η, radiating baroclinic v (one layer:
# projected onto the barotropic transport)
ir_radiating() = NormalFlowBoundaryCondition(0; scheme = NormalRadiation(; inflow_timescale = Inf, outflow_timescale = Inf))

ir_boundary_conditions = (
    u = FieldBoundaryConditions(; immersed = ImmersedBoundaryCondition(south = ir_wall(), north = ir_wall(), bottom = ir_drag),
                                ir_bottom_kw...),
    v = FieldBoundaryConditions(; south = ir_radiating(), north = ir_radiating(),
                                immersed = ImmersedBoundaryCondition(west = ir_wall(), east = ir_wall(), bottom = ir_drag),
                                ir_bottom_kw...),
    V = FieldBoundaryConditions(south = GravityWaveRadiationBoundaryCondition((0, 0)),
                                north = GravityWaveRadiationBoundaryCondition((0, 0); target_transport = -ir_inflow)),   # −y: into the domain
    η = FieldBoundaryConditions(south = SurfaceWaveRadiationBoundaryCondition(), north = SurfaceWaveRadiationBoundaryCondition()))

ir_model = HydrostaticFreeSurfaceModel(ir_grid;
                                       free_surface = SplitExplicitFreeSurface(ir_grid; cfl = 0.7, fixed_Δt = ir_Δt),
                                       coriolis = ir_coriolis,
                                       closure = ir_closure,
                                       momentum_advection = ir_momentum_advection,
                                       tracers = (),
                                       buoyancy = nothing,
                                       boundary_conditions = ir_boundary_conditions)

@info "Model: $(summary(ir_coriolis)), ν = $ir_ν m² s⁻¹, $ir_walls coasts, Cd = $ir_Cd, advection $ir_advection, Δt = $(prettytime(ir_Δt))"

#####
##### Diagnostics: transports (transports.jl, same faces as the model's) and sea-level heads across the Archipelago
#####

# sections.toml's gateways and the Archipelago channels of patch 163 (analysis/archipelago.jl), positive into the Arctic
ir_gateways = ["bering_strait", "davis_strait", "fram_strait", "barents_sea_opening",
               "denmark_strait", "iceland_scotland", "north_sea"]
ir_channels = Dict("nares_strait"    => Dict("lon" => [-62.0, -72.0], "lat" => [80.6, 80.3]),
                   "jones_sound"     => Dict("lon" => [-84.0, -84.0], "lat" => [77.0, 75.7]),
                   "lancaster_sound" => Dict("lon" => [-88.0, -88.0], "lat" => [75.3, 73.0]))
ir_waypoints = merge(filter(p -> first(p) in ir_gateways, section_waypoints()), ir_channels)

# A channel closed on this grid crosses no open face: left out (NaN in the output) rather than stopping the run
ir_sections = []
for (name, waypoints) in sort(collect(ir_waypoints), by = first)
    try
        append!(ir_sections, gateway_sections(ir_grid, Dict("transports" => Dict("sections" => Dict(name => waypoints)))))
    catch err
        @warn "Section $name left out on this grid: $(sprint(showerror, err))"
    end
end
append!(ir_sections, boundary_sections(ir_grid))

ir_u, ir_v, _ = ir_model.velocities
ir_η = ir_model.free_surface.displacement
ir_transport_fields = section_transports(ir_grid, ir_u, ir_v, nothing, nothing, ir_sections)
ir_volume_fields = Dict(name => ir_transport_fields["$(name)_volume"] for (name, _, _) in ir_sections)
ir_section_names = vcat(ir_gateways, sort(collect(keys(ir_channels))), ["atlantic_boundary", "pacific_boundary"])

# Sea-level boxes of patch 163 (area-weighted mean η over the wet cells) and the heads they define
ir_boxes = Dict("lincoln_sea"   => ((-70.0, -45.0), (82.0, 84.0)),
                "beaufort_east" => ((-135.0, -122.0), (72.0, 75.0)),
                "baffin_north"  => ((-78.0, -62.0), (74.5, 77.0)))
ir_heads = [("nares", "lincoln_sea", "baffin_north", ["nares_strait"]),
            ("jones_lancaster", "beaufort_east", "baffin_north", ["jones_sound", "lancaster_sound"])]

ir_cpu_grid = on_architecture(CPU(), ir_grid)
ir_ccc = (Center(), Center(), Center())
ir_λ = [mod(λnode(i, j, 1, ir_cpu_grid, ir_ccc...) + 180, 360) - 180 for i in 1:ir_Nx, j in 1:ir_Ny]
ir_φ = [φnode(i, j, 1, ir_cpu_grid, ir_ccc...) for i in 1:ir_Nx, j in 1:ir_Ny]
ir_area = [ir_zb[i, j] < 0 ? Azᶜᶜᶜ(i, j, 1, ir_cpu_grid) : 0.0 for i in 1:ir_Nx, j in 1:ir_Ny]
ir_box_area = Dict(name => [(lon[1] ≤ ir_λ[i, j] ≤ lon[2]) & (lat[1] ≤ ir_φ[i, j] ≤ lat[2]) ? ir_area[i, j] : 0.0
                            for i in 1:ir_Nx, j in 1:ir_Ny] for (name, (lon, lat)) in ir_boxes)
for (name, A) in ir_box_area
    sum(A) > 0 || @warn "Sea-level box $name has no wet cell on this grid"
end

ir_columns = vcat(["day", "eta_mean_cm", "max_speed", "max_lon", "max_lat", "max_depth"], ir_section_names, ["head_$(first(h))_cm" for h in ir_heads])
ir_rows = Dict{String, Float64}[]
ir_csv = joinpath(ir_output_dir, "island_rule.csv")
open(io -> println(io, join(ir_columns, ",")), ir_csv, "w")

ir_area_mean(field_values, A) = sum(A) > 0 ? sum(A .* field_values) / sum(A) : NaN

function ir_record(sim)
    η = Array(interior(ir_η, :, :, 1))
    # Where the flow is fastest: the larger of |u| and |v| on each cell's west and south faces
    speed = max.(abs.(Array(interior(ir_u, 1:ir_Nx, 1:ir_Ny, 1))), abs.(Array(interior(ir_v, 1:ir_Nx, 1:ir_Ny, 1))))
    fastest = argmax(ifelse.(isnan.(speed), Inf, speed))
    row = Dict{String, Float64}("day" => sim.model.clock.time / day,
                                "eta_mean_cm" => 100 * ir_area_mean(η, ir_area),
                                "max_speed" => max(maximum(abs, ir_u), maximum(abs, ir_v)),
                                "max_lon" => ir_λ[fastest], "max_lat" => ir_φ[fastest], "max_depth" => -ir_zb[fastest])
    for name in ir_section_names
        row[name] = haskey(ir_volume_fields, name) ? first(Array(interior(compute!(ir_volume_fields[name])))) : NaN
    end
    for (head, upstream, downstream, _) in ir_heads
        row["head_$(head)_cm"] = 100 * (ir_area_mean(η, ir_box_area[upstream]) - ir_area_mean(η, ir_box_area[downstream]))
    end
    push!(ir_rows, row)
    open(io -> println(io, join([@sprintf("%.6g", row[c]) for c in ir_columns], ",")), ir_csv, "a")
    return nothing
end

ir_wall_clock = Ref(time_ns())
function ir_progress(sim)
    isempty(ir_rows) && return nothing
    r = last(ir_rows)
    @info @sprintf("day %5.1f: Bering %+.3f, Davis %+.3f, Fram + BSO %+.3f, Atlantic edge %+.3f Sv; max speed %.3f m/s at (%.1f°E, %.1f°N, %.0f m); wall %s",
                   r["day"], r["bering_strait"], r["davis_strait"], r["fram_strait"] + r["barents_sea_opening"],
                   r["atlantic_boundary"], r["max_speed"], r["max_lon"], r["max_lat"], r["max_depth"],
                   prettytime(1e-9 * (time_ns() - ir_wall_clock[])))
    ir_wall_clock[] = time_ns()
    return nothing
end

#####
##### Run
#####

ir_simulation = Simulation(ir_model; Δt = ir_Δt, stop_time = ir_stop_days * day)
add_callback!(ir_simulation, ir_record, TimeInterval(ir_sample_hours * hour))
add_callback!(ir_simulation, ir_progress, TimeInterval(ir_setting("time", "progress_days", 10) * day))
ir_start = time_ns()
run!(ir_simulation)
@info "Run done in $(prettytime(1e-9 * (time_ns() - ir_start)))"

#####
##### Summary: means over the last window and the one before (steadiness), against the paper and the island rule
#####

function ir_window_mean(column, from_day, to_day)
    values_in = [r[column] for r in ir_rows if from_day < r["day"] ≤ to_day]
    return isempty(values_in) ? NaN : sum(values_in) / length(values_in)
end

ir_end_day = ir_rows[end]["day"]
ir_last = Dict(c => ir_window_mean(c, ir_end_day - ir_window_days, ir_end_day) for c in ir_columns)
ir_previous = Dict(c => ir_window_mean(c, ir_end_day - 2ir_window_days, ir_end_day - ir_window_days) for c in ir_columns)

ir_west(m)    = -m["davis_strait"] / m["bering_strait"]
ir_east(m)    = -(m["fram_strait"] + m["barents_sea_opening"]) / m["bering_strait"]
ir_ridge(m)   = -(m["denmark_strait"] + m["iceland_scotland"] + m["north_sea"]) / m["bering_strait"]
ir_closure_residual(m) = m["bering_strait"] + m["davis_strait"] + m["fram_strait"] + m["barents_sea_opening"]

ir_summary_file = joinpath(ir_output_dir, "island_rule.md")
open(ir_summary_file, "w") do io
    println(io, "# Greenland island rule, Phase A: $ir_experiment\n")
    if ir_end_day < ir_stop_days - ir_sample_hours / 24
        last_finite = findlast(r -> isfinite(r["max_speed"]), ir_rows)
        println(io, @sprintf("**STOPPED EARLY at day %.2f of %d (NaN).** ", ir_end_day, ir_stop_days) *
                    (isnothing(last_finite) ? "No finite sample.\n" :
                     @sprintf("Last finite sample, day %.2f: max speed %.2f m/s at %.1f°E, %.1f°N, %.0f m deep. The tables below are not meaningful.\n",
                              ir_rows[last_finite]["day"], ir_rows[last_finite]["max_speed"], ir_rows[last_finite]["max_lon"],
                              ir_rows[last_finite]["max_lat"], ir_rows[last_finite]["max_depth"])))
    end
    println(io, @sprintf("Sea floor %s, ν = %g m² s⁻¹, %s coasts, Cd = %g, advection %s, Coriolis %s, %g km, %g days, Δt = %s. ",
                         ir_sea_floor, ir_ν, ir_walls, ir_Cd, ir_advection, ir_rotation, ir_spacing_km, ir_end_day,
                         prettytime(ir_Δt)) *
                "Means over the last $ir_window_days days and the $ir_window_days days before (Sv, positive into the Arctic).\n")

    println(io, "| Section | last | before |\n|---|---|---|")
    for name in ir_section_names
        println(io, @sprintf("| %s | %+.3f | %+.3f |", name, ir_last[name], ir_previous[name]))
    end
    for (head, upstream, downstream, channels) in ir_heads
        c = "head_$(head)_cm"
        println(io, @sprintf("| head %s → %s (cm) | %+.3f | %+.3f |", upstream, downstream, ir_last[c], ir_previous[c]))
    end

    println(io, "\n## Split of the Bering inflow\n")
    println(io, "| | last | before | paper (Table 2) |\n|---|---|---|---|")
    target(key) = haskey(ir_target, key) ? @sprintf("%.2f", ir_target[key]) : "—"
    println(io, @sprintf("| west of Greenland (−Davis) | %.3f | %.3f | %s |", ir_west(ir_last), ir_west(ir_previous), target("west")))
    println(io, @sprintf("| east (−(Fram + BSO)) | %.3f | %.3f | %s |", ir_east(ir_last), ir_east(ir_previous), target("east")))
    println(io, @sprintf("| east at the Greenland–Scotland Ridge | %.3f | %.3f | |", ir_ridge(ir_last), ir_ridge(ir_previous)))
    println(io, @sprintf("| Bering + Davis + Fram + BSO (Sv, 0 if steady and no leak) | %+.3f | %+.3f | |",
                         ir_closure_residual(ir_last), ir_closure_residual(ir_previous)))

    println(io, "\n## Island rule (their Eq. 3; f₁, f₂, f₃ at 80°N, 60°N, 69.5°N)\n")
    r_run = ir_effective_friction(ir_west(ir_last))
    ir_rotation == "sphere" &&
        println(io, @sprintf("- Effective R L/W of this run: %.3f f₁ (from its west fraction).", r_run / ir_f₁))
    if haskey(ir_target, "west")
        println(io, @sprintf("- Effective R L/W of their model in this case: %.3f f₁.", ir_effective_friction(ir_target["west"]) / ir_f₁))
    end
    println(io, @sprintf("- Island rule: %.2f west without friction, %.2f with R L/W = 0.2 f₁ (their Table 1).",
                         ir_rule_fraction(0), ir_rule_fraction(0.2ir_f₁)))
    println(io, @sprintf("- Steadiness: west fraction changed by %+.3f between the two windows.", ir_west(ir_last) - ir_west(ir_previous)))

    println(io, "\n## Channel resistance (head ÷ outflow, cm per Sv; compare with patch 163 on the hindcast)\n")
    for (head, upstream, downstream, channels) in ir_heads
        outflow = -sum(ir_last[c] for c in channels)
        println(io, @sprintf("- %s: head %+.3f cm, outflow %.3f Sv, %.2f cm/Sv", head, ir_last["head_$(head)_cm"], outflow,
                             ir_last["head_$(head)_cm"] / outflow))
    end
end
print(read(ir_summary_file, String))

#####
##### Final state and figure
#####

ir_η_final = Array(interior(ir_η, :, :, 1))
ir_U, ir_V = ir_model.free_surface.barotropic_velocities
jldsave(joinpath(ir_output_dir, "final_state.jld2"); η = ir_η_final, U = Array(interior(ir_U, :, :, 1)),
        V = Array(interior(ir_V, :, :, 1)), bottom = ir_zb, longitude = ir_λ, latitude = ir_φ, config = ir_config)

ir_map = ifelse.(ir_zb .< 0, 100 .* (ir_η_final .- ir_area_mean(ir_η_final, ir_area)), NaN)
ir_limit = max(maximum(abs, filter(isfinite, ir_map)), 1e-3)
ir_figure = Figure(size = (1200, 550))
ir_axis = Axis(ir_figure[1, 1]; title = "η − mean (cm), day $(round(Int, ir_end_day))", aspect = DataAspect(),
               xlabel = "i", ylabel = "j")
ir_heat = heatmap!(ir_axis, 1:ir_Nx, 1:ir_Ny, ir_map; colormap = :balance, colorrange = (-ir_limit, ir_limit), nan_color = :grey80)
Colorbar(ir_figure[1, 2], ir_heat)
ir_days_axis = Axis(ir_figure[1, 3]; title = ir_experiment, xlabel = "day", ylabel = "Sv (positive into the Arctic)")
ir_t = [r["day"] for r in ir_rows]
lines!(ir_days_axis, ir_t, [r["bering_strait"] for r in ir_rows]; label = "Bering")
lines!(ir_days_axis, ir_t, [r["davis_strait"] for r in ir_rows]; label = "Davis")
lines!(ir_days_axis, ir_t, [r["fram_strait"] + r["barents_sea_opening"] for r in ir_rows]; label = "Fram + BSO")
haskey(ir_target, "west") && hlines!(ir_days_axis, [-ir_target["west"]]; color = :black, linestyle = :dash, label = "paper, west")
axislegend(ir_days_axis; position = :rb)
save(joinpath(ir_output_dir, "island_rule.png"), ir_figure)
@info "Summary, figure and final state in $ir_output_dir"
