# ice_ekman_column.jl: wind → slab ice → ocean column. The ice is prognostic (pushed by the wind, dragged by the
# ocean), so the column *predicts* the ice speed; the earlier les_under_ice cases prescribe the drift.
# Derivation and expected numbers: ice_ekman/ice_ekman_note.pdf (15 Dec 2026). Python solvers for the steady problem:
# ice_ekman/ice_ekman.py (constant K) and ice_ekman/ice_obl.py (mixing length, drag from roughness z₀).
#
# Each case:
#   1. ocean column: HydrostaticFreeSurfaceModel, (Flat, Flat, Bounded), f-plane, the chosen closure;
#   2. ice: m dUᵢ/dt + i f m Uᵢ = τₐ − τᵢ, stepped semi-implicitly after every ocean step (callback);
#   3. τᵢ = ρw Cw |Uᵢ − U₁|(Uᵢ − U₁) against the top cell U₁, Cw fixed (5e-3) or from the log law
#      Cw = [κ / ln(z₁/z₀)]², z₁ = half the top cell (drag computed from roughness);
#   4. averages over the last two inertial periods: ice speed (% of wind) and turning, top-cell current, slip, u★,
#      and the error in the transport identity m Uᵢ/ρw + ∫U dz = −i τₐ/(ρw f) (holds for any closure and drag);
#   5. constant K only: the steady discrete solution of the same equations (Newton), which the column must match.
#
# Cases: 4 constant-K checks, then {CATKE, k-ε} × {4 m, 8 m, 1 m-top stretched} × {neutral, 20 m mixed layer over
# N² = 1e-4} × {Cw 5e-3, log law z₀ = 3 cm} × {Cₐ 1.63e-3, 0.8e-3} = 48 columns, 8 days each at Δt = 10 min.
# CPU only (the ice state is a mutable struct read by the boundary condition). Minutes in total. UNTESTED (written
# without Julia, 15 Dec): run the checks first.
#
# Writes output/ice_ekman_columns.md (one row per case, printed as it goes).
#
# NEMO's TKE closure: add :nemo to `closures` after loading Oceananigans' fjp/nemo-tke branch
# (NEMOTKEVerticalDiffusivity). The adapted CATKE (rotation cap) is not wired in yet.
#
# Mode "nemo" (21 Dec 2026): is our near-surface momentum under ice set by NEMO TKE's surface settings? 3-D: with
# z₀ = 3 cm the ice matches GLORYS and IABP on the 50-level grid (7.8 m top cell) but is 10 % faster on GLORYS's levels
# (0.99 m top cell), where the top metre moves ~2× GLORYS's (claude/under-ice-momentum-2026-12-21.md). Columns:
# {CATKE, k-ε, NEMO glorys12, NEMO glorys12 + under-ice ℓ₀, NEMO reference, NEMO reference + under-ice ℓ₀} ×
# {nz50, nz100, glorys50} × {drag :roy (z₀ 3 cm, layer mean over the top cell, as production), Cw 5.5e-3}, neutral,
# U₁₀ = 10 m/s, Cₐ 1.63e-3 (36 columns). "Under-ice ℓ₀": NEMO 4.2's nn_mxlice = 2, ℓ₀ = 2 h̄ᵢ (the column is fully
# ice-covered, so the open-water term drops): the surface mixing-length floor set to 2h = 3 m. Also written: the
# current (m/s) at 0.5, 2, 8 and 20 m (the cell holding that depth), averaged over the last two inertial periods.
# Prediction: CATKE and k-ε flat over the grids (±6 %, as 15 Dec); NEMO glorys12 faster on glorys50 than on nz50 by
# ~10 % (as in 3-D) with the 0.5 m current ~2× the 8 m one; with the under-ice ℓ₀ the NEMO columns flat like CATKE.
# Needs nemo_tke_presets.jl: start Julia in a PanArcticShenanigans (or panarctic-seaice) clone, which has it.
#     empty!(Base.ARGS); push!(Base.ARGS, "nemo")
#     @eval module IceEkmanNemo1; include("/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools/les_under_ice/ice_ekman_column.jl"); end
#   → output/ice_ekman_nemo.md (36 columns, a few minutes each at most)
#
# Mode "les" (21 Dec): the columns of les_slab_ice.jl's cases (48 columns), with the LES rows when the LES has run.
#     empty!(Base.ARGS); push!(Base.ARGS, "les")
#     @eval module IceEkmanLes1; include(".../les_under_ice/ice_ekman_column.jl"); end   → output/ice_ekman_les.md
#
# Run in a REPL from the PanArcticShenanigans clone's environment, as the other les_under_ice scripts:
#
#     empty!(ARGS); push!(ARGS, "check")        # the 4 constant-K checks only; empty!(ARGS) for all cases;
#                                               # push!(ARGS, "wind") for the wind sweep on nz50/nz100 (128 columns)
#     include("/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools/les_under_ice/ice_ekman_column.jl")

using Oceananigans
using Oceananigans.Units
using LinearAlgebra
using Printf
using Statistics
using JLD2

# Mode "nemo": NEMO's TKE closure and its presets, loaded at the top level (world age) from the active project
ekman_mode = isempty(ARGS) ? "all" : ARGS[1]
if ekman_mode in ("nemo", "les")
    ekman_presets = joinpath(dirname(Base.active_project()), "nemo_tke_presets.jl")
    isfile(ekman_presets) || error("$ekman_presets not found: start Julia in a PanArcticShenanigans clone (julia --project=.)")
    include(ekman_presets)
end

const ρₐ = 1.3
const ρw = 1025.0
const ρᵢ = 917.0
const κᵥ = 0.4          # von Kármán

#####
##### Slab ice (CPU only: the boundary condition reads this mutable struct)
#####

mutable struct SlabIce
    u :: Float64          # ice velocity
    v :: Float64
    m :: Float64          # ρᵢ h
    u₁₀ :: Float64        # 10 m wind
    v₁₀ :: Float64
    Ca :: Float64         # air–ice drag
    Cw :: Float64         # ice–ocean drag (fixed, or from the log law at construction)
    relative_wind :: Bool
end

wind_stress(ice) = begin
    wu = ice.relative_wind ? ice.u₁₀ - ice.u : ice.u₁₀
    wv = ice.relative_wind ? ice.v₁₀ - ice.v : ice.v₁₀
    s = sqrt(wu^2 + wv^2)
    ρₐ * ice.Ca * s * wu, ρₐ * ice.Ca * s * wv
end

# Oceananigans flux convention: a positive top flux removes momentum from the ocean.
# Stress on the ocean is +τᵢ (the ice pulls the water along), so the flux is −τᵢ/ρw.
@inline function ice_u_flux(i, j, grid, clock, fields, ice)
    @inbounds uₒ = fields.u[i, j, grid.Nz]
    @inbounds vₒ = fields.v[i, j, grid.Nz]
    Δu = ice.u - uₒ
    Δv = ice.v - vₒ
    return - ice.Cw * sqrt(Δu^2 + Δv^2) * Δu
end

@inline function ice_v_flux(i, j, grid, clock, fields, ice)
    @inbounds uₒ = fields.u[i, j, grid.Nz]
    @inbounds vₒ = fields.v[i, j, grid.Nz]
    Δu = ice.u - uₒ
    Δv = ice.v - vₒ
    return - ice.Cw * sqrt(Δu^2 + Δv^2) * Δv
end

# Semi-implicit ice step: Coriolis and the drag's linear part implicit, wind and |Δu| lagged.
#   m (Uⁿ⁺¹ − Uⁿ)/Δt + i f m Uⁿ⁺¹ = τₐ − ρw Cw |Δⁿ| (Uⁿ⁺¹ − U₁)
function step_ice!(ice, U₁::Complex, f, Δt)
    τax, τay = wind_stress(ice)
    τa = complex(τax, τay)
    Uⁿ = complex(ice.u, ice.v)
    r = ρw * ice.Cw * abs(Uⁿ - U₁)
    Uⁿ⁺¹ = (ice.m * Uⁿ + Δt * (τa + r * U₁)) / (ice.m + Δt * (im * f * ice.m + r))
    ice.u, ice.v = real(Uⁿ⁺¹), imag(Uⁿ⁺¹)
    return nothing
end

#####
##### Grids
#####

uniform_faces(Δz, H) = collect(range(-H, 0, length = round(Int, H/Δz) + 1))

# 1 m at the top, growing to `Δz_deep` by ~40 m (roughly GLORYS-like near the surface)
function stretched_faces(H; Δz_top = 1.0, Δz_deep = 8.0, growth = 1.12)
    z = [0.0]; Δ = Δz_top
    while z[end] > -H
        push!(z, z[end] - Δ)
        Δ = min(Δ * growth, Δz_deep)
    end
    z[end] = -H
    return reverse(z)
end

# The pan-Arctic model's grids (as column_faces in cases.jl): ExponentialDiscretization(Nz, −5000, 0; scale = 1250),
# cut at the column depth. nz50: top cell ≈ 8 m (production); nz100: ≈ 4 m.
function model_faces(Nz, H)
    g = RectilinearGrid(CPU(); size = Nz, z = ExponentialDiscretization(Nz, -5000, 0; scale = 1250),
                        topology = (Flat, Flat, Bounded))
    faces = collect(znodes(g, Face()))
    faces = faces[faces .> -H + 1e-6]
    length(faces) > 1 && faces[1] + H < 0.5 * (faces[2] - faces[1]) && (faces = faces[2:end])
    return vcat(-H, faces)
end

# GLORYS12's 50 levels (T-point depths, as cases.jl's glorys_centres), faces halfway between them: top cell 0.99 m
ekman_glorys_centres() = [0.494, 1.541, 2.646, 3.819, 5.078, 6.441, 7.930, 9.573, 11.405, 13.467, 15.810, 18.496,
                          21.599, 25.211, 29.445, 34.434, 40.344, 47.374, 55.764, 65.807, 77.854, 92.326, 109.729,
                          130.666, 155.851, 186.126, 222.475, 266.040, 318.127]
function glorys_faces(H)
    zc = ekman_glorys_centres()
    faces = sort(-vcat(0.0, (zc[1:end-1] .+ zc[2:end]) ./ 2))
    faces = faces[faces .> -H + 1e-6]
    length(faces) > 1 && faces[1] + H < 0.5 * (faces[2] - faces[1]) && (faces = faces[2:end])
    return vcat(-H, faces)
end

column_grid_faces(c) = c.grid == :glorys50 ? glorys_faces(c.H) :
                       c.grid == :uniform ? uniform_faces(c.Δz, c.H) :
                       c.grid == :stretched ? stretched_faces(c.H) :
                       c.grid == :nz50 ? model_faces(50, c.H) :
                       c.grid == :nz100 ? model_faces(100, c.H) : error("unknown grid $(c.grid)")

#####
##### Closures (edit to match les_under_ice)
#####

# NEMO's TKE closure from a preset of nemo_tke_presets.jl, with the surface mixing-length floor ℓ₀ᵐⁱⁿ optionally replaced
# (NEMO 4.2's under-ice length, nn_mxlice = 2: 2 h̄ᵢ under full ice cover)
function ekman_nemo_closure(preset_name; ℓ₀ᵐⁱⁿ = nothing)
    TKE = Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities
    preset = nemo_tke_preset(preset_name)          # from nemo_tke_presets.jl, included above in this module
    mixing_length = isnothing(ℓ₀ᵐⁱⁿ) ? preset.mixing_length : merge(preset.mixing_length, (; ℓ₀ᵐⁱⁿ = Float64(ℓ₀ᵐⁱⁿ)))
    stability_function = TKE.CriticalRichardsonStabilityFunction(; preset.stability_function...)
    mixing_length = TKE.GradientLimitedMixingLength(; mixing_length..., stability_function)
    turbulent_kinetic_energy_equation = TKE.FixedSurfaceTKEEquation(; preset.tke_equation...)
    return TKE.CATKEVerticalDiffusivity(; mixing_length, turbulent_kinetic_energy_equation, minimum_tke = preset.minimum_tke)
end

function closure_from(name; K = 0.01, h = 1.5)
    name == :nemo_glorys12      && return ekman_nemo_closure("glorys12")
    name == :nemo_glorys12_ice  && return ekman_nemo_closure("glorys12"; ℓ₀ᵐⁱⁿ = 2h)
    name == :nemo_reference     && return ekman_nemo_closure("reference")
    name == :nemo_reference_ice && return ekman_nemo_closure("reference"; ℓ₀ᵐⁱⁿ = 2h)
    # vertically implicit: K Δt/Δz² = 6 at Δz = 1 m, Δt = 10 min (explicit blew up, 15 Dec)
    name == :constant && return VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), ν = K, κ = K)
    name == :catke    && return CATKEVerticalDiffusivity()
    name == :keps     && return TKEDissipationVerticalDiffusivity()
    if name == :nemo
        isdefined(Main, :NEMOTKEVerticalDiffusivity) ||
            error("load NEMOTKEVerticalDiffusivity (branch fjp/nemo-tke) before running :nemo cases")
        return Main.NEMOTKEVerticalDiffusivity()
    end
    error("unknown closure $name")
end

# (closure tracers are added by the model itself; see column_model.jl)

#####
##### One case
#####

Base.@kwdef struct EkmanCase
    name :: String
    closure :: Symbol = :constant
    K :: Float64 = 0.01                 # only for :constant
    grid :: Symbol = :uniform           # :uniform, :stretched (1 m top), :nz50, :nz100 (pan-Arctic grids)
    Δz :: Float64 = 4.0                 # uniform spacing
    H :: Float64 = 200.0
    f :: Float64 = 1.4e-4
    U₁₀ :: Float64 = 10.0
    Ca :: Float64 = 1.63e-3
    drag :: Symbol = :fixed             # :fixed or :loglaw
    Cw :: Float64 = 5e-3
    z₀ :: Float64 = 0.01                # under-ice roughness for :loglaw
    h :: Float64 = 1.5                  # ice thickness
    N² :: Float64 = 0.0                 # below the mixed layer
    mixed_layer :: Float64 = 0.0        # depth of an initial mixed layer (0 = uniform N²)
    relative_wind :: Bool = false
    Jb :: Float64 = 0.0                 # surface buoyancy flux, positive upward (a loss: brine)
    Δt :: Float64 = 10minutes
    days :: Float64 = 8
end

# Cw: fixed; :loglaw, the point log law at half the top cell; :roy, the log law averaged over the top cell (Roy et al.
# 2015 eq. 6 = CICE/Icepack calc_dragio = the 3-D model's [sea_ice] ice_ocean_roughness, patch 321)
function ekman_drag_coefficient(c, H)
    c.drag == :loglaw && return (κᵥ / log(H / 2 / c.z₀))^2
    c.drag == :roy    && return (κᵥ * (H - c.z₀) / (H * log(H / c.z₀) - H + c.z₀))^2
    return c.Cw
end

function run_ekman_case(c::EkmanCase)
    faces = column_grid_faces(c)
    grid = RectilinearGrid(CPU(); size = length(faces) - 1, z = faces, topology = (Flat, Flat, Bounded))
    Δz_top = faces[end] - faces[end-1]
    z₁ = Δz_top / 2

    Cw = ekman_drag_coefficient(c, Δz_top)
    c.drag == :loglaw && z₁ < 10c.z₀ && @warn "$(c.name): first point only $(z₁/c.z₀) z₀ from the ice"

    ice = SlabIce(0.0, 0.0, ρᵢ * c.h, c.U₁₀, 0.0, c.Ca, Cw, c.relative_wind)

    u_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(ice_u_flux, discrete_form = true, parameters = ice))
    v_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(ice_v_flux, discrete_form = true, parameters = ice))

    b_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(c.Jb), bottom = GradientBoundaryCondition(c.N²))
    # As column_model.jl: grid positional; CATKE / k-ε add their own tracers (e, ϵ), so only :b here
    model = HydrostaticFreeSurfaceModel(grid; coriolis = FPlane(f = c.f), buoyancy = BuoyancyTracer(), tracers = :b,
                                        closure = closure_from(c.closure; K = c.K, h = c.h),
                                        boundary_conditions = (u = u_bcs, v = v_bcs, b = b_bcs))

    bᵢ(z) = c.N² * min(z + c.mixed_layer, 0)
    set!(model, b = bᵢ)
    :e in keys(model.tracers) && set!(model, e = 1e-6)
    :ϵ in keys(model.tracers) && set!(model, ϵ = 1e-9)

    simulation = Simulation(model; Δt = c.Δt, stop_time = c.days * day)

    # ice step after every ocean step, against the current top-cell velocity
    function ice_callback(sim)
        U₁ = complex(sim.model.velocities.u[1, 1, grid.Nz], sim.model.velocities.v[1, 1, grid.Nz])
        step_ice!(ice, U₁, c.f, sim.Δt)
    end
    add_callback!(simulation, ice_callback, IterationInterval(1))

    # record the last two inertial periods
    T_inertial = 2π / c.f
    rec = (t = Float64[], Uᵢ = ComplexF64[], U₁ = ComplexF64[], M = ComplexF64[], U = zeros(ComplexF64, grid.Nz))
    Δzᶜ = [faces[k+1] - faces[k] for k in 1:grid.Nz]
    function record(sim)
        sim.model.clock.time < c.days * day - 2T_inertial && return nothing
        u = interior(sim.model.velocities.u, 1, 1, :)
        v = interior(sim.model.velocities.v, 1, 1, :)
        U = complex.(u, v)
        push!(rec.t, sim.model.clock.time)
        push!(rec.Uᵢ, complex(ice.u, ice.v))
        push!(rec.U₁, U[end])
        push!(rec.M, ice.m * complex(ice.u, ice.v) / ρw + sum(U .* Δzᶜ))
        rec.U .+= U
        return nothing
    end
    add_callback!(simulation, record, IterationInterval(1))

    run!(simulation)

    Uᵢ = mean(rec.Uᵢ); U₁ = mean(rec.U₁); M = mean(rec.M)
    τax, τay = wind_stress(ice)
    M_ekman = -im * complex(τax, τay) / (ρw * c.f)        # −i τₐ / (ρw f), per unit ρw
    slip = Uᵢ - U₁
    τᵢ = ρw * Cw * abs(slip)^2
    Ū = rec.U ./ length(rec.t)
    # the current in the cell holding each depth (faces ascending, the top cell last)
    at_depth(d) = Ū[findfirst(k -> faces[k] <= -d < faces[k+1], 1:grid.Nz)]
    currents = map(at_depth, (0.5, 2.0, 8.0, 20.0))
    return (; c, Cw, z₁, Uᵢ, U₁, slip, u★ = sqrt(τᵢ / ρw), transport_error = abs(M - M_ekman) / abs(M_ekman), currents)
end

#####
##### Steady discrete solution for constant K (no time stepping), for the code check
#####

function steady_constant_K(c::EkmanCase)
    faces = column_grid_faces(c)
    N = length(faces) - 1
    zc = [(faces[k] + faces[k+1]) / 2 for k in 1:N]
    Δz = [faces[k+1] - faces[k] for k in 1:N]
    A = zeros(ComplexF64, N, N)                          # k = N is the top cell
    for k in 1:N
        A[k, k] += im * c.f * Δz[k]
        if k < N; g = c.K / (zc[k+1] - zc[k]); A[k, k] += g; A[k, k+1] -= g; end
        if k > 1; g = c.K / (zc[k] - zc[k-1]); A[k, k] += g; A[k, k-1] -= g; end
    end
    e = zeros(ComplexF64, N); e[N] = 1
    G = A \ e                                            # response to a unit kinematic stress at the top
    Cw = ekman_drag_coefficient(c, faces[end] - faces[end-1])
    m = ρᵢ * c.h
    τa = ρₐ * c.Ca * c.U₁₀^2                            # absolute wind along x
    function residual(x)
        Uᵢ = complex(x[1], x[2]); τ = complex(x[3], x[4])
        Δ = Uᵢ - τ / ρw * G[N]
        r₁ = (im * c.f * m * Uᵢ - (τa - τ)) / τa
        r₂ = (τ - ρw * Cw * abs(Δ) * Δ) / τa
        return [real(r₁), imag(r₁), real(r₂), imag(r₂)]
    end
    x = [0.02c.U₁₀, -0.01c.U₁₀, τa, 0.0]
    for it in 1:100                                      # Newton with a finite-difference Jacobian
        r = residual(x)
        norm(r) < 1e-12 && break
        J = zeros(4, 4)
        for j in 1:4
            δ = 1e-7 * max(abs(x[j]), 1e-3)
            xp = copy(x); xp[j] += δ
            J[:, j] = (residual(xp) - r) / δ
        end
        x -= J \ r
    end
    Uᵢ = complex(x[1], x[2]); τ = complex(x[3], x[4])
    return (; Uᵢ, U₁ = τ / ρw * G[N])
end

#####
##### Cases
#####

turning(U) = -rad2deg(angle(U))        # degrees to the right of the wind (+x)
pct(U, c) = 100 * abs(U) / c.U₁₀

# Expected (steady discrete solution, Python cross-check, 15 Dec): ice % of wind and turning
#   K 0.01, Δz 1: 3.07 %, 36°;  K 0.01, Δz 4: 2.85 %, 36°;  K 0.003, Δz 4: 3.21 %, 46°;  half stress, Δz 4: 1.75 %.
# The time-stepped column should agree to ~1 % and the transport error should be ≲ 1e-2.
ekman_checks = [EkmanCase(name = "check K=0.01 Δz=1",  closure = :constant, K = 0.01, Δz = 1.0),
          EkmanCase(name = "check K=0.01 Δz=4",  closure = :constant, K = 0.01, Δz = 4.0),
          EkmanCase(name = "check K=0.003 Δz=4", closure = :constant, K = 0.003, Δz = 4.0),
          EkmanCase(name = "check K=0.01 Δz=4 half stress", closure = :constant, K = 0.01, Δz = 4.0, Ca = 0.8e-3)]

ekman_closures = [:catke, :keps]                              # add :nemo once fjp/nemo-tke is loaded
ekman_grids = [(:uniform, 4.0, "4 m"), (:uniform, 8.0, "8 m"), (:stretched, 1.0, "1 m top")]
ekman_stratifications = [(0.0, 0.0, "neutral"), (1e-4, 20.0, "20 m ML, N²=1e-4")]

ekman_science = EkmanCase[]
for cl in ekman_closures, (g, Δz, gname) in ekman_grids, (N², ml, sname) in ekman_stratifications
    for (drag, dname) in ((:fixed, "Cw 5e-3"), (:loglaw, "z₀ 3 cm"))
        for Ca in (1.63e-3, 0.8e-3)
            push!(ekman_science, EkmanCase(name = "$cl, $gname, $sname, $dname, Ca $(Ca)", closure = cl,
                                grid = g, Δz = Δz, N² = N², mixed_layer = ml,
                                drag = drag, z₀ = 0.03, Ca = Ca))
        end
    end
end

# Wind sweep (15 Dec, evening): does one roughness z₀ give a consistent ice speed at every wind, on the production
# grids? Neutral; CATKE and k-ε; nz50 and nz100; fixed Cw 5e-3 and log law z₀ = 1, 3, 6 cm; full and half stress.
ekman_wind = EkmanCase[]
for U in (5.0, 10.0, 15.0, 20.0), cl in ekman_closures, g in (:nz50, :nz100)
    for (drag, z₀, dname) in ((:fixed, 0.03, "Cw 5e-3"), (:loglaw, 0.01, "z₀ 1 cm"), (:loglaw, 0.03, "z₀ 3 cm"),
                              (:loglaw, 0.06, "z₀ 6 cm"))
        for Ca in (1.63e-3, 0.8e-3)
            push!(ekman_wind, EkmanCase(name = "U $(Int(U)), $cl, $g, $dname, Ca $(Ca)", closure = cl, grid = g,
                                        U₁₀ = U, drag = drag, z₀ = z₀, Ca = Ca))
        end
    end
end

# Mode "nemo" (21 Dec): closures × production / GLORYS grids × drag, neutral, U₁₀ = 10 m/s, full stress
ekman_nemo = EkmanCase[]
for cl in (:catke, :keps, :nemo_glorys12, :nemo_glorys12_ice, :nemo_reference, :nemo_reference_ice),
    g in (:nz50, :nz100, :glorys50)
    for (drag, dname) in ((:roy, "z₀ 3 cm (layer mean)"), (:fixed, "Cw 5.5e-3"))
        push!(ekman_nemo, EkmanCase(name = "$cl, $g, $dname", closure = cl, grid = g, drag = drag, z₀ = 0.03, Cw = 5.5e-3))
    end
end

# Mode "les" (21 Dec): the columns of les_slab_ice.jl's two cases (20 m mixed layer over N² 1e-4, 128 m deep, z₀ 3 cm
# averaged over the top cell; with and without brine Jb 9.7e-8), every scheme on 1 m, nz50, nz100 and glorys50; the
# LES rows are added from output/<case>_les_ice.jld2 and _les.jld2 when they exist (rerun this mode after the LES).
ekman_les_names = ("slab_ice_ml20" => 0.0, "slab_ice_ml20_brine" => 9.7e-8)
ekman_les = EkmanCase[]
for (les_name, Jb) in ekman_les_names,
    cl in (:catke, :keps, :nemo_glorys12, :nemo_glorys12_ice, :nemo_reference, :nemo_reference_ice),
    (g, Δz) in ((:uniform, 1.0), (:nz50, 4.0), (:nz100, 4.0), (:glorys50, 4.0))
    push!(ekman_les, EkmanCase(name = "$les_name, $cl, $(g == :uniform ? "1 m" : g)", closure = cl, grid = g, Δz = Δz,
                               H = 128.0, drag = :roy, z₀ = 0.03, N² = 1e-4, mixed_layer = 20.0, Jb = Jb))
end

# The LES's row for a case: ice % of wind and turning, and the current at the depths, over the last two inertial
# periods (as the columns); nothing if the LES has not been run
function ekman_les_row(les_name; f = 1.4e-4, U₁₀ = 10.0)
    ice_file = joinpath(@__DIR__, "output", les_name * "_les_ice.jld2")
    avg_file = joinpath(@__DIR__, "output", les_name * "_les.jld2")
    (isfile(ice_file) && isfile(avg_file)) || return nothing
    t, uᵢ, vᵢ = jldopen(file -> (file["t"], file["uᵢ"], file["vᵢ"]), ice_file)
    window = t .≥ t[end] - 2 * 2π / f
    Uᵢ = mean(complex.(uᵢ[window], vᵢ[window]))
    U, V = FieldTimeSeries(avg_file, "u"), FieldTimeSeries(avg_file, "v")
    saves = findall(τ -> τ ≥ U.times[end] - 2 * 2π / f, U.times)
    profile = mean(complex.(vec(Array(interior(U[n], 1, 1, :))), vec(Array(interior(V[n], 1, 1, :)))) for n in saves)
    zf = collect(znodes(U.grid, Face()))
    at(d) = abs(profile[findfirst(k -> zf[k] <= -d < zf[k+1], 1:length(zf)-1)])
    return @sprintf("| **LES %s** (1 m, %.1f days) | 1.0 | %.2e | %.2f | %.0f° | %.3f | | | | | %.3f / %.3f / %.3f / %.3f |",
                    les_name, t[end] / 86400, jldopen(file -> file["Cw"], ice_file), 100abs(Uᵢ) / U₁₀, -rad2deg(angle(Uᵢ)),
                    at(0.5), at(0.5), at(2.0), at(8.0), at(20.0))
end

mode = ekman_mode          # "check", "wind", "nemo", "les", or all (checks + grid/stratification set)
empty!(ARGS)
ekman_cases = mode == "check" ? ekman_checks : mode == "wind" ? ekman_wind : mode == "nemo" ? ekman_nemo :
              mode == "les" ? ekman_les : vcat(ekman_checks, ekman_science)

output_file = joinpath(mkpath(joinpath(@__DIR__, "output")),
                       mode == "wind" ? "ice_ekman_wind.md" : mode == "nemo" ? "ice_ekman_nemo.md" :
                       mode == "les" ? "ice_ekman_les.md" : "ice_ekman_columns.md")
open(output_file, "w") do io
    println(io, "# Wind → slab ice → ocean column ($(length(ekman_cases)) cases)\n")
    println(io, "U₁₀ = 10 m/s along x unless named, h = 1.5 m, f = 1.4e-4, Δt = 10 min, averages over the last 2 inertial periods.\n")
    println(io, "| case | top cell (m) | Cw | ice % wind | ice turning | top-cell current (m/s) | slip (m/s) | u★ | transport err | steady (const K): ice %, turning | current at 0.5 / 2 / 8 / 20 m (m/s) |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
    if mode == "les"
        for (les_name, _) in ekman_les_names
            row = ekman_les_row(les_name)
            row === nothing ? println(io, "| LES $les_name: not run yet | | | | | | | | | | |") : println(io, row)
        end
        flush(io)
    end
    for c in ekman_cases
        @info "Running $(c.name)"
        r = run_ekman_case(c)
        steady = c.closure == :constant ? (s = steady_constant_K(c); @sprintf("%.2f, %.0f°", pct(s.Uᵢ, c), turning(s.Uᵢ))) : ""
        line = @sprintf("| %s | %.1f | %.2e | %.2f | %.0f° | %.3f | %.3f | %.4f | %.1e | %s | %.3f / %.3f / %.3f / %.3f |",
                        c.name, 2r.z₁, r.Cw, pct(r.Uᵢ, c), turning(r.Uᵢ), abs(r.U₁), abs(r.slip), r.u★,
                        r.transport_error, steady, abs.(r.currents)...)
        println(io, line); flush(io)
        println(line)
    end
end

@info "Wrote $output_file"
