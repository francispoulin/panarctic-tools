# les_slab_ice.jl: LES with prognostic slab ice: wind → ice → ocean, the referee for the ice speed (21 Dec 2026).
#
# Why: the slab-ice columns (ice_ekman_column.jl) give ice speeds that depend on the mixing scheme and the top cell
# (our NEMO glorys12 preset speeds up on thin cells; NEMO 4.2's under-ice mixing length removes that); the
# prescribed-drift LES (ice_drag_velocity.jl) tested the shape of the boundary layer but not the ice speed. Here the ice
# is free, as in the columns: the LES says how fast the ice should go for a given wind, roughness and stratification.
# Notes: claude/under-ice-momentum-2026-12-21.md.
#
# Set-up, the same as ice_ekman_column.jl mode "les" (so the columns compare row for row):
#   ocean    NonhydrostaticModel, WENO(order = 9) implicit LES (as les.jl), 256 × 256 × 128 m at 1 m (8.4 million
#            cells), horizontally periodic, f = 1.4e-4, buoyancy tracer: a 20 m mixed layer over N² = 1e-4, a sponge
#            over the bottom tenth; optional surface buoyancy loss (brine)
#   ice      uniform slab, h = 1.5 m (m = ρᵢ h): m dUᵢ/dt + i f m Uᵢ = τₐ − τᵢ, τₐ = ρₐ Cₐ U₁₀² along x (U₁₀ = 10 m/s,
#            Cₐ 1.63e-3); stepped semi-implicitly after every LES step (Coriolis and the drag's linear part implicit)
#   drag     each surface cell: τ/ρw = Cw |Uᵢ − u₁| (Uᵢ − u₁) against its own top-cell velocity, Cw from roughness
#            z₀ = 3 cm averaged over the top cell (Roy et al. 2015, as the 3-D model and the columns' :roy):
#            Cw = 2.31e-2 for the 1 m cell; τᵢ is the area mean of the local stresses
# Cases:
#   slab_ice_ml20         no surface buoyancy flux (rung 3 with free ice)
#   slab_ice_ml20_brine   brine of 5 cm/day ice growth, as a buoyancy loss Jb = g β Js ≈ 9.7e-8 m² s⁻³
#                         (β 7.6e-4 (g/kg)⁻¹, Js 1.3e-5 g/kg m/s: arctic_brine_convection's salt flux)
# 8 days; the last two inertial periods are what the columns are compared with.
#
# Writes output/<case>_les.jld2 (horizontal averages of b, u, v and their fluxes every 10 minutes, as les.jl) and
# output/<case>_les_ice.jld2 (t, ice velocity, area-mean ice–ocean stress, every step; rewritten every 10 minutes).
# On a GPU, in a fresh Julia started in a clone with Oceananigans and CUDA (panarctic-seaice):
#     using CUDA; CUDA.device!(3)
#     empty!(ARGS); push!(ARGS, "slab_ice_ml20")
#     include("/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools/les_under_ice/les_slab_ice.jl")
# A second argument "small" runs 128 × 128 × 64 cells at 2 m (a quick check of the set-up).
# UNTESTED (written without Julia, 21 Dec).

using Oceananigans, Oceananigans.Units
using CUDA, JLD2, Printf, Random, Statistics
using Oceananigans.Architectures: on_architecture

include(joinpath(@__DIR__, "cases.jl"))      # output_folder()

slab_case_name = isempty(ARGS) ? "slab_ice_ml20" : ARGS[1]
slab_case_name in ("slab_ice_ml20", "slab_ice_ml20_brine") ||
    error("case must be slab_ice_ml20 or slab_ice_ml20_brine, not $slab_case_name")
slab_small = length(ARGS) ≥ 2 && ARGS[2] == "small"

# Physical constants and the case (the same values as ice_ekman_column.jl)
const slab_ρₐ, slab_ρw, slab_ρᵢ, slab_κ = 1.3, 1025.0, 917.0, 0.4
slab = (f = 1.4e-4, U₁₀ = 10.0, Cₐ = 1.63e-3, h = 1.5, z₀ = 0.03, N² = 1e-4, mixed_layer = 20.0,
        Jb = slab_case_name == "slab_ice_ml20_brine" ? 9.7e-8 : 0.0, days = 8.0)

slab_Δ  = slab_small ? 2.0 : 1.0
slab_Lh = slab_small ? 256.0 : 256.0
slab_Lz = 128.0
slab_arch = CUDA.functional() ? GPU() : CPU()
slab_grid = RectilinearGrid(slab_arch; size = (round(Int, slab_Lh / slab_Δ), round(Int, slab_Lh / slab_Δ), round(Int, slab_Lz / slab_Δ)),
                            x = (0, slab_Lh), y = (0, slab_Lh), z = (-slab_Lz, 0), halo = (5, 5, 5),
                            topology = (Periodic, Periodic, Bounded))

# Drag from roughness, averaged over the top cell (Roy et al. 2015 eq. 6; the 3-D model's ice_ocean_drag.jl)
slab_Cw(H, z₀) = (slab_κ * (H - z₀) / (H * log(H / z₀) - H + z₀))^2
slab_Cw_top = slab_Cw(slab_Δ, slab.z₀)

# The ice velocity lives in a 2-vector on the architecture, read by the boundary conditions' kernels
slab_ice_state = on_architecture(slab_arch, zeros(2))

using Oceananigans.Operators: ℑxyᶠᶜᵃ, ℑxyᶜᶠᵃ
@inline function slab_drag_u(i, j, grid, clock, fields, p)
    k = grid.Nz
    Δu = @inbounds(p.state[1]) - @inbounds(fields.u[i, j, k])
    Δv = @inbounds(p.state[2]) - ℑxyᶠᶜᵃ(i, j, k, grid, fields.v)
    return -p.Cw * sqrt(Δu^2 + Δv^2) * Δu
end
@inline function slab_drag_v(i, j, grid, clock, fields, p)
    k = grid.Nz
    Δu = @inbounds(p.state[1]) - ℑxyᶜᶠᵃ(i, j, k, grid, fields.u)
    Δv = @inbounds(p.state[2]) - @inbounds(fields.v[i, j, k])
    return -p.Cw * sqrt(Δu^2 + Δv^2) * Δv
end
slab_p = (; state = slab_ice_state, Cw = slab_Cw_top)
slab_momentum_bcs = (u = FieldBoundaryConditions(top = FluxBoundaryCondition(slab_drag_u, discrete_form = true, parameters = slab_p)),
                     v = FieldBoundaryConditions(top = FluxBoundaryCondition(slab_drag_v, discrete_form = true, parameters = slab_p)))
slab_b_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(slab.Jb), bottom = GradientBoundaryCondition(slab.N²))

# Sponge over the bottom tenth, relaxing to the initial (linear) profile there (as les.jl)
slab_mask   = GaussianMask{:z}(center = -slab_Lz, width = slab_Lz / 10)
slab_sponge = Relaxation(rate = 4 / hour, mask = slab_mask)
slab_b_target = LinearTarget{:z}(intercept = slab.N² * slab.mixed_layer, gradient = slab.N²)   # b = N² (z + ML) below the ML
slab_b_sponge = Relaxation(rate = 4 / hour, mask = slab_mask, target = slab_b_target)

slab_model = NonhydrostaticModel(slab_grid; coriolis = FPlane(f = slab.f), advection = WENO(order = 9),
                                 tracers = :b, buoyancy = BuoyancyTracer(),
                                 forcing = (u = slab_sponge, v = slab_sponge, w = slab_sponge, b = slab_b_sponge),
                                 boundary_conditions = (u = slab_momentum_bcs.u, v = slab_momentum_bcs.v, b = slab_b_bcs))

Random.seed!(1234)
slab_noise(z) = randn() * exp(z / 4)
set!(slab_model, b = (x, y, z) -> slab.N² * min(z + slab.mixed_layer, 0) + 2.56e-5 * slab_noise(z),
                 u = (x, y, z) -> 1e-4 * slab_noise(z), w = (x, y, z) -> 1e-4 * slab_noise(z))

slab_simulation = Simulation(slab_model; Δt = 1.0, stop_time = slab.days * day)
conjure_time_step_wizard!(slab_simulation; cfl = 0.7, max_Δt = 30.0)

# The ice: semi-implicit step after every LES step, against the area-mean stress of the current top layer.
# Kinematic stress on the ice per unit ρw: τ = mean(Cw |Δ| Δ) = λ Uᵢ − mean(Cw |Δ| u₁), λ = mean(Cw |Δ|), Δ = Uᵢ − u₁.
slab_ice = (U = Ref(0.0im), m = slab_ρᵢ * slab.h, τₐ = slab_ρₐ * slab.Cₐ * slab.U₁₀^2)
slab_record = (t = Float64[], Uᵢ = ComplexF64[], τ = ComplexF64[])
slab_Nx, slab_Ny, slab_Nz = size(slab_grid)

function slab_top_layer(model)
    u = Array(interior(model.velocities.u, :, :, slab_Nz))
    v = Array(interior(model.velocities.v, :, :, slab_Nz))
    # to cell centres (periodic in x and y)
    uc = (u .+ circshift(u, (-1, 0))) ./ 2
    vc = (v .+ circshift(v, (0, -1))) ./ 2
    return complex.(uc, vc)
end

function slab_step_ice!(sim)
    U₁ = slab_top_layer(sim.model)
    Uᵢ = slab_ice.U[]
    s = slab_Cw_top .* abs.(Uᵢ .- U₁)                # Cw |Δ| per cell (lagged)
    λ = mean(s)
    λU₁ = mean(s .* U₁)
    Δt = sim.Δt
    m = slab_ice.m
    # m (Uⁿ⁺¹ − Uⁿ)/Δt + i f m Uⁿ⁺¹ = τₐ − ρw (λ Uⁿ⁺¹ − λU₁)
    Uᵢ = (m * Uᵢ / Δt + slab_ice.τₐ + slab_ρw * λU₁) / (m / Δt + im * slab.f * m + slab_ρw * λ)
    slab_ice.U[] = Uᵢ
    copyto!(slab_ice_state, [real(Uᵢ), imag(Uᵢ)])
    push!(slab_record.t, sim.model.clock.time)
    push!(slab_record.Uᵢ, Uᵢ)
    push!(slab_record.τ, λ * Uᵢ - λU₁)
    return nothing
end
add_callback!(slab_simulation, slab_step_ice!, IterationInterval(1))

slab_ice_file = joinpath(output_folder(), slab_case_name * (slab_small ? "_small" : "") * "_les_ice.jld2")
function slab_save_ice(sim)
    jldsave(slab_ice_file; t = slab_record.t, uᵢ = real.(slab_record.Uᵢ), vᵢ = imag.(slab_record.Uᵢ),
            τx = real.(slab_record.τ), τy = imag.(slab_record.τ), Cw = slab_Cw_top, case = string(slab_case_name),
            f = slab.f, U₁₀ = slab.U₁₀, Cₐ = slab.Cₐ, h = slab.h, z₀ = slab.z₀, Δ = slab_Δ)
    return nothing
end
add_callback!(slab_simulation, slab_save_ice, TimeInterval(10minutes))

slab_wall = Ref(time_ns())
function slab_progress(sim)
    Uᵢ = slab_ice.U[]
    @info @sprintf("%s: t = %s, Δt = %s, ice %.3f m/s (%.2f %% of wind, %.0f° right), max|w| = %.2e, wall %s",
                   slab_case_name, prettytime(sim), prettytime(sim.Δt), abs(Uᵢ), 100abs(Uᵢ) / slab.U₁₀,
                   -rad2deg(angle(Uᵢ)), maximum(abs, sim.model.velocities.w), prettytime(1e-9 * (time_ns() - slab_wall[])))
    return nothing
end
add_callback!(slab_simulation, slab_progress, IterationInterval(500))

slab_u, slab_v, slab_w = slab_model.velocities
slab_b = slab_model.tracers.b
slab_averages = (; b = Average(slab_b, dims = (1, 2)), wb = Average(slab_w * slab_b, dims = (1, 2)),
                   u = Average(slab_u, dims = (1, 2)), v = Average(slab_v, dims = (1, 2)),
                   wu = Average(slab_w * slab_u, dims = (1, 2)), wv = Average(slab_w * slab_v, dims = (1, 2)))
slab_file = joinpath(output_folder(), slab_case_name * (slab_small ? "_small" : "") * "_les.jld2")
slab_simulation.output_writers[:averages] = JLD2Writer(slab_model, slab_averages; filename = slab_file,
                                                       schedule = TimeInterval(10minutes), overwrite_files = true)

@info @sprintf("Slab-ice LES %s on %s: %s cells of %.0f m, Cw %.3e (z₀ %.0f cm over the top cell), Jb %.1e; output %s and %s",
               slab_case_name, slab_arch isa GPU ? "GPU" : "CPU", string(size(slab_grid)), slab_Δ, slab_Cw_top,
               100slab.z₀, slab.Jb, slab_file, slab_ice_file)
run!(slab_simulation)
slab_save_ice(slab_simulation)
@info "Done: $slab_file, $slab_ice_file"
