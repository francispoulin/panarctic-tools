# Momentum consistency of the vector-invariant kinetic energy gradient where bottom cells change thickness (patch 140).
#
#   julia --project=<environment with Oceananigans on the patch-140 branch> ke_area_checks.jl
#
# Frozen states, no time stepping, CPU, about a minute. One periodic channel (32 × 8 × 8, 1000 km × 250 km × 10 km),
# three bottoms, all inside the bottom level so that no u-face is closed:
#   whole        : flat bottom at −10 km (no immersed boundary)
#   smooth cells : partial bottom cells, wet fraction 0.2–0.8 varying as sin(2πx/L)
#   random cells : partial bottom cells, wet fraction 0.2–0.8 at random from column to column (thin next to thick)
# and a velocity that varies in x and z: u = (0.1 + 0.05 sin(2πx/L)) (1 + cos(πz/H) / 2), v = 0, w from continuity.
#
# Part 1, centred (exact). The flux form advects each u-cell's momentum with the transports that carry its mass:
# V⁻¹ [δx(Ū ũ) − u δx(Ū)], Ū = ℑx(Ax u). The vector-invariant kinetic energy gradient ℑx(δx(u²/2)) / Δx is the same
# only where Ax does not change. Columns: largest difference at a face (÷ largest flux-form term) and the momentum the
# difference creates, Σ V (KE − flux form) (÷ Σ V |flux form|). "main" is the kinetic energy gradient alone, "patch"
# adds the area correction. Expected: main ≠ 0 for partial cells, patch at round-off everywhere.
#
# Part 2, the model's own advection (WENO). Momentum created by the whole advection term (horizontal + vertical +
# kinetic energy gradient), Σ V G / Σ V |G|, and its work, Σ V u G / Σ V |u G|, for the flux form (WENO(), exact
# momentum conservation, the reference), WENOVectorInvariant() as on main and with the patch. Main is the patched
# tendency minus the correction, so one environment serves both. Expected: the flux form at round-off; the
# vector-invariant form never exactly (its WENO upwinding does not conserve momentum even with whole cells), but with
# the patch partial cells should drop to the whole-cell level, and the work should not change (the correction does
# none). The grid is static, so w at the surface is ∂t η ≠ 0 and the flux form carries momentum out through the surface:
# its last column is that surface flux, Σ F(Nz+1) / Σ V |G|, which must equal its momentum to round-off.

using Oceananigans
using Printf
using Random
using Oceananigans.Advection: U_dot_∇u, kinetic_energy_area_correctionᶠᶜᶜ, _advective_momentum_flux_Wu
using Oceananigans.Operators: Axᶠᶜᶜ, Vᶠᶜᶜ, Δxᶠᶜᶜ

const Nx, Ny, Nz = 32, 8, 8
const Lx, Ly, H = 1e6, 2.5e5, 1e4

underlying_grid = RectilinearGrid(CPU(), size=(Nx, Ny, Nz), x=(0, Lx), y=(0, Ly), z=(-H, 0),
                                  halo=(7, 7, 7), topology=(Periodic, Periodic, Bounded))

level_top = -H + H / Nz
smooth_bottom(x, y) = level_top - H / Nz * (0.5 + 0.3 * sin(2π * x / Lx))
random_fraction = 0.2 .+ 0.6 * rand(Random.Xoshiro(140), Nx)
random_bottom = [level_top - H / Nz * (1 - random_fraction[i]) for i in 1:Nx, j in 1:Ny]

grids = [("whole", underlying_grid),
         ("smooth cells", ImmersedBoundaryGrid(underlying_grid, PartialCellBottom(smooth_bottom))),
         ("random cells", ImmersedBoundaryGrid(underlying_grid, PartialCellBottom(random_bottom)))]

initial_u(x, y, z) = (0.1 + 0.05 * sin(2π * x / Lx)) * (1 + cos(π * z / H) / 2)

faces = [(i, j, k) for i in 1:Nx, j in 1:Ny, k in 1:Nz]

function flux_form_self_advection(i, j, k, grid, u)
    U⁺ = (Axᶠᶜᶜ(i, j, k, grid) * u[i, j, k] + Axᶠᶜᶜ(i+1, j, k, grid) * u[i+1, j, k]) / 2
    U⁻ = (Axᶠᶜᶜ(i-1, j, k, grid) * u[i-1, j, k] + Axᶠᶜᶜ(i, j, k, grid) * u[i, j, k]) / 2
    return (U⁺ * (u[i+1, j, k] - u[i, j, k]) + U⁻ * (u[i, j, k] - u[i-1, j, k])) / (2 * Vᶠᶜᶜ(i, j, k, grid))
end

centred_kinetic_energy_gradient(i, j, k, grid, u) = (u[i+1, j, k]^2 - u[i-1, j, k]^2) / (4 * Δxᶠᶜᶜ(i, j, k, grid))

function frozen_model(grid, momentum_advection)
    model = HydrostaticFreeSurfaceModel(grid; momentum_advection, buoyancy=nothing, tracers=())
    set!(model, u=initial_u)
    return model
end

println("Part 1, centred: kinetic energy gradient against the flux form (exact)")
println()
@printf("%-14s %14s %14s %14s %14s\n", "bottom", "max diff main", "max diff patch", "momentum main", "momentum patch")

for (name, grid) in grids
    u = frozen_model(grid, WENO()).velocities.u
    F = [flux_form_self_advection(i, j, k, grid, u) for (i, j, k) in faces]
    K = [centred_kinetic_energy_gradient(i, j, k, grid, u) for (i, j, k) in faces]
    C = [kinetic_energy_area_correctionᶠᶜᶜ(i, j, k, grid, u) for (i, j, k) in faces]
    V = [Vᶠᶜᶜ(i, j, k, grid) for (i, j, k) in faces]

    scale = maximum(abs, F)
    momentum_scale = sum(V .* abs.(F))

    @printf("%-14s %14.2e %14.2e %14.2e %14.2e\n", name,
            maximum(abs, K .- F) / scale, maximum(abs, K .+ C .- F) / scale,
            sum(V .* (K .- F)) / momentum_scale, sum(V .* (K .+ C .- F)) / momentum_scale)
end

println()
println("Part 2, the model's advection term (WENO): momentum Σ V G / Σ V |G| and work Σ V u G / Σ V |u G|")
println()
@printf("%-14s %-32s %14s %14s %14s\n", "bottom", "momentum advection", "momentum", "work", "surface flux")

for (name, grid) in grids
    for (label, scheme) in [("flux form WENO()", WENO()), ("WENOVectorInvariant()", WENOVectorInvariant())]
        model = frozen_model(grid, scheme)
        U = model.velocities
        advection = model.advection.momentum

        G = [U_dot_∇u(i, j, k, grid, advection, U) for (i, j, k) in faces]
        V = [Vᶠᶜᶜ(i, j, k, grid) for (i, j, k) in faces]
        u = [U.u[i, j, k] for (i, j, k) in faces]

        surface_flux = scheme isa WENO ? sum(_advective_momentum_flux_Wu(i, j, Nz+1, grid, advection, U.w, U.u) for i in 1:Nx, j in 1:Ny) : 0.0

        variants = if scheme isa WENO
            [(label, G)]
        else
            C = [kinetic_energy_area_correctionᶠᶜᶜ(i, j, k, grid, U.u) for (i, j, k) in faces]
            [(label * ", main", G .- C), (label * ", patch", G)]
        end

        for (variant, tendency) in variants
            momentum_scale = sum(V .* abs.(tendency))
            @printf("%-14s %-32s %14.2e %14.2e", name, variant,
                    sum(V .* tendency) / momentum_scale, sum(V .* u .* tendency) / sum(V .* abs.(u .* tendency)))
            scheme isa WENO ? @printf(" %14.2e\n", surface_flux / momentum_scale) : println()
        end
    end
end
