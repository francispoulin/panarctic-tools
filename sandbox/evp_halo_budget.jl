# How many cells of halo does one EVP substep use up? (ClimaSeaIce issue on the distributed halo, 16 Dec 2026)
#
# On a distributed grid ClimaSeaIce widens the halo to 2 × substeps + 3 and runs every substep without communication:
# the kernels step the whole extended range, and the outermost halo cells keep their values from the start of the time
# step. A cell's result after k substeps is exact only if everything it depends on lies inside the halo, so the halo
# must be at least the radius of dependence after k substeps (plus the stencil of the last halo fill).
#
# This script measures that radius directly, on one serial grid: from a spun-up EVP state it runs one momentum step
# of k substeps twice, once as is and once with one cell of one variable changed (u, v, σ₁₁, σ₁₂ or α), and reports the
# largest distance (in cells, max(|Δi|, |Δj|)) at which u, v or σ are affected. Two ways of changing the cell:
#   "nan"    the cell is set to NaN, which survives any arithmetic: the radius is the exact domain of dependence
#            (16 Dec: the first version used only a nudge, whose influence decays by ~1/α per substep and rounds to
#            exactly zero a few cells out, so its radius is only a lower bound)
#   "nudge"  a 1e-6 relative change; any non-zero difference counts (a lower bound, for comparison)
# The radius per substep is the halo budget per substep. Done with and without Coriolis, since the second velocity
# component of a substep sees the first one's new value through the Coriolis term.
#
# The reading of the code (16 Dec) predicts up to 3 cells per substep with Coriolis (σ from u, v: 1; first component:
# 2; second component through Coriolis from the first: 3), more than the 2 of 2 × substeps + 3.
#
# Run (CPU, a few minutes), in a folder whose environment has ClimaSeaIce (e.g. a PanArcticShenanigans worktree):
#   julia --project=. ../panarctic-tools/sandbox/evp_halo_budget.jl
# Prints a table: perturbed variable, f, k, NaN radius and radius / k, nudge radius.

using Oceananigans
using Oceananigans.Units
using Oceananigans.BoundaryConditions: fill_halo_regions!
using ClimaSeaIce
using ClimaSeaIce.SeaIceDynamics: SplitExplicitSolver, time_step_momentum!
using Printf

const halo_budget_N = 96                 # cells per side; the nudge sits in the middle, far from the walls
const halo_budget_centre = halo_budget_N ÷ 2
const halo_budget_Δt = 10minutes

function halo_budget_model(substeps, f)
    L = 960kilometers
    grid = RectilinearGrid(CPU(); size = (halo_budget_N, halo_budget_N), x = (0, L), y = (0, L), halo = (7, 7),
                           topology = (Bounded, Bounded, Flat))

    # Ocean at rest-ish, a wind vortex: a plastic, deforming state everywhere around the centre
    Uₒ = XFaceField(grid); Vₒ = YFaceField(grid)
    set!(Uₒ, (x, y) -> 0.01 * (2y - L) / L)
    set!(Vₒ, (x, y) -> 0.01 * (L - 2x) / L)
    τₐu = XFaceField(grid); τₐv = YFaceField(grid)
    r(x, y) = sqrt((x - 0.45L)^2 + (y - 0.55L)^2)
    set!(τₐu, (x, y) -> -0.15 * exp(-r(x, y) / 200kilometers) * (-(y - 0.55L)) / 200kilometers)
    set!(τₐv, (x, y) -> -0.15 * exp(-r(x, y) / 200kilometers) * (x - 0.45L) / 200kilometers)
    foreach(fill_halo_regions!, (Uₒ, Vₒ, τₐu, τₐv))

    dynamics = SeaIceMomentumEquation(grid;
                                      top_momentum_stress = (u = τₐu, v = τₐv),
                                      bottom_momentum_stress = SemiImplicitStress(uₑ = Uₒ, vₑ = Vₒ),
                                      coriolis = FPlane(; f),
                                      solver = SplitExplicitSolver(; substeps))

    model = SeaIceModel(grid; dynamics, ice_thermodynamics = nothing, advection = nothing, timestepper = :ForwardEuler)
    set!(model, h = (x, y) -> 1 + 0.2 * sin(2π * x / L) * cos(4π * y / L), ℵ = (x, y) -> 0.97 + 0.03 * sin(6π * x / L))
    return model
end

# Every array of the momentum step's state: velocities, the rheology's fields (σ, α, ζ, P, …) and any velocity copy the
# time stepper keeps (ClimaSeaIce main resets u, v from it at the start of each step)
function halo_budget_state(model)
    arrays = Dict{String, Any}()
    arrays["u"] = parent(model.velocities.u)
    arrays["v"] = parent(model.velocities.v)
    for (name, field) in pairs(model.dynamics.auxiliaries.fields)
        field isa Field && (arrays[string(name)] = parent(field))
    end
    ts = model.timestepper
    for name in propertynames(ts), (sub, field) in pairs(getproperty(ts, name) isa NamedTuple ? getproperty(ts, name) : (;))
        field isa Field && (arrays["timestepper.$name.$sub"] = parent(field))
    end
    return arrays
end

halo_budget_copy!(to, from) = foreach(k -> to[k] .= from[k], keys(from))

# Distance (in cells) of the farthest cell where `b` differs from `a` (NaN in `b` counts as different)
function halo_budget_radius(a, b, i₀, j₀)
    r = -1
    for j in axes(a, 2), i in axes(a, 1)
        (isnan(b[i, j]) || a[i, j] != b[i, j]) && (r = max(r, abs(i - i₀), abs(j - j₀)))
    end
    return r
end

# A plastic, deforming state from a converged solver (120 substeps, 6 steps), as copies of every state array
function halo_budget_spun_up_state(f)
    spin = halo_budget_model(120, f)
    for _ in 1:6
        time_step!(spin, halo_budget_Δt)
    end
    return Dict(name => copy(a) for (name, a) in halo_budget_state(spin))
end

function halo_budget_measure(start, variable, k, f, how)
    model = halo_budget_model(k, f)
    state = halo_budget_state(model)

    outputs(m) = (u = copy(interior(m.velocities.u, :, :, 1)), v = copy(interior(m.velocities.v, :, :, 1)),
                  σ₁₁ = copy(interior(m.dynamics.auxiliaries.fields.σ₁₁, :, :, 1)),
                  σ₁₂ = copy(interior(m.dynamics.auxiliaries.fields.σ₁₂, :, :, 1)))

    halo_budget_copy!(state, start)
    time_step_momentum!(model, model.dynamics, halo_budget_Δt)
    reference = outputs(model)

    halo_budget_copy!(state, start)
    H = 7
    i, j = halo_budget_centre + H, halo_budget_centre + H   # parent index of the middle cell
    for (name, a) in state                                   # nudge the variable (and its time-stepper copy)
        if name == variable || endswith(name, ".$variable")
            how == "nan" ? (a[i, j, 1] = NaN) : (a[i, j, 1] *= 1 + 1e-6; a[i, j, 1] += 1e-12)
        end
    end
    time_step_momentum!(model, model.dynamics, halo_budget_Δt)
    nudged = outputs(model)

    return maximum(halo_budget_radius(reference[n], nudged[n], halo_budget_centre, halo_budget_centre) for n in keys(reference))
end

println("variable   f        k   NaN radius  radius/k   nudge radius")
for f in (0.0, 1.4e-4)
    start = halo_budget_spun_up_state(f)
    for variable in ("u", "v", "σ₁₁", "σ₁₂"), k in (1, 2, 3, 4, 6, 10, 15, 20)
        r = halo_budget_measure(start, variable, k, f, "nan")
        q = halo_budget_measure(start, variable, k, f, "nudge")
        @printf("%-8s %7.1e  %3d  %10d  %8.2f  %13d\n", variable, f, k, r, r / k, q)
    end
end
