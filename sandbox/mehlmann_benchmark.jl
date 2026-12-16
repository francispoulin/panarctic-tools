# Mehlmann et al. (2021, JAMES, doi:10.1029/2021MS002523) sea-ice dynamics benchmark with ClimaSeaIce's EVP
#
# A moving cyclone deforms a 512 km box of 0.3 m ice over 2 days; viscous-plastic models make linear kinematic
# features (LKFs). The paper compares A, B, C, CD grids at 8, 4 and 2 km (Gascoigne, MITgcm, CICE, FESOM, ICON).
# Its results are mostly figures: shear deformation maps at day 2 (Fig. 6), LKF counts (Fig. 4) and total LKF length
# (Fig. 5). Their C-grid model (MITgcm, JFNK), read off Figs. 4–5: ~10 / ~30 / ~51 LKFs and ~1600 / ~3600 / ~5000
# total length at 8 / 4 / 2 km; B-grid (CICE) ~13 / ~24 / ~72. Fields and their LKF detection script: Mendeley Data,
# doi:10.17632/kj58y3sdtk.1. From those fields (day 2), MITgcm at 8 / 4 / 2 km: max |u| 0.171 / 0.173 / 0.174 m/s,
# mean shear 0.139 / 0.141 / 0.142 day⁻¹, 99th percentile 2.07 / 2.40 / 1.76 day⁻¹, min A 0.43 / 0.15 / 0.015,
# max h 0.35 / 0.37 / 0.38 m; CICE min A 0.44 / 0.16 / 0.012, max h 0.38 / 0.41 / 0.46 m.
# LKF counts with the paper's pipeline: sandbox/mehlmann_lkf.py.
# What we can compare: ClimaSeaIce is a C-grid model, so its deformation maps and LKF counts should look like the
# paper's C-grid (MITgcm, converged JFNK) and B-grid results at the same spacing, and the 2 km run should look like
# their 4 km CD runs or better than their 8 km ones (their main finding: CD resolves ~2× the LKFs of A/B/C).
#
# Setup (paper's eqs. 9–15 and Table 1):
#   domain (0, 512 km)², no-slip walls, T = 2 days, Δt = 2 min (a 30 min step moved LKFs but kept their number)
#   ocean  v_o = 0.01 m/s ((2y − L)/L, −(2x − L)/L), L = 512 km
#   wind   v_a = −s v_max R(α) (x − m), α = 72°, v_max = 15 m/s, s = exp(−0.01 r) / 50, r and x − m in km,
#          centre m_x = m_y = m₀ + 51.2 km/day · t
#   ice    A = 1, H = 0.3 + 0.005 (sin(6e-5 x) + sin(3e-5 y)) m, at rest
#   ρ_i 900, ρ_a 1.3, ρ_w 1026 kg m⁻³; C_a 1.2e-3, C_w 5.5e-3; f 1.46e-4 s⁻¹; P* 27.5 kN m⁻², C 20, e 2,
#   Δ_min 2e-9 s⁻¹; no thermodynamics
#   paper's mEVP runs (FESOM, ICON): 100 subcycles, α = β = 300–2000
#
# Open points:
#   - m₀ = 256 km (the JAMES version, eq. 11; the arXiv preprint printed 51.2 km). The JAMES wind (v_max = 30/e m/s,
#     s = (e/100) exp(−r/100 km)) is the same field as the preprint's (15 m/s, exp(−0.01 r)/50).
#   - The sea-surface tilt term (geostrophic with the ocean current) is left out: ρ_i h f |v_o| ≈ 4e-4 N m⁻², under
#     1 % of the wind stress.
#   - Advection: IncrementalRemapping, as in our runs (16 Dec: the first run had SeaIceModel's default, none, so h and
#     A never moved and the ice strength could not weaken in the LKFs).
#
# Cases (name: spacing, EVP substeps, options; MEHLMANN_SWEEP=1 for the rheology sweep, see mehlmann_sweep below):
#   8km_150, 8km_300, 4km_150, 4km_300, 2km_150, 2km_300   Δt 2 min (150: our old setting, 300: our new one)
#   4km_1000                                               Δt 2 min, near-converged reference for the substeps
#   2km_300_dt10                                           Δt 10 min
#
# Untested (no Julia where it was written). The sweep: MEHLMANN_ARCH=GPU MEHLMANN_SWEEP=1 julia --project=. …
#
# Run on a GPU (the 2 km cases are slow on a CPU), in a PanArcticShenanigans worktree:
#   MEHLMANN_ARCH=GPU julia --project=. ../panarctic-tools/sandbox/mehlmann_benchmark.jl
# The same command then draws the maps and, if the paper's data is unzipped in ./mehlmann_data (or MEHLMANN_DATA),
# counts the LKFs of MITgcm, CICE and ours (mehlmann_lkf.txt, .png). MEHLMANN_CASES=8km_150,4km_150 runs only those. Prints a table per case; writes mehlmann_<case>.jld2 (h, A, u, v,
# shear and divergence at cell centres, day 2) and mehlmann_<case>.bin (for sandbox/mehlmann_plot.py).

using Oceananigans
using Oceananigans.Units
using ClimaSeaIce
using ClimaSeaIce: IncrementalRemapping
using ClimaSeaIce.SeaIceDynamics: SplitExplicitSolver, SeaIceMomentumEquation
using ClimaSeaIce.Rheologies: ElastoViscoPlasticRheology, ReplacementPressure, IceStrength
using JLD2
using Printf

const mehlmann_gpu = get(ENV, "MEHLMANN_ARCH", "CPU") == "GPU"
mehlmann_gpu && @eval using CUDA

const mehlmann_L = 512kilometers
const mehlmann_start = parse(Float64, get(ENV, "MEHLMANN_START_KM", "256")) * 1000
const mehlmann_ρa = 1.3
const mehlmann_Ca = 1.2e-3

# Wind at (x, y) and time t (s): the paper's eq. 12, lengths in km inside
@inline function mehlmann_wind(x, y, t)
    m = (mehlmann_start + 51.2kilometers * t / day) / 1000
    dx = x / 1000 - m
    dy = y / 1000 - m
    r = sqrt(dx^2 + dy^2)
    s = exp(-0.01r) / 50
    α = deg2rad(72)
    u = -s * 15 * ( cos(α) * dx + sin(α) * dy)
    v = -s * 15 * (-sin(α) * dx + cos(α) * dy)
    return u, v
end

function mehlmann_wind_stress!(τu, τv, t)
    set!(τu, (x, y) -> (w = mehlmann_wind(x, y, t); mehlmann_ρa * mehlmann_Ca * hypot(w...) * w[1]))
    set!(τv, (x, y) -> (w = mehlmann_wind(x, y, t); mehlmann_ρa * mehlmann_Ca * hypot(w...) * w[2]))
    return nothing
end

function mehlmann_model(Δx, substeps; rheology_keywords...)
    arch = mehlmann_gpu ? GPU() : CPU()
    N = round(Int, mehlmann_L / Δx)
    grid = RectilinearGrid(arch; size = (N, N), x = (0, mehlmann_L), y = (0, mehlmann_L), halo = (7, 7),
                           topology = (Bounded, Bounded, Flat))

    L = mehlmann_L
    Uₒ = XFaceField(grid); Vₒ = YFaceField(grid)
    set!(Uₒ, (x, y) ->  0.01 * (2y - L) / L)
    set!(Vₒ, (x, y) -> -0.01 * (2x - L) / L)

    τu = XFaceField(grid); τv = YFaceField(grid)
    mehlmann_wind_stress!(τu, τv, 0.0)

    rheology = ElastoViscoPlasticRheology(; ice_compressive_strength = 27500.0, minimum_plastic_stress = 2e-9,
                                          rheology_keywords...)
    dynamics = SeaIceMomentumEquation(grid;
                                      top_momentum_stress = (u = τu, v = τv),
                                      bottom_momentum_stress = SemiImplicitStress(uₑ = Uₒ, vₑ = Vₒ, ρₑ = 1026.0, Cᴰ = 5.5e-3),
                                      coriolis = FPlane(f = 1.46e-4),
                                      rheology,
                                      solver = SplitExplicitSolver(; substeps))

    # No-slip walls: the tangential velocity is zero on the walls
    u_bcs = FieldBoundaryConditions(north = ValueBoundaryCondition(0), south = ValueBoundaryCondition(0))
    v_bcs = FieldBoundaryConditions(west = ValueBoundaryCondition(0), east = ValueBoundaryCondition(0))

    model = SeaIceModel(grid; dynamics, ice_thermodynamics = nothing, timestepper = :ForwardEuler,
                        advection = IncrementalRemapping(),
                        boundary_conditions = (u = u_bcs, v = v_bcs))
    set!(model, h = (x, y) -> 0.3 + 0.005 * (sin(6e-5 * x) + sin(3e-5 * y)), ℵ = 1)
    return model, τu, τv
end

# Strain rates at cell centres from the C-grid velocities (CPU arrays); walls: u = 0 on west/east faces, v = 0 on
# south/north faces (Bounded), tangential velocity 0 outside (no slip). ε₁₂ lives on the corners; the centre value
# of ε₁₂² is the mean of the four corners' squares, as in MITgcm's SIshear (averaging ε₁₂ itself would cancel across
# an LKF and halve its peak shear)
function mehlmann_deformation(u, v, Δx)
    Nx, Ny = size(u, 1) - 1, size(v, 2) - 1         # u: (Nx+1)×Ny faces, v: Nx×(Ny+1)
    ε₁₁ = (u[2:Nx+1, :] .- u[1:Nx, :]) ./ Δx
    ε₂₂ = (v[:, 2:Ny+1] .- v[:, 1:Ny]) ./ Δx
    up = zeros(Nx + 1, Ny + 2); up[:, 2:Ny+1] .= u
    vp = zeros(Nx + 2, Ny + 1); vp[2:Nx+1, :] .= v
    ε₁₂ᶜ = 0.5 .* ((up[:, 2:Ny+2] .- up[:, 1:Ny+1]) ./ Δx .+ (vp[2:Nx+2, :] .- vp[1:Nx+1, :]) ./ Δx)
    ε₁₂² = 0.25 .* (ε₁₂ᶜ[1:Nx, 1:Ny].^2 .+ ε₁₂ᶜ[2:Nx+1, 1:Ny].^2 .+ ε₁₂ᶜ[1:Nx, 2:Ny+1].^2 .+ ε₁₂ᶜ[2:Nx+1, 2:Ny+1].^2)
    shear = sqrt.((ε₁₁ .- ε₂₂).^2 .+ 4 .* ε₁₂²)
    divergence = ε₁₁ .+ ε₂₂
    return shear, divergence
end

function mehlmann_quantile(a, q)
    s = sort(vec(a))
    return s[clamp(round(Int, q * length(s)), 1, length(s))]
end

function mehlmann_run(case)
    parts = split(case, "_")
    Δx = parse(Float64, replace(parts[1], "km" => "")) * kilometers
    substeps = parse(Int, parts[2])
    options = parts[3:end]
    Δt = "dt10" in options ? 10minutes : 2minutes

    # Rheology variants (the sweep): amaxN = maximum relaxation parameter α⁺ N; dminX = Δmin X s⁻¹; icestrength = no
    # replacement pressure; sq = Δ from averaged squares (sandbox/evp_squared_shear.jl)
    keywords = Dict{Symbol, Any}()
    formulation = "icestrength" in options ? IceStrength() : ReplacementPressure()
    for o in options
        startswith(o, "amax") && (keywords[:max_relaxation_parameter] = parse(Float64, o[5:end]))
        startswith(o, "dmin") && (keywords[:minimum_plastic_stress] = parse(Float64, o[5:end]))
    end
    keywords[:pressure_formulation] = "sq" in options ? ClimaSeaIce.Rheologies.SquaredShear(formulation) : formulation

    model, τu, τv = mehlmann_model(Δx, substeps; keywords...)
    (case == first(mehlmann_cases) || !isempty(options)) && println(case, ": ", model.dynamics.rheology)
    case == first(mehlmann_cases) && println("advection: ", hasproperty(model, :advection) ? summary(model.advection) : "?")

    simulation = Simulation(model; Δt, stop_time = 2days, verbose = false)
    update_wind(sim) = mehlmann_wind_stress!(τu, τv, sim.model.clock.time)
    simulation.callbacks[:wind] = Callback(update_wind, IterationInterval(1))
    volume(m) = sum(Array(interior(m.ice_thickness, :, :, 1)) .* Array(interior(m.ice_concentration, :, :, 1)))
    V₀ = volume(model)     # h is the thickness of the ice-covered part: the volume is h ℵ
    wall = @elapsed run!(simulation)

    h = Array(interior(model.ice_thickness, :, :, 1))
    A = Array(interior(model.ice_concentration, :, :, 1))
    u = Array(interior(model.velocities.u, :, :, 1))
    v = Array(interior(model.velocities.v, :, :, 1))
    shear, divergence = mehlmann_deformation(u, v, Δx)

    jldsave("mehlmann_$case.jld2"; h, A, u, v, shear, divergence, Δx, substeps, Δt, start = mehlmann_start)
    # The same centre fields as raw Float64 (column-major, Nx × Ny) for the Python plots (no h5py needed)
    open("mehlmann_$case.bin", "w") do io
        write(io, Int64(size(h, 1)), Int64(size(h, 2)))
        foreach(a -> write(io, Float64.(a)), (h, A, shear, divergence))
    end
    perday = 86400
    return (case = case, nans = any(isnan, h) || any(isnan, u),
            maxspeed = maximum(sqrt.((u[1:end-1, :] .+ u[2:end, :]).^2 ./ 4 .+ (v[:, 1:end-1] .+ v[:, 2:end]).^2 ./ 4)),
            mean_shear = sum(shear) / length(shear) * perday,
            p99_shear = mehlmann_quantile(shear, 0.99) * perday,
            frac_shear = count(>(0.1 / perday), shear) / length(shear),     # area with ε_II > 0.1 day⁻¹
            minA = minimum(A), maxh = maximum(h), dV = (volume(model) - V₀) / V₀, wall = wall)
end

const mehlmann_all = ("8km_150", "8km_300", "4km_150", "4km_300", "2km_150", "2km_300", "4km_1000", "2km_300_dt10")
# MEHLMANN_SWEEP=1: why do our LKFs open less than MITgcm's? One change at a time, at 4 and 2 km (300 substeps):
# the relaxation bound α⁺ (1000, with 1000 substeps), no replacement pressure, Δmin 10× smaller, and Δ from averaged
# squares (MITgcm's way; ClimaSeaIce averages the values, which cancel across an LKF and make the ice stiffer there).
const mehlmann_sweep = ("4km_300", "4km_1000_amax1000", "4km_300_icestrength", "4km_300_dmin2e-10", "4km_300_sq",
                        "2km_300", "2km_1000_amax1000", "2km_300_icestrength", "2km_300_dmin2e-10", "2km_300_sq")
const mehlmann_cases = haskey(ENV, "MEHLMANN_CASES") ? Tuple(split(ENV["MEHLMANN_CASES"], ",")) :
                       get(ENV, "MEHLMANN_SWEEP", "0") == "1" ? mehlmann_sweep : mehlmann_all
# The _sq variants need the redefined kernel, loaded before any model is built (same arithmetic for the others)
any(c -> "sq" in split(c, "_"), mehlmann_cases) && include(joinpath(@__DIR__, "evp_squared_shear.jl"))

println("Mehlmann et al. 2021 benchmark, day 2; cyclone starts at $(mehlmann_start / 1000) km; ",
        mehlmann_gpu ? "GPU" : "CPU")
println("MITgcm (paper's fields) 4 / 2 km: max|u| 0.173 / 0.174, mean ε_II 0.141 / 0.142 /d, p99 2.40 / 1.76 /d, ",
        "min A 0.15 / 0.015, max h 0.37 / 0.38")
println("case                 NaN  max|u| m/s  mean ε_II /d  p99 ε_II /d  area ε_II>0.1/d  min A  max h   ΔV/V      wall s")
for case in mehlmann_cases
    r = mehlmann_run(case)
    @printf("%-19s  %-3s  %10.3f  %12.4f  %11.3f  %15.3f  %5.3f  %5.3f  %8.1e  %8.0f\n", r.case, r.nans ? "yes" : "no",
            r.maxspeed, r.mean_shear, r.p99_shear, r.frac_shear, r.minA, r.maxh, r.dV, r.wall)
end
# Maps and LKF counts in the same command: needs python3 with numpy, scipy, matplotlib, scikit-image, and for the
# counts the paper's data unzipped in MEHLMANN_DATA (default ./mehlmann_data)
mehlmann_bins = ["mehlmann_$case.bin" for case in mehlmann_cases]
try
    run(`python3 $(joinpath(@__DIR__, "mehlmann_plot.py")) $mehlmann_bins`)
catch e
    @warn "Maps failed: $e"
end
mehlmann_data = get(ENV, "MEHLMANN_DATA", "mehlmann_data")
if isdir(mehlmann_data)
    try
        run(pipeline(`python3 $(joinpath(@__DIR__, "mehlmann_lkf.py")) $mehlmann_data $mehlmann_bins`,
                     stdout = "mehlmann_lkf.txt"))
        print(read("mehlmann_lkf.txt", String))
    catch e
        @warn "LKF detection failed: $e"
    end
else
    println("No $mehlmann_data: unzip the paper's data (Mendeley kj58y3sdtk-1.zip) there for the LKF counts")
end
println("Files: mehlmann_<case>.jld2/.bin, mehlmann_shear.png, mehlmann_thickness.png, mehlmann_lkf.png/.txt")
