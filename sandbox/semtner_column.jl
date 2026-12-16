# Semtner (1976) zero-layer ice column with ClimaSeaIce: the thermodynamics against its published reference
#
# ClimaSeaIce's slab thermodynamics is Semtner's (1976, JPO 6, 379–389) zero-layer model (his appendix); LIM2's is his
# three-layer model. Semtner tuned the zero-layer model against Maykut & Untersteiner (MU) and published its
# equilibrium mean annual thickness for 23 cases (his Table 3). Here we rerun six of them with Semtner's own setup:
#
#   case  change from the standard case          Semtner zero-layer   MU
#   s1    standard (F_B = 1.5 kcal cm⁻² yr⁻¹)          2.89 m          2.88 m
#   s7    I₀ = 0 (no penetrating shortwave)            2.43            2.43
#   s12   F_B = 0                                      5.04            5.61
#   s13   F_B = 0.75                                   3.76            3.91
#   s14   F_B = 3.0                                    1.72            1.62
#   s15   F_B = 4.5                                    0.97            0.93
#
# Semtner's standard zero-layer setup (sections 2–4 and appendix), all reproduced here:
#   forcing        his Table 1 (Fletcher 1965), monthly, interpolated linearly in time (his: cubic)
#   σ              2 % above the tabulated value (MU's); emissivity 1
#   conductivities k_i = 4.86e-3, k_s = 7.4e-4 cal cm⁻¹ s⁻¹ °C⁻¹ (2.034, 0.310 W m⁻¹ K⁻¹), both × γ = 1.065
#   heats of fusion 72 cal cm⁻³ for ice (3.01e8 J m⁻³), 26.2 for snow (snow density 330 kg m⁻³)
#   bottom         at −2 °C (here: water salinity 37 psu); ice surface melts at −0.1 °C (here: ice salinity 1.85 psu)
#   ice albedo     0.64, raised to α_I + β(1 − α_I)I₀ = 0.6645 by the penetrating shortwave (I₀ = 0.17, β = 0.4)
#   snow albedo    his Table 1 by month while cold; while melting, decreasing linearly with snow depth from its value
#                  at the onset of melt to the ice albedo
#   snowfall       30 cm from 20 Aug to 30 Oct, 5 cm Nov–Apr, 5 cm in May; accumulates only below freezing
#   ocean heat     F_B into the ice bottom
#   8-hour steps; 360-day years here (30-day months)
#
# Two departures we cannot remove without changing ClimaSeaIce:
#   - ClimaSeaIce has one heat of fusion; MU and Semtner's three-layer model use 64 cal cm⁻³ at the bottom (the
#     zero-layer appendix doesn't say). s1_q64 uses 64 at both surfaces, to bracket.
#   - ClimaSeaIce floods snow into ice when the freeboard is negative; Semtner doesn't. Not reached in these cases.
#
# Further cases:
#   s1_q64   s1 with 64 cal cm⁻³ at both surfaces
#   s1_fmm   s1 with LIM2's sub-grid conduction factor (Fichefet & Morales Maqueda 1997, eq. 2–3, appendix A6):
#              G = 1 + ½ ln(2 h_e / (e ε)), G = 1 for h_e < e ε / 2, ε = 0.1 m,
#              h_e = k_s k_i / (k_s + k_i) (h_s / k_s + h_i / k_i)
#            (snow-free: G > 1 above h_i ≈ 1.0 m; 0.3 m snow on 3 m ice: G = 1.8). No published column result:
#            this measures the size of the effect, it doesn't validate it.
#   s1_itd5  s1 with ClimaSeaIce's UniformThicknessDistribution (5 categories, constant factor 1.79)
#   ours     the settings of our runs: no γ, ice albedo 0.75 frozen / 0.64 at the melting point, snow albedo the same,
#            bottom at 0 °C, ice melting at 0 °C, ρL = 917 × 334 kJ, snowfall regardless of surface temperature
#
# Untested in this form (no Julia where it was written). Names to check if it fails: IceWaterThermalEquilibrium,
# PhaseTransitions(; reference_latent_heat), itd_factor, the bottom_heat_boundary_condition keyword.
#
# Run (CPU, a few minutes), in a folder whose environment has ClimaSeaIce (e.g. a PanArcticShenanigans worktree):
#   @eval module Semtner2; include("../panarctic-tools/sandbox/semtner_column.jl"); end
# Prints, per case, the last 5 of 40 years: mean, min, max of ice thickness, max snow depth, mean conduction factor;
# writes semtner_column.csv (daily h, hs, surface T, albedo, G).

using Oceananigans
using Oceananigans.Units
using Oceananigans.Units: Time
using ClimaSeaIce
using ClimaSeaIce.SeaIceThermodynamics: ConductiveFlux, UniformThicknessDistribution, PhaseTransitions,
                                        sea_ice_slab_thermodynamics, snow_slab_thermodynamics
using ClimaSeaIce.SeaIceThermodynamics.HeatBoundaryConditions: IceWaterThermalEquilibrium
import ClimaSeaIce.SeaIceThermodynamics: itd_factor
using Printf

const semtner_month_days = 30
const semtner_year = 12 * semtner_month_days * days
const semtner_times = (15:30:345) .* days

# Semtner's Table 1, kcal cm⁻² per month → kcal m⁻²; sign: fluxes into the ice < 0
const semtner_shortwave = - [0, 0, 1.9, 9.9, 17.7, 19.2, 13.6, 9.0, 3.7, 0.4, 0, 0] .* 1e4
const semtner_longwave  = - [10.4, 10.3, 10.3, 11.6, 15.1, 18.0, 19.1, 18.7, 16.5, 13.9, 11.2, 10.9] .* 1e4
const semtner_sensible  = - [1.18, 0.76, 0.72, 0.29, -0.45, -0.39, -0.30, -0.40, -0.17, 0.1, 0.56, 0.79] .* 1e4
const semtner_latent    = - [0, -0.02, -0.03, -0.09, -0.46, -0.70, -0.64, -0.66, -0.39, -0.19, -0.01, -0.01] .* 1e4
const semtner_kcal_to_W = 4184 / (semtner_month_days * days)
# Snow albedo, Table 1 (Mar–Oct); the months without sunlight don't matter, set to 0.85
const semtner_snow_albedo = [0.85, 0.85, 0.83, 0.81, 0.82, 0.78, 0.64, 0.69, 0.84, 0.85, 0.85, 0.85]

# Snowfall as snow depth per 30-day month (m): 30 cm over 20 Aug–30 Oct (71 days), 5 cm Nov–Apr, 5 cm in May
const semtner_snow_depth = let d = zeros(12)
    d[8] = 0.30 * 11 / 71; d[9] = 0.30 * 30 / 71; d[10] = 0.30 * 30 / 71
    for m in (11, 12, 1, 2, 3, 4)
        d[m] = 0.05 / 6
    end
    d[5] = 0.05
    d
end

const semtner_cal_cm3 = 4.184e6                       # J m⁻³ per cal cm⁻³
const semtner_kcal_cm2_yr = 4184e4 / semtner_year     # W m⁻² per kcal cm⁻² yr⁻¹ (360-day years)

# Cyclic linear interpolation of a monthly table at time t (values at mid-month)
function semtner_monthly(table, t)
    τ = mod(t / days, 360) / semtner_month_days - 0.5    # month index, 0-based, at mid-month
    m₀ = floor(Int, τ)
    w = τ - m₀
    return (1 - w) * table[mod(m₀, 12) + 1] + w * table[mod(m₀ + 1, 12) + 1]
end

function semtner_series(grid, values)
    fts = FieldTimeSeries{Nothing, Nothing, Nothing}(grid, semtner_times;
                                                     time_indexing = Oceananigans.OutputReaders.Cyclical())
    for (n, v) in enumerate(values)
        set!(fts[n], [v])
    end
    return fts
end

# State carried between steps (one step behind): snow depth, melting flag, snow depth and albedo at the onset of
# melt, conduction factor. CPU only.
mutable struct SemtnerState
    hs :: Float64
    melting :: Bool
    hs_onset :: Float64
    albedo_onset :: Float64
    albedo :: Float64
    G :: Float64
end

SemtnerState() = SemtnerState(0.0, false, 0.0, 0.85, 0.6645, 1.0)

# LIM2's conduction factor as a ClimaSeaIce thickness-distribution shape: the same G multiplies snow and ice
struct FMMConductionFactor
    state :: SemtnerState
end

@inline itd_factor(s::FMMConductionFactor, args...) = s.state.G

@inline semtner_flux(i, j, grid, Tₛ, clock, fields, p) = p.fts[i, j, 1, Time(clock.time)]

# Semtner's albedo, from the state of the previous step
@inline semtner_solar_flux(i, j, grid, Tₛ, clock, fields, p) = p.fts[i, j, 1, Time(clock.time)] * (1 - p.state.albedo)

# Our runs' albedo: 0.75 below −0.1 °C, 0.64 above
@inline function ours_solar_flux(i, j, grid, Tₛ, clock, fields, p)
    α = ifelse(Tₛ < -0.1, 0.75, 0.64)
    return p.fts[i, j, 1, Time(clock.time)] * (1 - α)
end

semtner_ocean_heat(case) = case == "s12" ? 0.0 :
                           case == "s13" ? 0.75 :
                           case == "s14" ? 3.0 :
                           case == "s15" ? 4.5 : 1.5   # kcal cm⁻² yr⁻¹

function semtner_model(case, state)
    grid = RectilinearGrid(size = (), topology = (Flat, Flat, Flat))
    ours = case == "ours"
    W = semtner_kcal_to_W
    solar = ours ? ours_solar_flux : semtner_solar_flux
    top_heat_flux = (FluxFunction(solar; parameters = (fts = semtner_series(grid, semtner_shortwave .* W), state)),
                     FluxFunction(semtner_flux; parameters = (fts = semtner_series(grid, semtner_longwave .* W), state)),
                     FluxFunction(semtner_flux; parameters = (fts = semtner_series(grid, semtner_sensible .* W), state)),
                     FluxFunction(semtner_flux; parameters = (fts = semtner_series(grid, semtner_latent .* W), state)),
                     RadiativeEmission(emissivity = 1, stefan_boltzmann_constant = 5.67e-8 * 1.02))

    ρs = 330.0
    γ = ours ? 1.0 : 1.065
    kᵢ = ours ? 2.0 : 2.034 * γ
    kₛ = ours ? 0.31 : 0.3097 * γ

    itd_shape = case == "s1_fmm"  ? FMMConductionFactor(state) :
                case == "s1_itd5" ? UniformThicknessDistribution(Float64; categories = 5) : nothing

    # ClimaSeaIce's default PhaseTransitions has density 917; the volumetric heat of fusion is what matters
    q = case == "s1_q64" ? 64 * semtner_cal_cm3 : 72 * semtner_cal_cm3
    phase_transitions = ours ? PhaseTransitions(Float64) : PhaseTransitions(Float64; reference_latent_heat = q / 917)

    if ours
        ice_thermodynamics = sea_ice_slab_thermodynamics(grid; internal_heat_flux = ConductiveFlux(Float64; conductivity = kᵢ))
    else
        ice_thermodynamics = sea_ice_slab_thermodynamics(grid;
                                internal_heat_flux = ConductiveFlux(Float64; conductivity = kᵢ, itd_shape),
                                bottom_heat_boundary_condition = IceWaterThermalEquilibrium(37.0))   # −2 °C
    end
    snow_thermodynamics = snow_slab_thermodynamics(grid; conductivity = kₛ, itd_shape)

    # Snowfall rate, set every step by the callback (zero when the surface is at the melting point)
    snowfall = Field{Center, Center, Nothing}(grid)
    ice_salinity = ours ? 0.0 : 0.1 / 0.054          # ice surface melts at −0.1 °C
    bottom_heat_flux = semtner_ocean_heat(case) * semtner_kcal_cm2_yr

    model = SeaIceModel(grid; top_heat_flux, bottom_heat_flux, ice_salinity, snow_density = ρs, phase_transitions,
                        ice_thermodynamics, snow_thermodynamics, snowfall)
    return model, snowfall, kᵢ, kₛ
end

semtner_surface_temperature(m) = Float64(first(m.snow_thermodynamics.top_surface_temperature))

function semtner_run(case; years = 40)
    state = SemtnerState()
    state.albedo = case == "s7" ? 0.64 : 0.6645
    αᵢ = state.albedo
    model, snowfall, kᵢ, kₛ = semtner_model(case, state)
    set!(model, h = 3.0, ℵ = 1)
    ours = case == "ours"
    ρs = 330.0
    e_ε = exp(1) * 0.1

    function semtner_update!(sim)
        m = sim.model
        t = m.clock.time
        hi = Float64(first(m.ice_thickness))
        hs = Float64(first(m.snow_thickness))
        Tₛ = semtner_surface_temperature(m)
        snowy = hs > 1e-4
        melting = Tₛ ≥ (snowy || ours ? 0.0 : -0.1) - 1e-3

        # Snow albedo: monthly table while cold; at the onset of melt, record depth and albedo; then linear in depth
        if snowy && melting && !state.melting
            state.hs_onset = hs
            state.albedo_onset = semtner_monthly(semtner_snow_albedo, t)
        end
        state.albedo = !snowy ? αᵢ :
                       melting ? αᵢ + (state.albedo_onset - αᵢ) * clamp(hs / max(state.hs_onset, 1e-6), 0, 1) :
                                 semtner_monthly(semtner_snow_albedo, t)
        state.melting = melting
        state.hs = hs

        # LIM2's conduction factor
        hₑ = kₛ * kᵢ / (kₛ + kᵢ) * (hs / kₛ + hi / kᵢ)
        state.G = hₑ < e_ε / 2 ? 1.0 : 1 + log(2hₑ / e_ε) / 2

        # Snowfall, only below freezing (Semtner); always in our runs
        rate = semtner_monthly(semtner_snow_depth, t) * ρs / (semtner_month_days * days)
        fill!(parent(snowfall), ours || !melting ? rate : 0.0)
        return nothing
    end

    simulation = Simulation(model, Δt = 8hours, stop_time = years * semtner_year, verbose = false)
    simulation.callbacks[:update] = Callback(semtner_update!, IterationInterval(1))
    record = NTuple{6, Float64}[]
    function semtner_save(sim)
        m = sim.model
        push!(record, (m.clock.time / days, Float64(first(m.ice_thickness)), Float64(first(m.snow_thickness)),
                       semtner_surface_temperature(m), state.albedo, state.G))
    end
    simulation.callbacks[:save] = Callback(semtner_save, IterationInterval(3))   # daily
    run!(simulation)
    return record
end

semtner_cases = ("s1", "s7", "s12", "s13", "s14", "s15", "s1_q64", "s1_fmm", "s1_itd5", "ours")
semtner_target = Dict("s1" => 2.89, "s7" => 2.43, "s12" => 5.04, "s13" => 3.76, "s14" => 1.72, "s15" => 0.97)
semtner_records = Dict(case => semtner_run(case) for case in semtner_cases)

println("Last 5 of 40 years (360-day). Semtner zero-layer target: his Table 3. His Fig. 9: s1 range ≈ 0.5 m.")
println("case       target   mean h   min h   max h   range   max hs   mean G")
for case in semtner_cases
    last5 = filter(r -> r[1] > 35 * 360, semtner_records[case])
    h = [r[2] for r in last5]; hs = [r[3] for r in last5]; G = [r[6] for r in last5]
    target = haskey(semtner_target, case) ? @sprintf("%6.2f", semtner_target[case]) : "     –"
    @printf("%-9s  %s  %6.2f  %6.2f  %6.2f  %6.2f  %7.2f  %6.2f\n", case, target, sum(h) / length(h),
            minimum(h), maximum(h), maximum(h) - minimum(h), maximum(hs), sum(G) / length(G))
end

open("semtner_column.csv", "w") do io
    println(io, "case,day,h,hs,T,albedo,G")
    for case in semtner_cases, r in semtner_records[case]
        @printf(io, "%s,%.1f,%.5f,%.5f,%.3f,%.4f,%.4f\n", case, r...)
    end
end
println("Daily values: semtner_column.csv")
