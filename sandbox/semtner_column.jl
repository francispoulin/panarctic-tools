# Semtner (1976) / Maykut & Untersteiner (1971) ice column with ClimaSeaIce: the thermodynamics against LIM2's reference
#
# LIM2's thermodynamics is Semtner's (1976) three-layer model; ClimaSeaIce's is Semtner's zero-layer model (his
# appendix). Semtner tuned both against Maykut & Untersteiner's (1971, "MU") standard case. Published numbers:
#   MU standard case: equilibrium mean thickness 2.88 m (annual ablation ~0.4 m)
#   Semtner three-layer: within 0.22 m of MU on average; zero-layer: within 0.24 m, but with an exaggerated seasonal
#   range (zero-layer 1.49 m vs three-layer 0.96 m in Zhang & Rothrock 2001's version of this test)
#
# Forcing: Semtner's Table 1 (Fletcher 1965) as in ClimaSeaIce's `examples/arctic_basin_seasonal_cycle.jl` (with its
# 2 % Stefan–Boltzmann constant and its albedo 0.75 frozen / 0.64 melting), 30-day months, 8-hour steps, 40 years.
# Added here, as in MU's standard case: snowfall (30 cm from 20 Aug to 30 Oct, 5 cm Nov–Apr, 5 cm in May) and an ocean
# heat flux of 2 W/m² into the ice bottom.
#
# Cases:
#   example     the ClimaSeaIce example: no snow, no ocean heat
#   mu          MU standard case (snow, 2 W/m²), conduction through the mean thickness (our runs)
#   mu_s4       as mu with ice salinity 4 (our runs; melting point −0.22 °C)
#   mu_itd      as mu with conduction through a sub-grid thickness distribution (UniformThicknessDistribution,
#               5 categories: factor 1.79, the value ClimaSeaIce's docstring gives for LIM and SI3), ice and snow
#   mu_noocean  as mu without the ocean heat flux
#
# Run (CPU, a few minutes), in a folder whose environment has ClimaSeaIce (e.g. a PanArcticShenanigans worktree):
#   @eval module Semtner1; include("../panarctic-tools/sandbox/semtner_column.jl"); end
# Prints, per case, statistics of the last 5 years: mean, minimum, maximum and range of the ice thickness, maximum
# snow depth, and the annual mean of the top temperature; writes semtner_column.csv (daily h, hs, T of every case).

using Oceananigans
using Oceananigans.Units
using Oceananigans.Units: Time
using ClimaSeaIce
using ClimaSeaIce.SeaIceThermodynamics: ConductiveFlux, UniformThicknessDistribution,
                                        sea_ice_slab_thermodynamics, snow_slab_thermodynamics
using Printf

const semtner_month_days = 30
const semtner_year = 12 * semtner_month_days * days
const semtner_times = (15:30:345) .* days

# Semtner's Table 1, kcal m⁻² per month, downward positive in the example's sign convention (fluxes into the ice < 0)
const semtner_shortwave = - [0, 0, 1.9, 9.9, 17.7, 19.2, 13.6, 9.0, 3.7, 0.4, 0, 0] .* 1e4
const semtner_longwave  = - [10.4, 10.3, 10.3, 11.6, 15.1, 18.0, 19.1, 18.7, 16.5, 13.9, 11.2, 10.9] .* 1e4
const semtner_sensible  = - [1.18, 0.76, 0.72, 0.29, -0.45, -0.39, -0.30, -0.40, -0.17, 0.1, 0.56, 0.79] .* 1e4
const semtner_latent    = - [0, -0.02, -0.03, -0.09, -0.46, -0.70, -0.64, -0.66, -0.39, -0.19, -0.01, -0.01] .* 1e4
const semtner_kcal_to_W = 4184 / (semtner_month_days * days)

# MU snowfall as snow depth per 30-day month (m): 30 cm from 20 Aug to 30 Oct (71 days), 5 cm Nov–Apr, 5 cm in May
const semtner_snow_depth = let d = zeros(12)
    d[8] = 0.30 * 11 / 71; d[9] = 0.30 * 30 / 71; d[10] = 0.30 * 30 / 71
    for m in (11, 12, 1, 2, 3, 4)
        d[m] = 0.05 / 6
    end
    d[5] = 0.05
    d
end

function semtner_series(grid, values)
    fts = FieldTimeSeries{Nothing, Nothing, Nothing}(grid, semtner_times;
                                                     time_indexing = Oceananigans.OutputReaders.Cyclical())
    for (n, v) in enumerate(values)
        set!(fts[n], [v])
    end
    return fts
end

@inline semtner_flux(i, j, grid, Tₛ, clock, fields, fts) = fts[i, j, 1, Time(clock.time)]

@inline function semtner_solar_flux(i, j, grid, Tₛ, clock, fields, fts)
    Q = fts[i, j, 1, Time(clock.time)]
    α = ifelse(Tₛ < -0.1, 0.75, 0.64)
    return Q * (1 - α)
end

function semtner_model(case)
    grid = RectilinearGrid(size = (), topology = (Flat, Flat, Flat))
    top_heat_flux = (FluxFunction(semtner_solar_flux; parameters = semtner_series(grid, semtner_shortwave .* semtner_kcal_to_W)),
                     FluxFunction(semtner_flux; parameters = semtner_series(grid, semtner_longwave .* semtner_kcal_to_W)),
                     FluxFunction(semtner_flux; parameters = semtner_series(grid, semtner_sensible .* semtner_kcal_to_W)),
                     FluxFunction(semtner_flux; parameters = semtner_series(grid, semtner_latent .* semtner_kcal_to_W)),
                     RadiativeEmission(emissivity = 1, stefan_boltzmann_constant = 5.67e-8 * 1.02))

    case == "example" && return SeaIceModel(grid; top_heat_flux)

    ρs = 330.0
    snowfall = semtner_series(grid, semtner_snow_depth .* ρs ./ (semtner_month_days * days))   # kg m⁻² s⁻¹
    bottom_heat_flux = case == "mu_noocean" ? 0.0 : 2.0
    ice_salinity = case == "mu_s4" ? 4.0 : 0.0
    itd_shape = case == "mu_itd" ? UniformThicknessDistribution(Float64; categories = 5) : nothing

    ice_thermodynamics = sea_ice_slab_thermodynamics(grid; internal_heat_flux = ConductiveFlux(Float64; conductivity = 2.0, itd_shape))
    snow_thermodynamics = snow_slab_thermodynamics(grid; conductivity = 0.31, itd_shape)

    return SeaIceModel(grid; top_heat_flux, bottom_heat_flux, ice_salinity, snow_density = ρs,
                       ice_thermodynamics, snow_thermodynamics, snowfall)
end

function semtner_run(case; years = 40)
    model = semtner_model(case)
    set!(model, h = 0.3, ℵ = 1)
    simulation = Simulation(model, Δt = 8hours, stop_time = years * semtner_year, verbose = false)
    record = Tuple{Float64, Float64, Float64, Float64}[]
    hs_of(m) = isnothing(m.snow_thickness) ? 0.0 : Float64(first(m.snow_thickness))
    # The surface temperature: the snow's top when there is snow thermodynamics, else the ice's top
    surface(m) = isnothing(m.snow_thermodynamics) ? m.ice_thermodynamics.top_surface_temperature :
                                                    m.snow_thermodynamics.top_surface_temperature
    function semtner_save(sim)
        m = sim.model
        push!(record, (m.clock.time / days, Float64(first(m.ice_thickness)), hs_of(m), Float64(first(surface(m)))))
    end
    simulation.callbacks[:save] = Callback(semtner_save, IterationInterval(3))   # daily
    run!(simulation)
    return record
end

semtner_cases = ("example", "mu", "mu_s4", "mu_itd", "mu_noocean")
semtner_records = Dict(case => semtner_run(case) for case in semtner_cases)

println("Last 5 years of 40 (360-day years). MU standard case: mean 2.88 m; zero-layer range ~1.5 m (three-layer ~1.0 m)")
println("case          mean h   min h   max h   range   max hs   mean T (°C)")
for case in semtner_cases
    rec = semtner_records[case]
    last5 = filter(r -> r[1] > 35 * 360, rec)
    h = [r[2] for r in last5]; hs = [r[3] for r in last5]; T = [r[4] for r in last5]
    @printf("%-12s  %6.2f  %6.2f  %6.2f  %6.2f  %7.2f  %10.1f\n", case, sum(h) / length(h), minimum(h), maximum(h),
            maximum(h) - minimum(h), maximum(hs), sum(T) / length(T))
end

open("semtner_column.csv", "w") do io
    println(io, "case,day,h,hs,T")
    for case in semtner_cases, r in semtner_records[case]
        @printf(io, "%s,%.1f,%.5f,%.5f,%.3f\n", case, r...)
    end
end
println("Daily values: semtner_column.csv")
