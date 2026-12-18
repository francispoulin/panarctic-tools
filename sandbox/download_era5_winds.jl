# Download ERA5's 10 m winds (u10, v10), 3-hourly (00, 03, …, 21 UTC, JRA55-do's times), over 43°N to the pole, for
# PanArcticShenanigans' analysis/wind_stress_over_ice.jl (patch 292) and a possible ERA5-wind twin. Month by month and
# variable by variable, so a stopped download resumes where it stopped (existing files are skipped).
#
# Needs CDS credentials (CDSAPI_URL and CDSAPI_KEY in the environment, or ~/.cdsapirc) and CopernicusClimateDataStore, which PanArcticShenanigans does not list: run it in
# NumericalEarth's test environment, after `ocean_setup` (so the files go to NUMERICALEARTH_DATA_DIRECTORY/ERA5):
#
#   cd /mnt/autofs/bow.math/scratch/fpoulin/software/NumericalEarth.jl
#   julia --project=test ../panarctic-tools/sandbox/download_era5_winds.jl 2005-09-01 2005-11-01
#
# Dates: from the first day up to, not including, the second. The box must stay the same as WIND_STRESS_ERA5_REGION in
# analysis/wind_stress_over_ice.jl: the file names include it.

using NumericalEarth, Dates, CopernicusClimateDataStore
using NumericalEarth.DataWrangling: Metadata, BoundingBox
using NumericalEarth.DataWrangling.ERA5: ERA5HourlySingleLevel
import Downloads

haskey(ENV, "NUMERICALEARTH_DATA_DIRECTORY") ||
    error("NUMERICALEARTH_DATA_DIRECTORY is not set: run ocean_setup first (else the files go into the Julia depot)")
# CopernicusClimateDataStore's read_cds_credentials: CDSAPI_URL and CDSAPI_KEY, else ~/.cdsapirc, else
# ~/.config/era5cli/cds_key.txt (CDS, the Climate Data Store: not the Copernicus Marine login used for GLORYS)
(haskey(ENV, "CDSAPI_URL") && haskey(ENV, "CDSAPI_KEY")) || isfile(joinpath(homedir(), ".cdsapirc")) ||
    isfile(joinpath(homedir(), ".config", "era5cli", "cds_key.txt")) ||
    error("No CDS credentials: set CDSAPI_URL and CDSAPI_KEY, or write ~/.cdsapirc")
length(ARGS) == 2 || error("Usage: download_era5_winds.jl <first day> <last day, not included>, e.g. 2005-09-01 2005-11-01")

era5_wind_region = BoundingBox(longitude = (-180, 180), latitude = (43, 90))
era5_wind_from, era5_wind_to = DateTime(ARGS[1]), DateTime(ARGS[2])
era5_wind_months = Date(era5_wind_from):Month(1):Date(era5_wind_to - Hour(3))

for month_start in era5_wind_months, name in (:eastward_velocity, :northward_velocity)
    first_time = max(DateTime(month_start), era5_wind_from)
    last_time  = min(DateTime(month_start + Month(1)), era5_wind_to) - Hour(3)
    dates = collect(first_time:Hour(3):last_time)
    metadata = Metadata(name; dataset = ERA5HourlySingleLevel(), dates, region = era5_wind_region)
    @info "ERA5 $name, $(Dates.format(month_start, "yyyy-mm")): $(length(dates)) times"
    Downloads.download(metadata)
end
@info "ERA5 10 m winds done, $(ARGS[1]) to $(ARGS[2]), in $(joinpath(ENV["NUMERICALEARTH_DATA_DIRECTORY"], "ERA5"))"
