# Figures for the ECCC talk, 14 December 2026

"A pan-Arctic regional ocean–sea ice model in NumericalEarth: GPU simulations using open data". Outline:
project doc `claude/talk-outline-2026-12-14.md`.

Everything needed to remake the figures is here: the scripts, the list of runs and data (`runs.toml`), and the
figures themselves (`figures/`, PNG at 2× and PDF, plus a `.md` table of the numbers behind each figure for the
speaker notes). The scripts read the small reports the analysis scripts write into each run folder; they never read
model output directly (except `fig_domain_map.jl`, which reads GEBCO), so they run in a minute or two.

## Layout

| File | What |
|---|---|
| `runs.toml` | Paths: the PanArcticShenanigans worktree, GEBCO, the GLORYS reference report; where to look for runs |
| `common.jl` | Run discovery, readers for the report tables, plotting style (fonts, one colour per grid spacing) |
| `fig_domain_map.jl` | `domain_map` (slide 4, with title and captions), `domain_map_clean` (no title or captions, boundary names on the map, larger colour bar) |
| `fig_evp_convergence.jl` | `evp_convergence` (sea-ice model slide or extra): ice-velocity error against EVP substeps by region (own marker and label per region); numbers typed in from the 27 Nov test |
| `fig_gateways.jl` | `gateways_annual` (slides 7, 9), `gateway_blocks_{davis,fram,bso,bering}` (slides 8, 11) |
| `fig_year_to_year.jl` | `transports_year1_year2` (slide 12), `eke_resolution` (slides 12, 16, 19) |
| `fig_title_ice_drift.jl` | `title_ice_drift_light`, `_dark` (slide 1: no text, transparent outside 65°N), `ice_drift_glorys_clean` (body slide): GLORYS12 mean ice drift Sep 2005 – Aug 2006, from the .jld2 `analysis/ice_drift.jl` wrote |
| `fig_sea_ice.jl` | `sea_ice_regions` (slide 7): Kara / Nordic Seas / Amerasian Basin, extent vs NOAA/NSIDC CDR (model on the CDR's columns) and volume vs GLORYS12, monthly means, reference hindcast; `.md` with the numbers |
| `fig_ice_drift_compare.jl` | `ice_drift_compare` (slide 8), `ice_drift_compare_caa` (slide 9: Archipelago zoom, 0–5 cm/s): model and GLORYS12 mean ice drift, Sep 2005 – Aug 2006, side by side on one colour scale, from the .jld2 of `analysis/ice_drift.jl --model`; `.md` with mean speeds |
| `fig_twin_story.jl` | `twin_story_maps_<yyyy-mm>` (slide 15): the twins on the Arctic ice pack only (reference ≥ 15 % ice, north of 66°N), places labelled; ice speed and η minus its pack mean, reference and twin − reference; the head line drawn. `twin_story_head_<yyyy-mm>`: η + pᵃ/(ρ₀g) along Beaufort Gyre → Parry Channel → northern Baffin Bay, relative to archipelago.jl's baffin_north box, one line per run, and GLORYS12. `twin_story_line_<yyyy-mm>`: where that line is, on the reference's and GLORYS12's sea level (same colour scale). Reads model output (one month); `twin_story_month = Date(2004, 12)` |
| `fig_twin_transports.jl` | `twin_transports` (slide 15): monthly Lancaster, Davis, Fram, Bering per run and GLORYS12, from each run's `arctic_budget_*.jld2`; `lancaster_head_conductance` (extra, replaces `slide11_lancaster.png`): head × conductance = outflow, model / GLORYS12, from each run's `archipelago.md` |
| `make_all.jl` | Runs all of them |
| `figures/` | The output |

Runs are found by name (`runs.toml`, `[[sources]]`): every hindcast folder `hindcast_2004_2006_nemo_nz*_core_prc*` and
every twin `caa_*km_nemo_core`. Spacing and levels come from the name. A run without a report is skipped with a
warning, so the figures can be remade whenever another run is analysed.

## Making the figures

On pelee, in the `glorysdl` REPL (CPU; it runs in `panarctic-figures` with `julia --project=.`):

```julia
include("/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools/Poulin_Slides/2026-12-14_ECCC/make_all.jl")
```

Then commit the figures from the panarctic-tools clone:

```
cd /mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools
git add Poulin_Slides && git commit -m "Talk figures" && git push
```

## Inputs each figure needs (run in the same REPL first)

| Report, in each run folder | Made by | Used by |
|---|---|---|
| `tsubouchi_comparison.md` | `analysis/tsubouchi_comparison.jl <config> --output-dir <run folder>` | `fig_gateways.jl`, `fig_year_to_year.jl` |
| `eddy_energy_2004-09-01_2004-10-31.md` | `analysis/eddy_energy.jl <config> --from 2004-09-01 --to 2004-10-31 --output-dir <run folder>` | `fig_year_to_year.jl` (year 1) |
| `eddy_energy_2005-09-01_2005-10-31.md` | the same with 2005 | `fig_year_to_year.jl` (year 2; twins: already done) |

GLORYS's transports for the hindcasts' months: the PRC reports have no GLORYS column (its stored GLORYS transports are
for other settings). `analysis/validation_diagnostics.jl GLORYS --run <PRC config>` computes them once for all the
hindcasts (same sections and reference values); then rerun `tsubouchi_comparison.jl` on each run. Until then the
GLORYS values on Tsubouchi et al.'s blocks come from the test-098 report (`glorys_report` in runs.toml).

## Runs on Nibi (5 km, 4 km)

Only the reports are needed on pelee: put each run's reports in
`/mnt/autofs/bow.math/scratch/fpoulin/results/panarctic/nibi/<run folder name>/` (the `[[sources]]` entry for Nibi),
keeping the run's folder name, so that spacing and levels are read from it.

## Still to add

- Slide 20: map of S < 0 (Gulf of Ob) from `analysis/salinity_extremes.jl`, once it is in `panarctic-figures`.
- Slide 17: ζ/f at ~100 m, 10 vs 5 km (`eddy_energy_compare.jl` makes it; to be restyled here).

**Figures are readable without colour:** every colour-coded series also has its own marker or line style (grid spacings: `spacing_markers` in `common.jl`), and lines are labelled directly where that fits.
