# Wind → slab ice → ocean: the coupled Ekman problem (15 Dec 2026)

- `ice_ekman_note.pdf` (source `ice_ekman_note.tex`, figures `fig_*.pdf`): derivation and results. Ice speed =
  ocean surface current + slip; the drag ratio Cₐ/Cw sets only the slip; the ice–ocean drag computed from roughness
  (log law, mixing-length ocean) gives back Cw ≈ 5e-3 and ~23° turning for z₀ ≈ 5 cm; a fixed Cw against the top
  cell is grid dependent (1.24× too fast at 1 m, 1.08× at 4 m); plan for the column test.
- `ice_ekman.py`: steady solution with constant K (continuous and finite-volume). `python3 ice_ekman.py`.
- `ice_obl.py`: mixing-length ocean, only z₀ given; bulk drag and turning; grid test. `python3 ice_obl.py`.
- `figures.py`: the note's figures.

The Oceananigans column with prognostic ice is `../ice_ekman_column.jl`.
