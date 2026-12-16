"""Maps of the Mehlmann et al. (2021) benchmark at day 2 from sandbox/mehlmann_benchmark.jl output.

Usage: python3 mehlmann_plot.py mehlmann_*.jld2
Writes mehlmann_shear.png (shear deformation, log10 s⁻¹ from −8 to −4, greys, as in the paper's Fig. 6; one panel
per case) and mehlmann_thickness.png (thickness, and concentration 0.75–1 in blues as in Fig. 6). Needs h5py and matplotlib (JLD2 files are HDF5).
"""
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

files = sorted(sys.argv[1:], key=lambda f: (-float(f.split("_")[1].replace("km", "")), f))
if not files:
    sys.exit(__doc__)

def load(path):
    with h5py.File(path, "r") as f:
        # Julia arrays are column-major: h5py sees them transposed, i.e. [j, i] = [y, x]
        return {k: np.array(f[k]) for k in ("h", "A", "shear", "divergence")}, path[len("mehlmann_"):-len(".jld2")]

cases = [load(f) for f in files]
n = len(cases)
cols = min(n, 4)
rows = (n + cols - 1) // cols
extent = (0, 512, 0, 512)

fig, axes = plt.subplots(rows, cols, figsize=(4 * cols, 4 * rows), squeeze=False)
for ax, (d, name) in zip(axes.flat, cases):
    im = ax.imshow(d["shear"], origin="lower", extent=extent, norm=LogNorm(1e-8, 1e-4), cmap="Greys")
    ax.set_title(name)
    ax.set_xlabel("x (km)")
    ax.set_ylabel("y (km)")
for ax in axes.flat[n:]:
    ax.axis("off")
fig.colorbar(im, ax=axes, shrink=0.8, label="shear deformation (s$^{-1}$)")
fig.savefig("mehlmann_shear.png", dpi=150)

fig, axes = plt.subplots(2, n, figsize=(3.2 * n, 6.4), squeeze=False)
for k, (d, name) in enumerate(cases):
    a = axes[0, k].imshow(d["h"], origin="lower", extent=extent, vmin=0.25, vmax=0.45, cmap="cividis")
    axes[0, k].set_title(name)
    b = axes[1, k].imshow(d["A"], origin="lower", extent=extent, vmin=0.75, vmax=1.0, cmap="Blues_r")
fig.colorbar(a, ax=axes[0, :], shrink=0.8, label="h (m)")
fig.colorbar(b, ax=axes[1, :], shrink=0.8, label="A")
fig.savefig("mehlmann_thickness.png", dpi=150)
print("Wrote mehlmann_shear.png, mehlmann_thickness.png")
