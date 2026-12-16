"""Maps of the Mehlmann et al. (2021) benchmark at day 2 from sandbox/mehlmann_benchmark.jl output.

Usage: python3 mehlmann_plot.py mehlmann_*.bin
Writes mehlmann_shear.png (shear deformation, log10 s⁻¹ from −8 to −4, greys, as in the paper's Fig. 6; one panel
per case) and mehlmann_thickness.png (thickness, and concentration 0.75–1 in blues as in Fig. 6). Needs numpy and matplotlib.
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

files = sorted(sys.argv[1:], key=lambda f: (-float(f.split("/")[-1].split("_")[1].replace("km", "")), f))
if not files:
    sys.exit(__doc__)

def load(path):
    # Two Int64 sizes (Nx, Ny), then h, A, shear, divergence as Float64, column-major: read as [y, x]
    with open(path, "rb") as f:
        nx, ny = np.fromfile(f, dtype="<i8", count=2)
        data = np.fromfile(f, dtype="<f8").reshape(4, ny, nx)
    name = path.split("/")[-1][len("mehlmann_"):-len(".bin")]
    return dict(zip(("h", "A", "shear", "divergence"), data)), name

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
