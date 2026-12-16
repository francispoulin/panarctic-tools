"""LKF counts and total lengths for the Mehlmann et al. (2021) benchmark, with the paper's own pipeline.

Reproduces the processing of the paper's analysis notebook (Mendeley Data doi:10.17632/kj58y3sdtk.1,
analysis/Analysis.ipynb): each shear field is interpolated linearly onto a 256 × 256 grid over the unit square
(2 km pixels), its 4-pixel border is dropped, and Hutter et al.'s (2019) detection runs with
cor_fac = Δx / 2 km × 1.2, kernels 5 and 1 × cor_fac, minimum length 4 × cor_fac, DoG threshold 0.1. Total length is
the sum of the segment lengths in pixels × 2 km. The paper's notebook gives, for comparison (number; length in km;
2 / 4 / 8 km):  MITgcm (C-grid) 51 / 31 / 7, 5066 / 3640 / 1647;  CICE (B-grid) 73 / 25 / 14, 6266 / 3234 / 1900.

Usage:
  python3 mehlmann_lkf.py <unzipped Mendeley folder> [mehlmann_*.bin ...]
Uses <folder>/analysis/lkf_tools/lkf_detection.py (GPL, not copied here). Recomputes MITgcm and CICE from the
folder's fields as a check of the pipeline, then our runs from sandbox/mehlmann_benchmark.jl's .bin files.
Writes mehlmann_lkf.png (shear, log10 s⁻¹ from −8 to −4, with the detected LKFs).
"""
import os
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import griddata
from scipy.io import netcdf_file

warnings.filterwarnings("ignore")

folder = sys.argv[1]
# Accept the unzipped folder or any folder above it (unzip may add a top-level directory)
for root, dirs, _ in os.walk(folder):
    if os.path.isfile(os.path.join(root, "analysis", "lkf_tools", "lkf_detection.py")):
        folder = root
        break
else:
    sys.exit(f"No analysis/lkf_tools/lkf_detection.py under {folder}: unzip kj58y3sdtk-1.zip there first")


def load_lkf_detection(path):
    """lkf_detection.py predates NumPy 2: np.NaN is gone, and np.where of a 0-d condition (a squeezed one-element
    array) is an error. Loaded with both fixed in memory; the file itself is not changed."""
    import types
    source = open(path).read().replace("np.where(", "_where_1d(")
    module = types.ModuleType("lkf_detection")
    module.__file__ = path
    np.NaN = np.nan
    module._where_1d = lambda c, *a: np.where(np.atleast_1d(c), *a) if not a else np.where(c, *a)
    exec(compile(source, path, "exec"), module.__dict__)
    return module


lkf = load_lkf_detection(os.path.join(folder, "analysis", "lkf_tools", "lkf_detection.py"))

x, y = np.meshgrid(np.linspace(0, 1, 256), np.linspace(0, 1, 256))
points = np.hstack([x.reshape(-1, 1), y.reshape(-1, 1)])


def to_common_grid(shear):
    """shear: [y, x] array on a uniform grid over the domain; as the notebook's netcdf branch"""
    xi, yi = np.meshgrid(np.linspace(0, 1, shear.shape[0]), np.linspace(0, 1, shear.shape[1]))
    grid = np.hstack([xi.reshape(-1, 1), yi.reshape(-1, 1)])
    return griddata(grid, shear.flatten(), points, method="linear").reshape(x.shape)


def detect(shear, resolution_km):
    cor_fac = resolution_km / 2 * 1.2
    field = np.full(shear.shape, np.nan)
    field[4:-4, 4:-4] = shear[4:252, 4:252]
    lkfs = lkf.lkf_detect_eps(field, max_kernel=5 * cor_fac, min_kernel=1 * cor_fac, lmin=4 * cor_fac,
                              dog_thres=0.1)
    length = sum(np.sum(np.sqrt(np.sum(np.diff(f, axis=1) ** 2, axis=0))) for f in lkfs) * 2
    return field, lkfs, length


cases = []
for model, pattern, variable, crop in (("MITgcm", "MITgcm/2min/mitgcm{}km_96.cdf", "SIshear", False),
                                       ("CICE", "CICE/2min/ice{}km_inst.1997-01-03-00000.nc", "shear", True)):
    for res in (8, 4, 2):
        with netcdf_file(os.path.join(folder, pattern.format(res)), "r", mmap=False) as f:
            data = np.array(f.variables[variable][:]).squeeze().astype(float)
        if crop:
            data = data[2:-2, 2:-2]
        if model == "CICE":
            data *= 10 ** (-2 - np.log10(86400))    # the notebook's unit correction (% per day → s⁻¹)
        cases.append((f"{model} {res}km", res, data))

for path in sys.argv[2:]:
    with open(path, "rb") as f:
        nx, ny = np.fromfile(f, dtype="<i8", count=2)
        data = np.fromfile(f, dtype="<f8").reshape(4, ny, nx)
    name = os.path.basename(path)[len("mehlmann_"):-len(".bin")]
    res = float(name.split("_")[0].replace("km", ""))
    cases.append((f"ours {name}", res, data[2]))

print(f"{'case':24s} {'LKFs':>5s} {'length km':>10s}")
results = []
for name, res, shear in cases:
    field, lkfs, length = detect(to_common_grid(shear), res)
    results.append((name, field, lkfs))
    print(f"{name:24s} {len(lkfs):5d} {length:10.0f}")

cols = 6
rows = (len(results) + cols - 1) // cols
fig, axes = plt.subplots(rows, cols, figsize=(2.6 * cols, 2.6 * rows), squeeze=False)
for ax, (name, field, lkfs) in zip(axes.flat, results):
    ax.pcolormesh(np.log10(field), vmin=-8, vmax=-4, cmap="Greys")
    for f in lkfs:
        ax.plot(f[1, :], f[0, :], lw=0.6)
    ax.set_title(f"{name}: {len(lkfs)}", fontsize="small")
    ax.set_axis_off()
for ax in axes.flat[len(results):]:
    ax.axis("off")
fig.tight_layout()
fig.savefig("mehlmann_lkf.png", dpi=150)
print("Wrote mehlmann_lkf.png")
