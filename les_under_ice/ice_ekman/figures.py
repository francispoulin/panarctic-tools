import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import ice_ekman as E, ice_obl as O
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
navy, grey, orange, teal = "#1f3b73", "#7f7f7f", "#d9822b", "#2a9d8f"

# Fig 1: hodograph of the ocean velocity + ice velocity (constant K and resolved OBL)
fig, ax = plt.subplots(1, 2, figsize=(9, 4.6))
r = E.solve(dz_top=0.25, K=0.01); zc, U = r["prof"]
ax[0].plot(U.real, U.imag, color=navy, label="ocean, constant K = 0.01 m²/s")
ax[0].plot([0, r["Ui"].real], [0, r["Ui"].imag], color=orange, lw=2, label="ice")
for zz in (2, 6, 12, 24):
    k = np.argmin(abs(zc+zz)); ax[0].plot(U[k].real, U[k].imag, "o", color=navy, ms=3)
    ax[0].annotate(f"{zz} m", (U[k].real, U[k].imag), xytext=(4, -10), textcoords="offset points", fontsize=8)
o = O.solve(z0=3e-2)
ax[0].plot(o["U"].real, o["U"].imag, color=teal, label="ocean, mixing length, z₀ = 3 cm")
ax[0].plot([0, o["Ui"].real], [0, o["Ui"].imag], color=orange, lw=2, ls="--", label="ice (mixing length)")
ax[0].arrow(0, 0, 0.1, 0, color=grey, width=0.002); ax[0].text(0.1, 0.01, "wind", color=grey)
ax[0].set_aspect("equal"); ax[0].set_xlabel("u (m/s), along the wind"); ax[0].set_ylabel("v (m/s)")
ax[0].set_title("Velocities seen from above (wind 10 m/s)"); ax[0].legend(fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.18), ncol=2, frameon=False)

# Fig 1b: ice speed split into ocean surface current and slip vs K
Ks = np.geomspace(0.002, 0.1, 30)
for Ca, ls in ((1.63e-3, "-"), (0.8e-3, "--")):
    sp = [E.solve(K=K, Ca=Ca) for K in Ks]
    ax[1].plot(Ks, [abs(s["Ui"]) for s in sp], color=orange, ls=ls, label=f"ice, C_a = {Ca:.2g}")
    ax[1].plot(Ks, [abs(s["U0"]) for s in sp], color=navy, ls=ls, label=f"ocean surface, C_a = {Ca:.2g}")
    ax[1].plot(Ks, [abs(s["slip"]) for s in sp], color=grey, ls=ls, label=f"slip, C_a = {Ca:.2g}")
ax[1].set_xscale("log"); ax[1].set_xlabel("eddy viscosity K (m²/s)"); ax[1].set_ylabel("speed (m/s)")
ax[1].set_title("Constant K: what sets the ice speed"); ax[1].legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig("fig_hodograph.pdf"); fig.savefig("fig_hodograph.png", dpi=130)

# Fig 2: roughness -> bulk drag and turning
z0s = np.geomspace(1e-4, 1.5e-1, 14)
rs = [O.solve(z0=z) for z in z0s]
fig, ax = plt.subplots(1, 3, figsize=(10, 3.3))
ax[0].plot(z0s, [r["Cw_bulk"]*1e3 for r in rs], color=navy); ax[0].axhline(5, color=grey, ls=":")
ax[0].set_ylabel("bulk C_w (×10⁻³)"); ax[0].text(1.2e-4, 5.2, "5×10⁻³ (model constant)", color=grey, fontsize=8)
ax[1].plot(z0s, [-r["beta"] for r in rs], color=navy); ax[1].set_ylabel("stress turning angle (°)")
ax[2].plot(z0s, [10*abs(r["Ui"]) for r in rs], color=orange); ax[2].set_ylabel("ice speed (% of wind)")
for a in ax: a.set_xscale("log"); a.set_xlabel("under-ice roughness z₀ (m)")
fig.suptitle("Computed from roughness alone (mixing-length ocean, wind 10 m/s, h = 1.5 m)", fontsize=10)
fig.tight_layout(); fig.savefig("fig_roughness.pdf"); fig.savefig("fig_roughness.png", dpi=130)
print("ok")
