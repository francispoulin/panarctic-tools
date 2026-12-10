# Slide 10: bottom drag and the gateways, Sep–Oct 2004 twins (7.5 km nz50), from claude/handoff-2026-12-09.md and -09b.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties as FP
R, B = FP(fname="RobotoRegular.ttf"), FP(fname="RobotoBold.ttf")
navy, grey = "#1F2A44", "#5A5A5A"
sep_c, oct_c, glorys_c = "#0072B2", "#D55E00", "#404040"
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.9), dpi=300, gridspec_kw=dict(width_ratios=[1, 1.1], wspace=0.32))
fig.patch.set_alpha(0)
for a in (a1, a2):
    a.spines[["top", "right"]].set_visible(False)
    for s in a.spines.values(): s.set_color(grey)
    a.tick_params(colors=navy, labelsize=11)
    for t in a.get_xticklabels() + a.get_yticklabels(): t.set_fontproperties(R)

# Left: Bering inflow against bottom drag
cd = ["3e-3\n(old default)", "1e-3\n(NEMO)", "5e-4"]
x = [0, 1, 2]
sep, octo = [0.87, 0.99, 1.05], [1.15, 1.33, 1.42]
a1.plot(x, sep, "-o", color=sep_c, ms=8, lw=2.5, label="September")
a1.plot(x, octo, "-s", color=oct_c, ms=8, lw=2.5, label="October")
a1.plot([-0.3, 2.1], [1.11, 1.11], color=sep_c, ls=":", lw=1.8); a1.plot([-0.3, 2.1], [1.37, 1.37], color=oct_c, ls=":", lw=1.8)
a1.text(2.15, 1.11, "GLORYS12", color=sep_c, va="center", fontproperties=R, fontsize=10)
a1.text(2.15, 1.37, "GLORYS12", color=oct_c, va="center", fontproperties=R, fontsize=10)
a1.set_xticks(x); a1.set_xticklabels(cd, fontproperties=R, fontsize=11, color=navy)
a1.set_xlim(-0.3, 2.75); a1.set_ylim(0.75, 1.5)
a1.set_ylabel("Bering inflow (Sv)", fontproperties=R, fontsize=12, color=navy)
a1.set_title("Bering: drag sets the inflow", fontproperties=B, fontsize=14, color=navy, loc="left")
leg = a1.legend(frameon=False, prop=R, loc="upper left", fontsize=10)
a1.set_xlabel("bottom drag coefficient", fontproperties=R, fontsize=12, color=navy)

# Right: change in transport into the Arctic, drag 3e-3 → 1e-3
gates = ["Bering", "BSO", "Davis", "Fram"]
d_sep = [0.12, 0.06, 0.02, -0.16]
d_oct = [0.18, 0.07, -0.01, -0.25]
xs = range(len(gates)); w = 0.36
a2.bar([i - w/2 for i in xs], d_sep, w, color=sep_c, label="September")
a2.bar([i + w/2 for i in xs], d_oct, w, color=oct_c, hatch="//", edgecolor="white", label="October")
a2.axhline(0, color=navy, lw=1)
a2.set_xticks(list(xs)); a2.set_xticklabels(gates, fontproperties=R, fontsize=12, color=navy)
a2.set_ylabel("change with NEMO's drag (Sv, into the Arctic)", fontproperties=R, fontsize=12, color=navy)
a2.set_title("Where the extra water goes", fontproperties=B, fontsize=14, color=navy, loc="left")
a2.text(2, 0.05, "Davis:\nno change", ha="center", fontproperties=R, fontsize=10, color=grey)
a2.legend(frameon=False, prop=R, loc="lower left", fontsize=10)
a2.set_ylim(-0.32, 0.25)
fig.savefig("drag_twins.png", transparent=True, bbox_inches="tight")
