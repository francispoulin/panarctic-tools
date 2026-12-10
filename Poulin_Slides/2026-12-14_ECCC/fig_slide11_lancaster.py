# Slide 11: Lancaster Sound. Left: half forcing, half resistance (hindcast year 2, Sep–Oct 2005, model / GLORYS12).
# Right: the head and the transport drop within a month (4-month twin, Sep–Dec 2004). Numbers: claude/handoff-2026-12-09b.md.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties as FP
R, B = FP(fname="RobotoRegular.ttf"), FP(fname="RobotoBold.ttf")
navy, grey, model_c, glorys_c = "#1F2A44", "#5A5A5A", "#D55E00", "#0072B2"
fig = plt.figure(figsize=(9.2, 4.0), dpi=300); fig.patch.set_alpha(0)
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.15], wspace=0.35, hspace=0.25)
a1 = fig.add_subplot(gs[:, 0]); a2 = fig.add_subplot(gs[0, 1]); a3 = fig.add_subplot(gs[1, 1], sharex=a2)
def style(a):
    a.spines[["top", "right"]].set_visible(False)
    for s in a.spines.values(): s.set_color(grey)
    a.tick_params(colors=navy, labelsize=10)
    for t in a.get_xticklabels() + a.get_yticklabels(): t.set_fontproperties(R)
for a in (a1, a2, a3): style(a)

# Left: ratios model / GLORYS
names = ["Sea-level\nhead", "Channel\nconductance", "Transport"]
vals = [0.57, 0.58, 0.33]
cols = ["#56B4E9", "#56B4E9", model_c]
bars = a1.bar(range(3), vals, 0.6, color=cols)
bars[2].set_hatch("//"); bars[2].set_edgecolor("white")
a1.axhline(1, color=glorys_c, ls=":", lw=2)
a1.text(2.45, 1.0, "GLORYS12", color=glorys_c, va="bottom", ha="right", fontproperties=R, fontsize=10)
for i, v in enumerate(vals):
    a1.text(i, v + 0.03, f"{v:.2f}", ha="center", fontproperties=B, fontsize=13, color=navy)
a1.text(0.5, 0.78, "×", ha="center", fontproperties=B, fontsize=18, color=grey)
a1.text(1.5, 0.78, "=", ha="center", fontproperties=B, fontsize=18, color=grey)
a1.set_xticks(range(3)); a1.set_xticklabels(names, fontproperties=R, fontsize=11, color=navy)
a1.set_ylim(0, 1.12); a1.set_ylabel("model / GLORYS12", fontproperties=R, fontsize=12, color=navy)
a1.set_title("Half forcing, half resistance", fontproperties=B, fontsize=14, color=navy, loc="left")

# Right: by month, 4-month twin
m = ["Sep", "Oct", "Nov", "Dec"]; x = range(4)
a2.plot(x, [23.8, 14.6, 16.1, 5.9], "-o", color=model_c, lw=2.5, ms=7, label="model")
a2.plot(x, [28.7, 27.1, 26.6, 27.7], "--^", color=glorys_c, lw=2.5, ms=7, label="GLORYS12")
a2.set_ylabel("head (cm)", fontproperties=R, fontsize=11, color=navy); a2.set_ylim(0, 33)
a2.set_title("The head drops within a month", fontproperties=B, fontsize=14, color=navy, loc="left")
a2.legend(frameon=False, prop=R, fontsize=10, loc="lower left", ncol=2)
plt.setp(a2.get_xticklabels(), visible=False)
a3.plot(x, [1.66, 0.64, 0.32, 0.60], "-o", color=model_c, lw=2.5, ms=7)
a3.plot(x, [2.17, 1.29, 0.85, 1.11], "--^", color=glorys_c, lw=2.5, ms=7)
a3.set_ylabel("outflow (Sv)", fontproperties=R, fontsize=11, color=navy); a3.set_ylim(0, 2.5)
a3.set_xticks(list(x)); a3.set_xticklabels(m, fontproperties=R, fontsize=11, color=navy)
fig.savefig("lancaster.png", transparent=True, bbox_inches="tight")
