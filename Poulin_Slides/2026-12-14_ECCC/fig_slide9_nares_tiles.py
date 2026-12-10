# Slide 9: three tiles, Nares Strait ice in the model vs GLORYS12 (numbers from channel_ice reports, test-098 CORE
# hindcast: claude/handoff-2026-12-06.md, Finding 4).
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.font_manager import FontProperties as FP
R, B = FP(fname="RobotoRegular.ttf"), FP(fname="RobotoBold.ttf")
navy, grey, box, model_c, glorys_c = "#1F2A44", "#5A5A5A", "#DCE7F5", "#D55E00", "#0072B2"
tiles = [("Ice thickness", "0.6–1.2 m", "1.7–2.9 m", ""),
         ("Ice speed", "4.9 cm/s", "0.2 cm/s", ""),
         ("Ice nearly still", "65 %", "94 %", "share below 1 cm/s")]
W, H, gap = 9.2, 2.6, 0.25
w = (W - 2 * gap) / 3
fig = plt.figure(figsize=(W, H), dpi=300); fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
for k, (head, m, g, when) in enumerate(tiles):
    x = k * (w + gap)
    ax.add_patch(FancyBboxPatch((x + 0.02, 0.02), w - 0.04, H - 0.04, boxstyle="round,pad=0,rounding_size=0.15",
                                fc=box, ec="none"))
    ax.text(x + w / 2, H - 0.22, head, fontproperties=B, fontsize=17, color=navy, ha="center", va="top")
    for j, (lab, val, col) in enumerate((("model", m, model_c), ("GLORYS12", g, glorys_c))):
        yy = 1.55 - 0.62 * j
        ax.text(x + 0.25, yy, lab, fontproperties=R, fontsize=13, color=col, ha="left", va="center")
        ax.text(x + w - 0.25, yy, val, fontproperties=B, fontsize=22, color=col, ha="right", va="center")
    when and ax.text(x + w / 2, 0.3, when, fontproperties=R, fontsize=11, color=grey, ha="center", va="center")
fig.savefig("nares_tiles.png", transparent=True)
