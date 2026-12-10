# Slide 6, right box "What was run" (made in Claude's workspace with matplotlib; Roboto static instances
# RobotoRegular/Bold/Italic.ttf next to the script). Output: figures_static/slide6_what_was_run.png (4.4 x 3.3 in, 300 dpi).
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib import font_manager as fm
from matplotlib.font_manager import FontProperties as FP
R, B, I = FP(fname="RobotoRegular.ttf"), FP(fname="RobotoBold.ttf"), FP(fname="RobotoItalic.ttf")
navy, grey, dgrey, box = "#1F2A44", "#E0E0E0", "#5A5A5A", "#DCE7F5"
W, H = 4.4, 3.3
fig = plt.figure(figsize=(W, H), dpi=300)
fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
ax.add_patch(FancyBboxPatch((0.02, 0.02), W - 0.04, H - 0.04, boxstyle="round,pad=0,rounding_size=0.18",
                            fc=box, ec="none"))
x0 = 0.3
ax.text(x0, H - 0.25, "What was run", fontproperties=B, fontsize=18, color=navy, va="top")
# timeline
y, h, x1, xm, x2 = 2.0, 0.42, 0.6, 2.2, 3.8
ax.add_patch(Rectangle((x1, y), xm - x1, h, fc="#B9C3D3", ec="none"))
ax.add_patch(Rectangle((xm, y), x2 - xm, h, fc=navy, ec="none"))
ax.text((x1 + xm) / 2, y + h / 2, "spin-up", fontproperties=R, fontsize=12, color=navy, ha="center", va="center")
ax.text((xm + x2) / 2, y + h / 2, "validation year", fontproperties=B, fontsize=12, color="white", ha="center", va="center")
for x, lab in ((x1, "Sep 2004"), (xm, "Sep 2005"), (x2, "Sep 2006")):
    ax.text(x, y + h + 0.08, lab, fontproperties=R, fontsize=10, color=dgrey, ha="center", va="bottom")
ax.text((xm + x2) / 2, y - 0.07, "Tsubouchi et al. (2018) moorings", fontproperties=R, fontsize=9.5, color=dgrey, ha="center", va="top")
lines = [("Hindcasts at 15, 10 and 7.5 km", navy, 14, "normal"),
         ("Short twins, Sep–Dec 2004:\none change at a time", navy, 14, "normal")]
yy = 1.55
for s, c, fs, st in lines:
    ax.text(x0, yy, s, fontproperties=R, fontsize=fs, color=c, va="top", linespacing=1.2); yy -= 0.36
ax.text(x0, 0.42, "Hindcasts before the 8 Dec fixes (albedo, pressure);\na corrected one ends Saturday",
        fontproperties=I, fontsize=10, color=dgrey, va="top", linespacing=1.3)
fig.savefig("runs_box.png", transparent=True)
