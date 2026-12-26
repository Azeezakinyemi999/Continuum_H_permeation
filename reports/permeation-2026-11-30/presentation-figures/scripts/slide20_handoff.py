"""Slide 20 ("Next: the oxide heat of solution and the surface rate constants go into the continuum model, with Ni
as the first hand-off"). A schematic, no data: which output of which model feeds which continuum input.

Each continuum input is coloured by the limiting step it controls (house_style.STEP_COLOURS, as in the regime maps).
Solid arrows: calculated, not yet passed (report: "no parameter has passed between them"). Dashed arrows: next
steps, numbered in the order of the report's Next steps (1 oxide heat of solution, 2 metal solubility, 3 surface
rate constants). The grey arrow: the sensitivity analysis tells the two smaller models what to calculate first.
Drawn at slide size (260 x 140 mm). Usage: python slide20_handoff.py <repo> <out stem>
"""
import sys
repo, out = sys.argv[1:3]
sys.path.insert(0, repo)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from calculations.research_style import use_research_style, save, MM, COLOURS, ANNOT_PT
from calculations.house_style import STEP_COLOURS, GREY

use_research_style()
W, H = 260, 140
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
BIG, MID, SMALL = 21, 17, 15
DASH = (0, (6, 3.5))


def box(x0, y0, w, h, edge="black", lw=2.6, fc="white", r=3.0, z=1):
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=edge, lw=lw, zorder=z))


def arrow(p0, p1, ls="-", col="black", lw=2.6, z=3):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=22, lw=lw, color=col, linestyle=ls,
                                 shrinkA=0, shrinkB=0, zorder=z))


def badge(x, y, n):
    ax.text(x, y, str(n), ha="center", va="center", fontsize=SMALL, fontweight="bold", color="black", zorder=5,
            bbox=dict(boxstyle="circle,pad=0.25", fc="white", ec="black", lw=2.0))


# the two smaller models (a gap between them holds the sensitivity-analysis feedback)
AX, AW = 6, 82
box(AX, 84, AW, 48)
ax.text(AX + AW / 2, 121, "Atomistic model", ha="center", va="center", fontsize=BIG, fontweight="bold")
ax.text(AX + AW / 2, 110, "MACE molecular dynamics", ha="center", va="center", fontsize=MID)
ax.text(AX + AW / 2, 100, "H in metals and oxides", ha="center", va="center", fontsize=MID)
box(AX, 18, AW, 44)
ax.text(AX + AW / 2, 53, "Microkinetic model", ha="center", va="center", fontsize=BIG, fontweight="bold")
ax.text(AX + AW / 2, 43, "RMG + Cantera", ha="center", va="center", fontsize=MID)
ax.text(AX + AW / 2, 34, "H$_2$ and other gases", ha="center", va="center", fontsize=MID)
ax.text(AX + AW / 2, 25.5, "on Ni(111)", ha="center", va="center", fontsize=MID)

# the continuum model and its inputs, coloured by the limiting step each controls
CX, CW = 150, 104
box(CX, 10, CW, 124)
ax.text(CX + CW / 2, 125, "Continuum model", ha="center", va="center", fontsize=BIG, fontweight="bold")
ax.text(CX + CW / 2, 115.5, "Type 1 and Type 2", ha="center", va="center", fontsize=MID)
RX, RW, RH = CX + 6, CW - 12, 12.5
ROWS = {  # key: (y centre, text, step)
    "D": (99, "Metal diffusivity", "metal diffusion"),
    "Ks": (84, "Metal solubility", "metal diffusion"),
    "dH": (69, "Oxide heat of solution", "oxide diffusion"),
    "km": (45, "Metal-surface dissociation", "metal surface"),
    "ko": (30, "Oxide-surface dissociation", "oxide surface"),
}
for key, (y, text, step) in ROWS.items():
    col = STEP_COLOURS[step]
    box(RX, y - RH / 2, RW, RH, edge=col, lw=3.4, r=2.0, z=2)
    ax.add_patch(FancyBboxPatch((RX, y - RH / 2), 5, RH, boxstyle="round,pad=0,rounding_size=2.0", fc=col, ec=col, lw=0, zorder=3))
    ax.text(RX + 9, y, text, ha="left", va="center", fontsize=MID, fontweight="bold", color="black", zorder=4)
ax.text(CX + CW / 2, 16, "Colour: the limiting step the input controls", ha="center", va="center", fontsize=14, color="black")

# hand-offs: solid = calculated, not yet passed; dashed = next step (numbered in the report's order)
import numpy as np
x0, x1 = AX + AW, RX
LINKS = [  # (start y on the model box, input row, line style, label or badge number)
    (120, "D", "-", "Ni, alloys"), (108, "Ks", DASH, 2), (96, "dH", DASH, 1),
    (48, "km", "-", "Ni(111)"), (34, "ko", DASH, 3)]
for y0, key, ls, tag in LINKS:
    y1 = ROWS[key][0]
    arrow((x0, y0), (x1, y1), ls=ls)
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    if isinstance(tag, int):
        badge(xm, ym, tag)
    else:                                       # a label above the arrow, along it
        ang = np.degrees(np.arctan2(y1 - y0, x1 - x0))
        ax.text(xm, ym + 2.2, tag, ha="center", va="bottom", fontsize=SMALL, fontweight="bold", rotation=ang,
                rotation_mode="anchor")

# feedback: the sensitivity analysis ranks the inputs
arrow((CX, 57), (x0 + 1, 73), col=GREY, lw=2.4, z=2)
ax.text(AX + AW / 2, 73, "Sensitivity analysis:\nwhich input matters most", ha="center", va="center", fontsize=14,
        fontweight="bold", color="black", zorder=4)

# key
ax.plot([8, 22], [6, 6], color="black", lw=2.6); ax.text(25, 6, "Calculated, not yet passed", va="center", fontsize=SMALL)
ax.plot([92, 106], [6, 6], color="black", lw=2.6, ls=DASH); ax.text(109, 6, "Next step, in order", va="center", fontsize=SMALL)
save(fig, out)
print("written")
