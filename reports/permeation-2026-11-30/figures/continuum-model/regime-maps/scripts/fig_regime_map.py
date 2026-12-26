"""Regime map: the limiting step of the hydrogen flux on a (temperature, upstream pressure) grid.

Reads the grid written by regime_grid.py (T_K, P_up_Pa, J_mol_m2_s, regime) and draws one figure,
180 mm wide, in the house style of the Continuum_H_permeation repository (research_style + house_style).
Every cell carries the label the continuum code itself gives that point (calculations/wall_labels.py):
colour = limiting step (house_style.STEP_COLOURS), hatching = a defect path (pinholes, cracks or oxide
grain boundaries) carries more than half the flux, black lines = flux contours, one every three
decades. Writes <out>.pdf, <out>.png (600 dpi) and <out>_caption.tex, whose numbers come from the grid.

Usage: PERMEATION_STUDY=<study_config.py> python fig_regime_map.py <repo> <grid.csv> <level> <out stem>
"""
import sys
import csv
import pathlib

repo, grid_csv, level, out = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
sys.path.insert(0, repo)

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from scipy.ndimage import distance_transform_edt
from calculations.research_style import use_research_style, save, check_figure, MM, ANNOT_PT, CURVE_PT
from calculations.house_style import STEP_COLOURS, log_ticks, celsius_top_axis, set_celsius_ticks
from calculations.wall_labels import parse
from calculations.config.model_config import build_simulation_config

from calculations import sweep_figures as sf
MODEL = "Type~1" if level in ("L1", "L2b", "L3") else "Type~2"
ALLOY = sf.alloy_name(build_simulation_config()["metal_name"]).replace(" ", "~")   # the study's alloy
SYSTEM = {"L1": f"perfect {ALLOY}", "L1L6": f"perfect {ALLOY}",
          "L2b": f"perfect Cr$_2$O$_3$ oxide on perfect {ALLOY}", "L2bL6": f"perfect Cr$_2$O$_3$ oxide on perfect {ALLOY}",
          "L3": f"defective Cr$_2$O$_3$ oxide on perfect {ALLOY}", "L3L6": f"defective Cr$_2$O$_3$ oxide on perfect {ALLOY}"}[level]
RULE = {"L1": "Type~1 holds the surface at equilibrium, so metal diffusion limits everywhere.",
        "L2b": "Type~1 names a step when its resistance is more than 10 times (oxide) or less than half (metal) the other's; otherwise mixed.",
        "L3": "Type~1 names a step when its resistance is more than 10 times (oxide) or less than half (metal) the other's; otherwise mixed.",
        }.get(level, "Type~2 names the step that holds more than half the resistance; otherwise mixed.")
STEP_NAMES = {"metal diffusion": "Metal diffusion", "oxide diffusion": "Oxide diffusion",
              "oxide surface": "Oxide surface", "metal surface": "Metal surface", "mixed": "Mixed"}
PATH_WORDS = {"intact": "Intact oxide", "pinholes": "Pinholes", "cracks": "Cracks", "oxide GBs": "Oxide GBs"}
HATCH = {"pinholes": "//", "cracks": "\\\\", "oxide GBs": "xx"}
ORDER = ["metal diffusion", "metal surface", "oxide diffusion", "oxide surface", "mixed"]
FAILED = ("not converged", "undefined")

# ---------------------------------------------------------------- data
rows = list(csv.DictReader(open(grid_csv)))
T = np.array(sorted({float(r["T_K"]) for r in rows}))
P = np.array(sorted({float(r["P_up_Pa"]) for r in rows}))
iT = {t: i for i, t in enumerate(T)}
iP = {p: j for j, p in enumerate(P)}
J = np.full((len(P), len(T)), np.nan)
lab = np.full((len(P), len(T)), "", dtype=object)
for r in rows:
    i, j = iT[float(r["T_K"])], iP[float(r["P_up_Pa"])]
    J[j, i] = float(r["J_mol_m2_s"])
    lab[j, i] = r["regime"]
names = sorted(set(lab.ravel()) - set(FAILED) - {""},
               key=lambda l: (ORDER.index(parse(l)[1]) if parse(l)[1] in ORDER else 9, parse(l)[0] or ""))
step_of = {l: parse(l)[1] for l in names}
path_of = {l: parse(l)[0] for l in names}
unknown = [s for s in step_of.values() if s not in STEP_COLOURS]
assert not unknown, f"steps with no colour: {unknown}"
code = np.full(lab.shape, np.nan)
for k, l in enumerate(names):
    code[lab == l] = k
failed = np.argwhere(np.isin(lab, FAILED))

x = 1000.0 / T
xe = np.concatenate([[x[0] + (x[0] - x[1]) / 2], (x[:-1] + x[1:]) / 2, [x[-1] - (x[-2] - x[-1]) / 2]])
ly = np.log10(P)
ye = 10 ** np.concatenate([[ly[0] - (ly[1] - ly[0]) / 2], (ly[:-1] + ly[1:]) / 2, [ly[-1] + (ly[-1] - ly[-2]) / 2]])

def words(l):
    path, step, _ = parse(l)
    core = "Mixed" if step == "mixed" else STEP_NAMES[step] + "\nlimited"
    if path:
        return f"{PATH_WORDS[path]}:\n" + core[0].lower() + core[1:]
    return core

# ---------------------------------------------------------------- figure
use_research_style()
plt.rcParams["hatch.linewidth"] = 1.6
fig, ax = plt.subplots(figsize=(180 * MM, 140 * MM))
cmap = ListedColormap([STEP_COLOURS[step_of[l]] for l in names])
norm = BoundaryNorm(np.arange(len(names) + 1) - 0.5, len(names))
ax.pcolormesh(xe, ye, np.ma.masked_invalid(code), cmap=cmap, norm=norm, shading="flat", rasterized=True, zorder=1)

X, Y = np.meshgrid(x, P)
for path, hatch in HATCH.items():                   # a defect path carries most of the flux
    m = np.isin(lab, [l for l in names if path_of[l] == path])
    if m.any():
        ax.contourf(X, Y, m.astype(float), levels=[0.5, 1.5], colors="none", hatches=[hatch], zorder=2)

lJ = np.log10(J)
levels = np.arange(np.ceil(np.nanmin(lJ) / 3) * 3, np.floor(np.nanmax(lJ) / 3) * 3 + 1, 3)
cs = ax.contour(X, Y, np.ma.masked_invalid(lJ), levels=levels, colors="black", linewidths=CURVE_PT,
                linestyles="solid", zorder=3)              # solid: matplotlib dashes negative levels by default

for j, i in failed:                                 # solver failed: no colour, a black cross
    ax.plot(x[i], P[j], marker="x", ms=10, mew=2.5, color="black", zorder=4)

ax.set_xlim(min(xe), max(xe))                       # 1000/T rises to the right: hot on the left, as in the sweeps
ax.set_yscale("log")
ax.set_ylim(ye[0], ye[-1])
log_ticks(ax.yaxis, ye[0], ye[-1])
ax.set_xlabel(r"1000/$T$ (K$^{-1}$)")
ax.set_ylabel(r"Upstream pressure $P_\mathrm{up}$ (Pa)")
top = celsius_top_axis(ax)
fig.tight_layout()                                  # final geometry first: angles and clamps use it
fig.canvas.draw()
set_celsius_ticks(ax, top)
renderer = fig.canvas.get_renderer()
ax_box = ax.get_window_extent(renderer)

# region names at the most interior cell, clear of flux lines and failed cells; the grey bands along them
band = np.floor(np.nan_to_num(lJ, nan=-99) / 3)
on_line = np.zeros(lab.shape, bool)
on_line[:, 1:] |= band[:, 1:] != band[:, :-1]
on_line[1:, :] |= band[1:, :] != band[:-1, :]
region_boxes, named = [], []
for k, l in enumerate(names):
    mask = code == k
    if mask.mean() < 0.01 or (step_of[l] == "mixed" and mask.mean() < 0.02):   # too small to see: caption only
        continue
    free = mask & ~on_line
    for jf, if_ in failed:
        free[max(0, jf - 12):jf + 13, max(0, if_ - 20):if_ + 21] = False
    dist = distance_transform_edt(np.pad(free if free.any() else mask, 1))[1:-1, 1:-1]
    thick = distance_transform_edt(np.pad(mask, 1))[1:-1, 1:-1].max()   # half the region's thickness, in cells
    angle = 0.0
    jj, ii = np.nonzero(mask)
    pts = ax.transData.transform(np.column_stack([x[ii], P[jj]]))
    if step_of[l] == "mixed" or thick < 10:         # a thin band: named along it, as near its middle as possible
        vt = np.linalg.svd(pts - pts.mean(0), full_matrices=False)[2]
        angle = float(np.degrees(np.arctan2(vt[0][1], vt[0][0])))
        angle = angle - 180 if angle > 90 else angle + 180 if angle < -90 else angle
        order = np.argsort(np.hypot(*(pts - np.median(pts, axis=0)).T) + 1e9 * ~free[jj, ii])
        candidates = [(jj[c], ii[c]) for c in order]
    else:                                           # a broad region: its most interior cells first
        order = np.argsort(-dist[jj, ii])
        candidates = [(jj[c], ii[c]) for c in order]
    t = ax.text(0, 1, words(l), ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold",
                color="black", zorder=5, rotation=angle, rotation_mode="anchor", linespacing=1.0,
                bbox=dict(facecolor="white", edgecolor="none", pad=3, alpha=0.9))
    for n, (j, i) in enumerate(candidates[::3][:600]):   # the first spot clear of the names already placed
        t.set_position((x[i], P[j]))
        bb = t.get_window_extent(renderer)          # keep the name inside the frame
        dx = max(0, ax_box.x0 + 4 - bb.x0) - max(0, bb.x1 - (ax_box.x1 - 4))
        dy = max(0, ax_box.y0 + 4 - bb.y0) - max(0, bb.y1 - (ax_box.y1 - 4))
        if dx or dy:
            px, py = ax.transData.transform((x[i], P[j]))
            t.set_position(ax.transData.inverted().transform((px + dx, py + dy)))
            bb = t.get_window_extent(renderer)
        if not any(bb.overlaps(b) for b in region_boxes):
            break
    region_boxes.append(t.get_window_extent(renderer))
    named.append(l)

# flux labels: on each line, the point nearest its middle that is clear of the frame and the region names
margin = 30
manual = []
for path in cs.get_paths():
    for seg in path.to_polygons(closed_only=False):
        if len(seg) < 5:
            continue
        pix = ax.transData.transform(seg)
        ok = ((pix[:, 0] > ax_box.x0 + margin) & (pix[:, 0] < ax_box.x1 - margin) &
              (pix[:, 1] > ax_box.y0 + margin) & (pix[:, 1] < ax_box.y1 - margin))
        for b in region_boxes:
            ok &= ~((pix[:, 0] > b.x0 - margin) & (pix[:, 0] < b.x1 + margin) &
                    (pix[:, 1] > b.y0 - margin) & (pix[:, 1] < b.y1 + margin))
        if not ok.any():
            continue
        arc = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(pix, axis=0).T))])
        best = np.flatnonzero(ok)[np.argmin(np.abs(arc[ok] - arc[-1] / 2))]
        manual.append(tuple(seg[best]))
lbl = ax.clabel(cs, fmt=lambda v: rf"$10^{{{int(round(v))}}}$", fontsize=ANNOT_PT, inline=True,
                inline_spacing=6, manual=manual)
for t in lbl:
    t.set_fontweight("bold")
    t.set_bbox(dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.9))

for line in ax.spines.values():
    line.set_zorder(6)
for problem in check_figure(fig):
    print("check_figure:", problem)
paths = save(fig, out)

# ---------------------------------------------------------------- caption, numbers from the grid
def tex_sci(v):
    m, e = f"{v:.1e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"

def flat(l):
    path, step, _ = parse(l)
    return (f"{PATH_WORDS[path].lower()}, " if path else "") + ("mixed" if step == "mixed" else step + " limited")

SIM = build_simulation_config()
share_words = "; ".join(f"{flat(l)} {100 * (lab == l).mean():.0f}\\%" for l in names)
unnamed = [flat(l) for l in names if l not in named]
hatched = [p for p in HATCH if any(path_of[l] == p for l in names)]
hatch_words = (" Hatching: " + " and ".join(PATH_WORDS[p].lower() for p in hatched) + " carry more than half the flux; "
               "where no path carries more than half, the point is mixed." if hatched else "")
fail_words = ("" if not len(failed) else
              " The solver did not converge at " + ", ".join(f"{T[i]:.0f}~K and {tex_sci(P[j])}~Pa" for j, i in failed)
              + " (black cross on a white cell).")
text = (rf"Regime map of the {SYSTEM}, {MODEL} model: the step that limits the hydrogen flux at each temperature "
        rf"({T.min():.0f}--{T.max():.0f}~K, {len(T)} values) and upstream pressure "
        rf"($10^{{{int(round(ly.min()))}}}$--$10^{{{int(round(ly.max()))}}}$~Pa, {len(P)} values, evenly spaced in $\log P$), "
        rf"as labelled by the continuum code. {RULE}{hatch_words} "
        rf"Black lines: flux $J$ (mol~m$^{{-2}}$~s$^{{-1}}$), one every three decades. "
        rf"Oxide {SIM['L_oxide'] * 1e6:g}~\textmu m and metal {SIM['L_metal'] * 1e3:g}~mm thick, downstream pressure {SIM['P_downstream']:g}~Pa. "
        rf"Share of the grid: {share_words}."
        + (f" Not named on the map (too small): {', '.join(unnamed)}." if unnamed else "") + fail_words)
cap = pathlib.Path(out).with_name(pathlib.Path(out).name + "_caption.tex")
cap.write_text("% Written by fig_regime_map.py from " + pathlib.Path(grid_csv).name + ". Do not edit the numbers by hand.\n"
               "\\caption{" + text + "}\n")
print("wrote", *[p.name for p in paths], cap.name)
