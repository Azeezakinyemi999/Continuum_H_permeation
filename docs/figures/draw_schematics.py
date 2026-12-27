#!/usr/bin/env python3
"""The documentation's schematics of the wall: what each model describes, what the models pass to
the continuum model, the two continuum models, and the paths through a defective oxide.

Ported from the report's ``reports/permeation-2026-11-30/figures/schematics/scripts/
draw_schematics.py`` (report Figs 1a, 1b, 2 and 3), which stays as it is, pinned to its tag. Changes
from the report's versions:

* the style comes from ``calculations.plotting`` (the report used ``calculations.research_style``,
  which no longer exists): every size is a named constant of ``plotting.style``, every colour comes
  from ``plotting.style`` or ``plotting.colours``;
* the metal is a perfect lattice, as at every level of the model: no grain boundaries in the metal
  (report Fig 1a), and no defective-metal panel (report Fig 3b);
* the report's Type 1 and Type 2 models are this documentation's Model 1 and Model 2, and their oxide
  constant is written ``K_ox`` in both, as on the pages;
* the model colours of the report's PowerPoint figures, which are not in the package palette, are
  gone: the models are told apart by name. The line where H2 dissociates takes the colour of the
  controlling process it stands for: purple for dissociation on the metal, green on the oxide.

Schematics: no data and no numbers. Run from the repository root::

    python docs/figures/draw_schematics.py      # writes docs/figures/schematic-*.svg
"""

from __future__ import annotations

import os
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
os.environ.setdefault("PERMEATION_STUDY", "Guo_etal_2025/study_config.py")

import diagram as dg  # noqa: E402
from diagram import GAS, METAL, OXIDE, atom, h2, impurity, line, rect, text  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402

from calculations.plotting.colours import STEP_COLOURS  # noqa: E402
from calculations.plotting.style import (  # noqa: E402
    CURVE_PT, DIAGRAM_HEAD_PT, DIAGRAM_PT, DIAGRAM_SMALL_PT, FRAME_PT, MIN_TEXT_PT, OUTLINE_PT,
)

OUT = pathlib.Path(__file__).resolve().parent
ON_METAL = STEP_COLOURS["metal surface"]      # H2 dissociates on the metal (Model 1)
ON_OXIDE = STEP_COLOURS["oxide surface"]      # H2 dissociates on the oxide (Model 2)

_problems: dict[str, list[str]] = {}


def _save(fig, name):
    found = dg.problems(fig)
    _problems[name] = found
    path = dg.save_svg(fig, OUT / f"{name}.svg")
    print(f"  {path.name:<38} " + ("check_figure clean" if not found else "; ".join(found)))


# ================================================================ the wall, and the part each model describes
def wall_and_models():
    """Report Fig 1a, with a perfect metal."""
    H = 143
    fig, ax = dg.canvas(H)
    y0, y1 = 73, 131                                  # wall bottom and top
    xg, xo, xm, xd, xe = 4, 47, 67.1, 144, 176        # gas | oxide | metal | downstream
    p0, p1 = 95.5, 103                                # the pinhole
    rect(ax, xg, y0, xo, y1, GAS)
    rect(ax, xd, y0, xe, y1, GAS)
    rect(ax, xo, y0, xm, p0, OXIDE)
    rect(ax, xo, p1, xm, y1, OXIDE)
    rect(ax, xo, p0, xm + 0.01, p1, GAS)
    rect(ax, xm, y0, xd, y1, METAL)
    # outlines: the wall's frame and every interface; the pinhole's mouth stays open to the gas
    rect(ax, xg, y0, xe, y1, "none", "black", z=4)
    line(ax, [xo, xo], [y0, p0], z=4)
    line(ax, [xo, xo], [p1, y1], z=4)
    line(ax, [xo, xm], [p0, p0], z=4)
    line(ax, [xo, xm], [p1, p1], z=4)
    line(ax, [xm, xm], [y0, y1], z=4)
    line(ax, [xd, xd], [y0, y1], z=4)
    for x, y in [(12, 118), (31, 109.3), (14.9, 90), (30.6, 80.4), (37.2, 120.3)]:
        h2(ax, x, y)
    for x, y in [(8.1, 103.8), (22.9, 97.1), (37.2, 87.8), (40.8, 105.2)]:
        impurity(ax, x, y)
    for y in (125.5, 114.5, 91.3, 78.6):
        atom(ax, 45.8, y)                              # adsorbed on the oxide surface
    impurity(ax, 65.3, 99.25, r=1.7)                   # on the metal exposed in the pinhole
    for x, y in [(55.2, 120.4), (62.1, 87.4), (79.9, 121.8), (97.7, 87.4), (123.5, 111.2), (128.7, 83.4),
                 (90, 108), (136, 95), (110, 96), (114, 124)]:
        atom(ax, x, y)
    for x, y in [(155.2, 117.3), (166.7, 99.4), (157, 83.2)]:
        h2(ax, x, y)
    text(ax, 69, 99.25, "Pinhole", DIAGRAM_SMALL_PT, bold=True, ha="left")
    for x, s in [((xg + xo) / 2, "Upstream gas"), ((xo + xm) / 2, "Oxide"), ((xm + xd) / 2, "Metal wall"),
                 ((xd + xe) / 2, "Downstream")]:
        text(ax, x, 137, s, DIAGRAM_PT, bold=True)
    dg.arrow(ax, (10, 67), (170, 67))
    text(ax, 90, 61.5, "Hydrogen permeates from left to right", DIAGRAM_PT)
    for (a, b, ly), title, sub, left in [
            ((xg, xm + 0.5, 55), "Microkinetic model", "RMG + Cantera: gas and surface", True),
            ((xo, xd, 38), "Atomistic model", "MACE: surface, oxide and metal", False),
            ((xg, xe, 21), "Continuum model", "The whole wall, at operating conditions", False)]:
        line(ax, [a, a, b, b], [ly + 3, ly, ly, ly + 3], lw=CURVE_PT, z=4)
        cx, ha = (a, "left") if left else ((a + b) / 2, "center")
        text(ax, cx, ly - 4.2, title, DIAGRAM_PT, bold=True, ha=ha)
        text(ax, cx, ly - 9.2, sub, DIAGRAM_SMALL_PT, ha=ha)
    dg.centred_legend(ax, 4.5, [("h2", r"H$_2$ molecule"), ("atom", "H atom"),
                                ("impurity", r"Impurity (CO, H$_2$O, …)")])
    _save(fig, "schematic-wall-and-models")


# ================================================================ what each model passes to the continuum model
def model_box(ax, x0, y0, x1, y1, title, sub, lw=FRAME_PT):
    dg.box(ax, x0, y0, x1, y1, lw=lw, rounding=3)
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    text(ax, cx, cy + 4, title, DIAGRAM_HEAD_PT, bold=True)
    text(ax, cx, cy - 4.5, sub, DIAGRAM_SMALL_PT)


def model_data_flow():
    """Report Fig 1b."""
    H = 108
    fig, ax = dg.canvas(H)
    xa, xk = 46, 134                                   # column centres: atomistic, microkinetic
    for x, s in [(xa, "DFT training data"), (xk, "Gas mixture, T and P")]:
        text(ax, x, 103.5, s, DIAGRAM_PT, bold=True)
        dg.arrow(ax, (x, 99), (x, 91.5))
    box_top, box_bot = 91, 72
    model_box(ax, 4, box_bot, 88, box_top, "Atomistic model", "MACE machine-learned potential")
    model_box(ax, 92, box_bot, 176, box_top, "Microkinetic model", "RMG and Cantera")
    cont_top, cont_bot = 40, 21
    # the parameters each model passes on: an arrow with the list beside it
    xa_arrow, xk_arrow = 13, 167
    dg.arrow(ax, (xa_arrow, box_bot - 0.5), (xa_arrow, cont_top + 0.5), lw=CURVE_PT, scale=26)
    dg.arrow(ax, (xk_arrow, box_bot - 0.5), (xk_arrow, cont_top + 0.5), lw=CURVE_PT, scale=26)
    atom_list = ["Diffusivity", "Solubility", "Dissociation rate", "Subsurface entry rate"]
    mk_list = ["Surface coverages", "Effective dissociation rate", "Effective recombination rate",
               "Blocked-site fraction"]
    mk_x = xk_arrow - 4.5 - max(dg.width_mm(ax, s, DIAGRAM_SMALL_PT, italic=True) for s in mk_list)
    for i, (a, b) in enumerate(zip(atom_list, mk_list)):
        y = 66.2 - 6.8 * i
        text(ax, xa_arrow + 4.5, y, a, DIAGRAM_SMALL_PT, ha="left", italic=True)
        text(ax, mk_x, y, b, DIAGRAM_SMALL_PT, ha="left", italic=True)
    model_box(ax, 4, cont_bot, 176, cont_top, "Continuum model (this package)",
              "Oxide on metal wall, at operating T and P", lw=OUTLINE_PT)
    dg.arrow(ax, (90, cont_bot - 0.5), (90, 14.5))
    text(ax, 90, 10.3, "Hydrogen permeation", DIAGRAM_PT, bold=True)
    text(ax, 90, 3.6, "Flux, permeability, impurity effect", DIAGRAM_SMALL_PT)
    _save(fig, "schematic-model-data-flow")


# ================================================================ Model 1 and Model 2
def strip(ax, top, label, subtitle, model1):
    """One model: its name, a line on what it assumes, the wall, where H2 dissociates and the laws."""
    xg, xo, xm, xd, xe = 4, 41.3, 87.2, 150.3, 176
    y1, y0 = top - 22, top - 54
    text(ax, 4, top, label, DIAGRAM_HEAD_PT, bold=True, ha="left")
    text(ax, 4, top - 7.5, subtitle, DIAGRAM_SMALL_PT, ha="left", italic=True)
    for x, s in [((xg + xo) / 2, "Upstream gas"), ((xo + xm) / 2, "Oxide"), ((xm + xd) / 2, "Metal"),
                 ((xd + xe) / 2, "Downstream")]:
        text(ax, x, y1 + 4.5, s, DIAGRAM_PT)
    rect(ax, xg, y0, xo, y1, GAS)
    rect(ax, xo, y0, xm, y1, OXIDE)
    rect(ax, xm, y0, xd, y1, METAL)
    rect(ax, xd, y0, xe, y1, GAS)
    rect(ax, xg, y0, xe, y1, "none", "black", z=4)
    for x in (xo, xm, xd):
        line(ax, [x, x], [y0, y1], z=4)

    def rel(a, b, fx, fy):
        return a + fx * (b - a), y0 + fy * (y1 - y0)

    for fx, fy in [(0.18, 0.78), (0.55, 0.62), (0.85, 0.8), (0.22, 0.3), (0.62, 0.18)]:
        h2(ax, *rel(xg, xo - 4, fx, fy))
    for fx, fy in [(0.35, 0.78), (0.62, 0.5), (0.35, 0.22)]:
        h2(ax, *rel(xd, xe, fx, fy))
    for fx, fy in [(0.08, 0.55), (0.12, 0.35), (0.3, 0.78), (0.45, 0.4), (0.62, 0.15), (0.7, 0.68),
                   (0.88, 0.82), (0.9, 0.3)]:
        atom(ax, *rel(xm, xd, fx, fy))
    if model1:
        for fx, fy in [(0.15, 0.68), (0.45, 0.5), (0.68, 0.58), (0.2, 0.22), (0.8, 0.25)]:
            h2(ax, *rel(xo, xm, fx, fy), r=1.15)
        xs, colour = xm, ON_METAL
        laws = [("Equilibrium", "at the surface"), ("Henry's law", r"$C = K_\mathrm{ox}P$"),
                ("Sieverts' law", r"$C = K_\mathrm{s}\sqrt{P}$")]
    else:
        for fy in (0.6, 0.4, 0.2):
            atom(ax, xo - 1.3, y0 + fy * (y1 - y0))                     # adsorbed on the oxide surface
        for fx, fy in [(0.32, 0.6), (0.55, 0.8), (0.15, 0.4), (0.72, 0.3), (0.4, 0.15), (0.85, 0.62)]:
            atom(ax, *rel(xo, xm, fx, fy))
        xs, colour = xo, ON_OXIDE
        laws = [("Finite-rate", "dissociation"), ("Sieverts-like law", r"$C = K_\mathrm{ox}\sqrt{P}$"),
                ("Sieverts' law", r"$C = K_\mathrm{s}\sqrt{P}$")]
    # where H2 dissociates: a line in the colour of the surface it happens on, labelled on top
    line(ax, [xs, xs], [y0, y1], lw=OUTLINE_PT, colour=colour, z=4.5)
    ax.text(xs, y1 - 4.5, r"H$_2\,\rightarrow\,$2H", fontsize=DIAGRAM_SMALL_PT, fontweight="bold",
            color="black", ha="center", va="center", zorder=7,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=colour, linewidth=FRAME_PT))
    for x, (a, b) in zip(((xg + xo) / 2, (xo + xm) / 2, (xm + xd) / 2), laws):
        text(ax, x, y0 - 5, a, DIAGRAM_SMALL_PT)
        text(ax, x, y0 - 11, b, DIAGRAM_SMALL_PT)


def two_models():
    """Report Fig 2, as Model 1 and Model 2."""
    H = 164
    fig, ax = dg.canvas(H)
    strip(ax, 158, "(a) Model 1: L1, L2a, L2b, L3",
          r"H$_2$ crosses the oxide as molecules and splits at the oxide–metal interface", True)
    strip(ax, 84, "(b) Model 2: L1L6, L2aL6, L2bL6, L3L6",
          r"H$_2$ splits on the oxide surface at a finite rate; atomic H crosses both layers", False)
    dg.centred_legend(ax, 5, [("h2", r"H$_2$ molecule"), ("atom", "H atom"),
                              (("line", ON_METAL), "Splits on the metal"), (("line", ON_OXIDE), "Splits on the oxide")], gap=4.5)
    _save(fig, "schematic-two-models")


# ================================================================ the paths through a defective oxide
def oxide_panel(ax, x0, top, kind, title, sub):
    w, h = 40, 26
    xg, xo, xm, xe = x0, x0 + 0.296 * w, x0 + 0.63 * w, x0 + w
    y0, y1 = top - h, top
    ym = (y0 + y1) / 2
    rect(ax, xg, y0, xo, y1, GAS)
    rect(ax, xm, y0, xe, y1, METAL)
    if kind == "pinhole":
        rect(ax, xo, y0, xm, ym - 2.6, OXIDE)
        rect(ax, xo, ym + 2.6, xm, y1, OXIDE)
        rect(ax, xo, ym - 2.6, xm + 0.01, ym + 2.6, GAS)
        line(ax, [xo, xo], [y0, ym - 2.6], z=4)
        line(ax, [xo, xo], [ym + 2.6, y1], z=4)
        line(ax, [xo, xm], [ym - 2.6, ym - 2.6], z=4)
        line(ax, [xo, xm], [ym + 2.6, ym + 2.6], z=4)
        h2(ax, (xo + xm) / 2, ym, r=1.15)
    else:
        rect(ax, xo, y0, xm, y1, OXIDE)
        if kind == "crack":
            tip = xo + 0.78 * (xm - xo)
            ax.add_patch(Polygon([(xo, ym + 4.5), (tip, ym), (xo, ym - 4.5)], closed=True, facecolor=GAS,
                                 edgecolor="none", zorder=2))
            line(ax, [xo, tip, xo], [ym + 4.5, ym, ym - 4.5], z=4)
            line(ax, [xo, xo], [y0, ym - 4.5], z=4)
            line(ax, [xo, xo], [ym + 4.5, y1], z=4)
            h2(ax, xo + 0.3 * (xm - xo), ym, r=1.15)
        else:
            line(ax, [xo, xo], [y0, y1], z=4)
        if kind == "gb":
            line(ax, [xo, xo + 0.3 * (xm - xo), xo + 0.62 * (xm - xo), xm], [ym + 3, ym - 1, ym + 1.5, ym - 3], z=4)
    line(ax, [xm, xm], [y0, y1], z=4)
    rect(ax, xg, y0, xe, y1, "none", "black", z=4)
    h2(ax, xg + 0.13 * w, y0 + 0.72 * h)
    h2(ax, xg + 0.13 * w, y0 + 0.25 * h)
    atom(ax, xm + 0.55 * (xe - xm), y0 + 0.66 * h)
    atom(ax, xm + 0.4 * (xe - xm), y0 + 0.28 * h)
    text(ax, x0 + w / 2, y0 - 5, title, DIAGRAM_SMALL_PT, bold=True)
    text(ax, x0 + w / 2, y0 - 10.5, sub, MIN_TEXT_PT)


def defect_paths():
    """Report Fig 3a: the four paths through a defective oxide, on a perfect metal."""
    H = 64
    fig, ax = dg.canvas(H)
    for k, (kind, title, sub) in enumerate([("intact", "(i) Intact oxide", "Full thickness"),
                                            ("crack", "(ii) Crack", "Thinner oxide"),
                                            ("gb", "(iii) Grain boundary", "Faster path"),
                                            ("pinhole", "(iv) Pinhole", "No oxide at all")]):
        oxide_panel(ax, 4 + k * 44, 59, kind, title, sub)
    dg.centred_legend(ax, 6, [("gas", "Gas"), ("oxide", "Oxide"), ("metal", "Metal"), ("h2", r"H$_2$ molecule"),
                              ("atom", "H atom")])
    _save(fig, "schematic-defect-paths")


def main():
    print(f"Drawing the schematics into {OUT}/\n")
    wall_and_models()
    model_data_flow()
    two_models()
    defect_paths()
    failed = sorted(name for name, found in _problems.items() if found)
    print(f"\n{len(_problems)} schematics written; check_figure clean on {len(_problems) - len(failed)} / "
          f"{len(_problems)}" + (f" (problems in {', '.join(failed)})" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
