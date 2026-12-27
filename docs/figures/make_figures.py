#!/usr/bin/env python3
"""Regenerate every figure in the documentation, from the Example Wall.

No figure here reports a real run. Each one is either computed from
:mod:`example_wall` -- a small fictitious system (see ``docs/CHECKPOINT.md`` D5) -- or
is a labelled schematic. A figure therefore keeps its meaning when the active study
changes, which a figure drawn from a real study would not.

Every figure is drawn in the package's one plotting style, ``calculations.plotting``
(``docs/figures-and-style.md``): 180 mm wide at its final size, no title inside the figure
(the page's caption carries it), black text, labels next to the data in the series colour,
and each colour with one meaning -- the controlling process (``STEP_COLOURS``), the model
level (``LEVEL_STYLE``) or the sensitivity regime (``SA_REGIME_STYLE``), never two of those
maps in one figure. Fits, limits and thresholds are grey dashed lines. Diagrams use the
"Diagrams" section of ``plotting.style`` through :mod:`diagram`. Every number on a figure is
computed here from the model; the three sensitivity schematics (18 to 20) show no numbers.

Each figure is checked with ``plotting.style.check_figure`` and written as SVG with its text
converted to paths. The script exits 1 if any check finds a problem.

Run from the repository root::

    python docs/figures/make_figures.py            # all of them
    python docs/figures/make_figures.py 4 11 14    # only these
"""

from __future__ import annotations

import math
import os
import pathlib
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

os.environ.setdefault("PERMEATION_STUDY", "Guo_etal_2025/study_config.py")

import diagram as dg  # noqa: E402
import example_wall as ex  # noqa: E402
from calculations import oxide_permeation as ox  # noqa: E402
from calculations import permeability as perm  # noqa: E402
from calculations import surface_kinetics as sk  # noqa: E402
from calculations.interface_solver import calculate_oxide_metal_system  # noqa: E402
from calculations.parallel_oxide_defect_paths import (  # noqa: E402
    calculate_parallel_path_flux,
)
from calculations.plotting.axes import (  # noqa: E402
    labels_or_key, log_ticks, set_log_y, text_label,
)
from calculations.plotting.captions import kj, sci  # noqa: E402
from calculations.plotting.colours import (  # noqa: E402
    GREY, REF_LINE, SA_REGIME_STYLE, STEP_COLOURS, level_style,
)
from calculations.plotting.style import (  # noqa: E402
    ANNOT_PT, COLOURS, DIAGRAM_HEAD_PT, DIAGRAM_PT, DIAGRAM_SMALL_PT, FIGSIZE, FRAME_PT,
    LABEL_PT, MM, OUTLINE_PT, new_figure, use_style,
)
from calculations.utils import arrhenius  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parent
EXT = "svg"

BLACK = COLOURS["black"]
FLUX = r"Flux $J$ (mol m$^{-2}$ s$^{-1}$)"
#: Height of one panel of a figure with two panels stacked, mm (a single panel is 128 mm).
PANEL_MM = 96

_captions: dict[int, tuple[str, str]] = {}
_problems: dict[int, list[str]] = {}


# =============================================================================
# Small pieces
# =============================================================================

_SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def _txt(v, sig=2):
    """A number for a plain-text caption: 0.22, 8,392, 3.2×10⁻⁴, 10⁷."""
    v = float(v)
    if v == 0 or 0.01 <= abs(v) < 1e5:
        return f"{float(f'{v:.{sig}g}'):,g}".replace("-", "−")
    k = int(math.floor(math.log10(abs(v))))
    m = float(f"{v / 10 ** k:.{sig}g}")
    if abs(m) >= 10:
        m, k = m / 10, k + 1
    power = f"10{str(k).translate(_SUPERSCRIPT)}"
    return ("−" if m < 0 else "") + (power if abs(m) == 1 else f"{abs(m):g}×{power}")


def _register(n, slug, caption):
    _captions[n] = (slug, caption)


def _save(fig, n, slug):
    """Check the figure, then write it. Problems are collected for the summary."""
    found = dg.problems(fig)
    _problems[n] = found
    path = dg.save_svg(fig, OUT / f"fig-{n:02d}-{slug}.{EXT}")
    status = "check_figure clean" if not found else "; ".join(found)
    print(f"  fig {n:02d}  {path.name:<38} {status}")
    return path


def _stacked(n_rows=2, sharex=False, heights=None):
    """Panels stacked one above the other, each the full 180 mm wide."""
    use_style()
    ratios = heights or [1] * n_rows
    fig, axes = plt.subplots(n_rows, 1, sharex=sharex, gridspec_kw=dict(height_ratios=ratios),
                             figsize=(FIGSIZE[0], PANEL_MM * MM * sum(ratios)))
    return fig, axes


def _panel_letter(ax, letter, x=0.018, y=0.955, ha="left"):
    return ax.text(x, y, letter, transform=ax.transAxes, fontsize=LABEL_PT, fontweight="bold",
                   ha=ha, va="top", zorder=8,
                   bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none"))


def _labels(fig, ax, entries, ncol=2):
    """Labels next to the data from [(line keyword arguments, label)], in the series colour; grey
    reference lines get a black label with a sample of the line."""
    handles = [Line2D([], [], **kw) for kw, _ in entries]
    mode, _ = labels_or_key(fig, ax, handles, [lab for _, lab in entries], ncol=ncol,
                            colours=[kw.get("color", BLACK) for kw, _ in entries])
    return mode


def _log_axis(ax, which, lo, hi):
    """A log axis from lo to hi, with the package's ticks."""
    getattr(ax, f"set_{which}scale")("log")
    getattr(ax, f"set_{which}lim")(lo, hi)
    log_ticks(getattr(ax, f"{which}axis"), lo, hi)


def _sci_y(ax):
    """Linear y ticks with one power of ten at the top of the axis."""
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)


def _inside(ax, x, y):
    """Fail if a point of the data falls outside the axes."""
    (x0, x1), (y0, y1) = sorted(ax.get_xlim()), sorted(ax.get_ylim())
    x, y = np.asarray(x, float), np.asarray(y, float)
    tol_x, tol_y = 1e-9 * max(abs(x0), abs(x1)), 1e-9 * max(abs(y0), abs(y1))
    ok = (x >= x0 - tol_x) & (x <= x1 + tol_x) & (y >= y0 - tol_y) & (y <= y1 + tol_y)
    if not ok.all():                         # not an assert: python -O must not skip it
        raise ValueError(f"{(~ok).sum()} data points fall outside the axes")


def _ref(ax, x, y, **over):
    """A grey dashed reference line (a limit, a threshold); returns its keyword arguments."""
    kw = {**REF_LINE, **over}
    ax.plot(x, y, zorder=2, **kw)
    return kw


# =============================================================================
# PART I -- OVERVIEW (diagrams)
# =============================================================================

def fig01():
    """The wall end to end, with every symbol drawn where it acts."""
    _register(
        1, "the-wall",
        "The Example Wall in cross-section, under Model 1. Hydrogen arrives as H2, crosses the "
        "oxide, crosses the metal and leaves. Each symbol is drawn where it applies. The sorption "
        "law changes at the oxide/metal interface (purple), where Model 1 dissociates H2 and the "
        "interface pressure is solved; Model 2 dissociates H2 at the gas/oxide surface (green) "
        "instead, and its oxide obeys a Sieverts-like law.",
    )
    H = 118
    fig, ax = dg.canvas(H)
    xg, xo, xm, xd, xe = 4, 46, 76, 144, 176
    y0, y1 = 42, 92
    dg.rect(ax, xg, y0, xo, y1, dg.GAS)
    dg.rect(ax, xo, y0, xm, y1, dg.OXIDE)
    dg.rect(ax, xm, y0, xd, y1, dg.METAL)
    dg.rect(ax, xd, y0, xe, y1, dg.GAS)
    dg.rect(ax, xg, y0, xe, y1, "none", BLACK, z=4)
    dg.line(ax, [xd, xd], [y0, y1], z=4)
    surface, interface = STEP_COLOURS["oxide surface"], STEP_COLOURS["metal surface"]
    dg.line(ax, [xo, xo], [y0, y1], lw=OUTLINE_PT, colour=surface, z=4.5)
    dg.line(ax, [xm, xm], [y0, y1], lw=OUTLINE_PT, colour=interface, z=4.5)

    top = y1 - 6
    for x, s in [((xg + xo) / 2, "Gas"), ((xo + xm) / 2, "Oxide"), ((xm + xd) / 2, "Metal"),
                 ((xd + xe) / 2, "Gas")]:
        dg.text(ax, x, top, s, DIAGRAM_PT, bold=True)
    dg.text(ax, (xg + xo) / 2, 64, r"$P_\mathrm{up}$", DIAGRAM_HEAD_PT)
    dg.text(ax, (xd + xe) / 2, 64, r"$P_\mathrm{down}$", DIAGRAM_HEAD_PT)
    dg.text(ax, (xo + xm) / 2, 70, "Henry", DIAGRAM_SMALL_PT)
    dg.text(ax, (xo + xm) / 2, 61, r"$C = K_\mathrm{ox}P$", DIAGRAM_SMALL_PT)
    dg.text(ax, (xm + xd) / 2, 70, "Sieverts", DIAGRAM_SMALL_PT)
    dg.text(ax, (xm + xd) / 2, 61, r"$C = K_\mathrm{s}\sqrt{P}$", DIAGRAM_SMALL_PT)
    dg.text(ax, xm + 2.5, 50, r"$P_\mathrm{int}$", DIAGRAM_HEAD_PT, colour=interface, ha="left")

    # thicknesses under the wall
    for a, b, s in [(xo, xm, r"$L_\mathrm{ox}$"), (xm, xd, r"$L_\mathrm{m}$")]:
        dg.arrow(ax, (a + 0.6, y0 - 6), (b - 0.6, y0 - 6), both=True, scale=14)
        dg.text(ax, (a + b) / 2, y0 - 12.5, s, DIAGRAM_PT)
    # the flux, over the wall
    dg.arrow(ax, (xg + 4, y1 + 9), (xe - 4, y1 + 9))
    dg.text(ax, (xg + xe) / 2, y1 + 17, r"Hydrogen flux $J$", DIAGRAM_PT, bold=True)

    dg.legend(ax, 15, [(("line", surface), "Gas/oxide surface: Model 2 dissociates H$_2$ here")], xg)
    dg.legend(ax, 6, [(("line", interface), "Oxide/metal interface: Model 1 dissociates H$_2$ here")], xg)
    return _save(fig, 1, "the-wall")


def fig02():
    """The level hierarchy, drawn as a fork rather than a ladder."""
    _register(
        2, "level-fork",
        "The levels are cumulative, but they are not one ladder. Model 1 has four levels, L1, "
        "L2a, L2b and L3: H2 dissociates at the oxide/metal interface, so the oxide carries intact "
        "H2 under Henry's law. Model 2 has the same four walls with surface kinetics, L1L6, L2aL6, "
        "L2bL6 and L3L6 (dashed): H2 dissociates at the gas surface, so the oxide carries atomic H "
        "under a Sieverts-like law. A result does not carry across the fork: L3 and L3L6 describe "
        "the same wall with different physics and are not comparable.",
    )
    H = 124
    fig, ax = dg.canvas(H)
    levels = [("L1", "Perfect\nmetal"), ("L2a", "Perfect\noxide"), ("L2b", "Oxide on\nmetal"),
              ("L3", "Defective\noxide on\nmetal")]
    w, gap, x0 = 38.5, 7.0, 4.0
    r1_top, r1_bot = 108, 72
    r2_top, r2_bot = 38, 22
    dg.text(ax, x0, 117, r"Model 1: H$_2$ dissociates at the oxide/metal interface", DIAGRAM_PT,
            bold=True, ha="left")
    dg.text(ax, x0, 9, r"Model 2: H$_2$ dissociates at the gas surface, at a finite rate", DIAGRAM_PT,
            bold=True, ha="left")
    for i, (lv, words) in enumerate(levels):
        x = x0 + i * (w + gap)
        colour = level_style(lv)["color"]
        dg.box(ax, x, r1_bot, x + w, r1_top, edge=colour, lw=OUTLINE_PT)
        dg.text(ax, x + w / 2, r1_top - 7, lv, DIAGRAM_HEAD_PT, bold=True)
        dg.text(ax, x + w / 2, (r1_bot + r1_top - 12) / 2, words, DIAGRAM_SMALL_PT)
        dg.box(ax, x, r2_bot, x + w, r2_top, edge=colour, lw=OUTLINE_PT, ls=(0, (4, 2)))
        dg.text(ax, x + w / 2, (r2_bot + r2_top) / 2, f"{lv}L6", DIAGRAM_HEAD_PT, bold=True)
        if i:
            dg.arrow(ax, (x - gap + 0.8, (r1_bot + r1_top) / 2), (x - 0.8, (r1_bot + r1_top) / 2))
            dg.arrow(ax, (x - gap + 0.8, (r2_bot + r2_top) / 2), (x - 0.8, (r2_bot + r2_top) / 2))
        dg.arrow(ax, (x + w / 2, r1_bot - 1), (x + w / 2, r2_top + 1))
    dg.text(ax, x0 + 2 * w + 1.5 * gap, (r1_bot + r2_top) / 2, "+ surface\nkinetics", DIAGRAM_SMALL_PT,
            bold=True)
    return _save(fig, 2, "level-fork")


def fig03():
    """The resistance network: what is in series and what is in parallel."""
    _register(
        3, "resistance-network",
        "The wall as resistances. Surface, oxide and metal are in series, so their resistances "
        "add; the surface resistance (dashed) exists only in the L6 family. Defect paths are in "
        "parallel with the intact oxide, and because flux is extensive those paths combine as an "
        "area-weighted sum of fluxes, not as the reciprocal sum used for parallel electrical "
        "resistors.",
    )
    H = 100
    fig, ax = dg.canvas(H)
    y0, y1 = 56, 76
    ym = (y0 + y1) / 2
    boxes = [(6, 38, "white", (0, (4, 2)), r"$R_\mathrm{surf}$"), (58, 90, dg.OXIDE, "-", r"$R_\mathrm{ox}$"),
             (110, 142, dg.METAL, "-", r"$R_\mathrm{metal}$")]
    for a, b, fill, ls, s in boxes:
        dg.box(ax, a, y0, b, y1, fill=fill, ls=ls)
        dg.text(ax, (a + b) / 2, ym, s, DIAGRAM_HEAD_PT)
    dg.text(ax, 22, y0 - 5, "L6 family only", DIAGRAM_SMALL_PT)
    for a, b in ((38, 58), (90, 110)):
        dg.arrow(ax, (a + 0.8, ym), (b - 0.8, ym))
    dg.arrow(ax, (142.8, ym), (158, ym))
    dg.text(ax, 160, ym, r"$J$", DIAGRAM_HEAD_PT, ha="left")
    dg.text(ax, 85, 89, "In series: resistances add", DIAGRAM_PT, bold=True)

    # the defect path, in parallel with the intact oxide
    d0, d1 = 22, 42
    dg.box(ax, 58, d0, 90, d1, fill=dg.GAS)
    dg.text(ax, 74, (d0 + d1) / 2, r"$R_\mathrm{defect}$", DIAGRAM_HEAD_PT)
    for x, inner in ((48, 58), (100, 90)):
        dg.line(ax, [x, x], [(d0 + d1) / 2, ym], z=1.5)
        dg.line(ax, [x, inner], [(d0 + d1) / 2, (d0 + d1) / 2], z=1.5)
    dg.text(ax, 104, (d0 + d1) / 2, r"$J = f_\mathrm{i}\,j_\mathrm{i} + f_\mathrm{d}\,j_\mathrm{d}$",
            DIAGRAM_HEAD_PT, ha="left")
    dg.text(ax, 85, 9, "In parallel: fluxes add, weighted by area", DIAGRAM_PT, bold=True)
    return _save(fig, 3, "resistance-network")


# =============================================================================
# PART II -- THEORY
# =============================================================================

def fig04():
    """Henry vs Sieverts: slope 1 against slope one-half."""
    _register(
        4, "henry-vs-sieverts",
        "The two sorption laws on log-log axes, for the Example Wall's layers. A Henry (molecular) "
        "layer gives flux linear in pressure, slope 1. A Sieverts (atomic) layer gives flux in the "
        "square root, slope 1/2. The slope is therefore a measurement, not a convention: it tells "
        "you which law governs the step that controls the wall.",
    )
    alpha, beta = ex.permeances()
    P = np.logspace(2, 6, 200)
    J_h, J_s = alpha * P, beta * np.sqrt(P)
    n_h = perm.pressure_exponent(lambda p: alpha * p, ex.P_UP)
    n_s = perm.pressure_exponent(lambda p: beta * np.sqrt(p), ex.P_UP)

    fig, ax = new_figure()
    henry = dict(color=STEP_COLOURS["oxide diffusion"], ls="-", lw=OUTLINE_PT)
    sieverts = dict(color=STEP_COLOURS["metal diffusion"], ls=(0, (5, 2)), lw=OUTLINE_PT)
    ax.plot(P, J_h, zorder=3, **henry)
    ax.plot(P, J_s, zorder=3, **sieverts)
    _log_axis(ax, "x", P[0], P[-1])
    set_log_y(ax, np.r_[J_h, J_s], pad_decades=0.2)
    ax.set_xlabel(r"Upstream pressure $P$ (Pa)")
    ax.set_ylabel(FLUX)
    _inside(ax, np.r_[P, P], np.r_[J_h, J_s])
    _labels(fig, ax, [(henry, f"Henry, oxide: $J = \\alpha P$\nslope {n_h:.2f}"),
                      (sieverts, f"Sieverts, metal: $J = \\beta\\sqrt{{P}}$\nslope {n_s:.2f}")])
    return _save(fig, 4, "henry-vs-sieverts")


def fig05():
    """The K_ox units trap: one symbol, two unit systems, no conversion."""
    _register(
        5, "kox-units-trap",
        "The same symbol K_ox carries different units in the two models, because it describes "
        "the dissolution of different species. There is no conversion factor between the two: "
        "they are not the same quantity in different units, they are different quantities. "
        "calculations.permeability refuses to combine them, raising UnitMismatchError, and that "
        "refusal is the physics. It is also why Model 1 has no single system permeability, only "
        "the four tiers.",
    )
    H = 122
    fig, ax = dg.canvas(H)
    rows = [
        (118, 88, "-", "Model 1 (L1 to L3)",
         [r"Intact H$_2$ crosses the oxide", r"$C = K_\mathrm{ox}P$  (Henry)"],
         [r"$K_\mathrm{ox}$: mol m$^{-3}$ Pa$^{-1}$", r"$\Phi_\mathrm{ox}$: mol m$^{-1}$ s$^{-1}$ Pa$^{-1}$"]),
        (62, 32, (0, (4, 2)), "Model 2 (L6 family)",
         [r"Atomic H crosses the oxide", r"$C = K_\mathrm{ox}\sqrt{P}$  (Sieverts)"],
         [r"$K_\mathrm{ox}$: mol m$^{-3}$ Pa$^{-1/2}$", r"$\Phi_\mathrm{ox}$: mol m$^{-1}$ s$^{-1}$ Pa$^{-1/2}$"]),
    ]
    for top, bot, ls, head, left, right in rows:
        dg.box(ax, 4, bot, 176, top, ls=ls)
        dg.text(ax, 9, top - 6, head, DIAGRAM_PT, bold=True, ha="left")
        for i, (a, b) in enumerate(zip(left, right)):
            y = top - 15.5 - 8 * i
            dg.text(ax, 9, y, a, DIAGRAM_SMALL_PT, ha="left")
            dg.text(ax, 98, y, b, DIAGRAM_SMALL_PT, ha="left")
    # the crossed-out conversion between the two K_ox
    xa = 120
    dg.arrow(ax, (xa, 87), (xa, 63), both=True)
    for dx, dy in ((-4, -4), (-4, 4)):
        dg.line(ax, [xa + dx, xa - dx], [75 + dy, 75 - dy], lw=OUTLINE_PT)
    dg.text(ax, xa - 8, 75, "No conversion exists", DIAGRAM_PT, bold=True, ha="right")
    dg.box(ax, 22, 6, 158, 22)
    dg.text(ax, 90, 14, "combine_series(metal, oxide)  →  UnitMismatchError", DIAGRAM_SMALL_PT)
    return _save(fig, 5, "kox-units-trap")


def fig06():
    """The interface pressure is where two flux curves cross."""
    _register(
        6, "interface-root",
        "Solving Level 2b on the Example Wall. The oxide flux falls as the interface pressure "
        "rises; the metal flux rises. They cross at exactly one interface pressure, and that "
        "crossing is the answer. The curve shapes differ because the laws differ: the oxide flux "
        "is linear in P, the metal flux goes as its square root. brentq searches the whole "
        "physical range, from P_down to P_up, and the root is guaranteed to lie in it.",
    )
    alpha, beta = ex.permeances()
    P_int = np.logspace(1, np.log10(ex.P_UP), 400)
    J_ox = alpha * (ex.P_UP - P_int)
    J_m = beta * np.sqrt(P_int)
    P_star, J_star = ex.exact_interface_pressure(), ex.exact_level2b_flux()

    fig, ax = new_figure()
    oxide = dict(color=STEP_COLOURS["oxide diffusion"], ls="-", lw=OUTLINE_PT)
    metal = dict(color=STEP_COLOURS["metal diffusion"], ls=(0, (5, 2)), lw=OUTLINE_PT)
    ax.plot(P_int, J_ox, zorder=3, **oxide)
    ax.plot(P_int, J_m, zorder=3, **metal)
    ax.plot([P_star], [J_star], "o", color=BLACK, ms=13, zorder=6, mec="white", mew=1.5)
    _log_axis(ax, "x", P_int[0], P_int[-1])
    top = max(J_ox.max(), J_m.max())
    ax.set_ylim(0, top * 1.08)
    _sci_y(ax)
    ax.set_xlabel(r"Interface pressure $P_\mathrm{int}$ (Pa)")
    ax.set_ylabel(FLUX)
    _inside(ax, np.r_[P_int, P_int], np.r_[J_ox, J_m])
    text_label(ax, P_star, J_star, f"Solution\n$P_\\mathrm{{int}}$ = {P_star:,.0f} Pa\n$J$ = {sci(J_star)}",
               ha="right", va="bottom", xytext=(-16, 26), textcoords="offset points")
    _labels(fig, ax, [(oxide, r"Oxide, $\alpha\,(P_\mathrm{up} - P_\mathrm{int})$"),
                      (metal, r"Metal, $\beta\sqrt{P_\mathrm{int}}$")])
    return _save(fig, 6, "interface-root")


def fig07():
    """Resistance fractions: many parameters collapse into one number."""
    L_ox = np.logspace(-9, -4, 160)
    fr_ox = []
    for L in L_ox:
        props = ex.oxide_props()
        props["thickness"] = L
        r = calculate_oxide_metal_system(ex.P_UP, ex.P_DOWN, props, ex.metal_props())
        R_ox = ox.calculate_oxide_resistance(ex.D_OX, ex.K_OX, L)
        R_m = ox.calculate_metal_resistance(ex.D_M, ex.K_S_M, ex.L_M, max(r["P_interface"], 1e-12))
        fr_ox.append(R_ox / (R_ox + R_m))
    fr_ox = np.asarray(fr_ox)
    fr_m = 1.0 - fr_ox
    r = calculate_oxide_metal_system(ex.P_UP, ex.P_DOWN, ex.oxide_props(), ex.metal_props())
    R_ox = ox.calculate_oxide_resistance(ex.D_OX, ex.K_OX, ex.L_OX)
    R_m = ox.calculate_metal_resistance(ex.D_M, ex.K_S_M, ex.L_M, r["P_interface"])
    f_ox = R_ox / (R_ox + R_m)
    L_half = 10 ** np.interp(0.5, fr_ox, np.log10(L_ox)) * 1e6
    _register(
        7, "resistance-fractions",
        "Where the resistance sits as the Example Wall's oxide thickens. Six transport parameters "
        "collapse into a single fraction, and that fraction is what the regime label reports. "
        f"The handover is gradual: the two fractions cross 0.5 at an oxide {L_half:.2g} µm thick, "
        "and the regime label puts a hard boundary across that smooth curve. The marked points are "
        f"the Example Wall itself ({ex.L_OX * 1e6:g} µm): the oxide carries {f_ox:.0%} of its "
        f"resistance and the metal {1 - f_ox:.0%}.",
    )
    fig, ax = new_figure()
    x = L_ox * 1e6
    oxide = dict(color=STEP_COLOURS["oxide diffusion"], ls="-", lw=OUTLINE_PT)
    metal = dict(color=STEP_COLOURS["metal diffusion"], ls=(0, (5, 2)), lw=OUTLINE_PT)
    ax.plot(x, fr_ox, zorder=3, **oxide)
    ax.plot(x, fr_m, zorder=3, **metal)
    half = _ref(ax, [x[0], x[-1]], [0.5, 0.5])
    xw = ex.L_OX * 1e6
    for f, kw in ((f_ox, oxide), (1 - f_ox, metal)):
        ax.plot([xw], [f], "o", ms=12, color=kw["color"], mec=BLACK, mew=1.5, zorder=6)
    _log_axis(ax, "x", x[0], x[-1])
    ax.set_ylim(0, 1)
    ax.set_xlabel(r"Oxide thickness $L_\mathrm{ox}$ ($\mu$m)")
    ax.set_ylabel("Fraction of the resistance")
    _inside(ax, np.r_[x, x], np.r_[fr_ox, fr_m])
    text_label(ax, xw, f_ox, f"Example Wall\n{xw:g} µm", ha="left", va="top",
               xytext=(14, -16), textcoords="offset points")
    _labels(fig, ax, [(oxide, "Oxide"), (metal, "Metal"), (half, "Regime label\nswitches at 0.5")])
    return _save(fig, 7, "resistance-fractions")


def fig08():
    """Langmuir coverage, and the (1-theta)^2 term that does the suppressing."""
    _register(
        8, "langmuir-coverage",
        "Surface coverage and what it costs, at the Example Wall's K_eq. (A) Coverage sets an "
        "effective pressure, which rises without bound as the surface fills. (B) The vacancy "
        "factor (1-θ)², which multiplies the dissociation rate. Once the surface is crowded the "
        "wall cannot take hydrogen in any faster, however much pressure is applied, which is why "
        "the L6 family can make a wall surface-limited that Level 1 called metal-limited.",
    )
    theta = np.linspace(1e-4, 0.995, 400)
    P_virt = np.array([ex.exact_g_theta(t) ** 2 for t in theta])
    vac = (1 - theta) ** 2

    fig, (a1, a2) = _stacked(sharex=True)
    curve = dict(color=BLACK, lw=OUTLINE_PT)
    a1.plot(theta, P_virt, zorder=3, **curve)
    _log_axis(a1, "y", P_virt.min() / 3, P_virt.max() * 3)
    a1.set_ylabel(r"$P_\mathrm{virtual} = g(\theta)^2$ (Pa)")
    half = ex.exact_g_theta(0.5) ** 2
    a1.plot([0.5], [half], "o", color=BLACK, ms=11, zorder=6)
    text_label(a1, 0.5, half, f"$\\theta$ = 0.5: {half:,.0f} Pa, which is $1/K_\\mathrm{{eq}}$",
               ha="left", va="top", xytext=(10, -8), textcoords="offset points")
    _inside(a1, theta, P_virt)

    a2.plot(theta, vac, zorder=3, **curve)
    a2.set_ylim(0, 1.05)
    a2.set_xlim(0, 1)
    a2.set_xlabel(r"Coverage $\theta$")
    a2.set_ylabel(r"Vacancy factor $(1-\theta)^2$")
    for t in (0.5, 0.9):
        v = (1 - t) ** 2
        a2.plot([t], [v], "o", color=BLACK, ms=11, zorder=6)
        text_label(a2, t, v, f"$\\theta$ = {t:g}: {v:.2f}", ha="left", va="bottom",
                   xytext=(8, 8), textcoords="offset points")
    _inside(a2, theta, vac)
    _panel_letter(a1, "(A)")
    _panel_letter(a2, "(B)", x=0.982, ha="right")
    return _save(fig, 8, "langmuir-coverage")


# =============================================================================
# PART III -- THE LEVELS
# =============================================================================

def fig09():
    """Level 1: the square-root law and the Arrhenius slope."""
    P = np.linspace(0, 4e5, 120)
    _, beta = ex.permeances()
    J = beta * np.sqrt(P)
    slope, intercept = np.polyfit(np.sqrt(P), J, 1)

    T = np.linspace(600, 1000, 120)
    # arrhenius() validates its temperature with a bare `if temperature <= 0`, so it takes
    # scalars only; mapping is deliberate, not a stylistic choice.
    D = np.array([arrhenius(ex.D_M, ex.E_D_M, t, ex.T_K) for t in T])
    Ks = np.array([arrhenius(ex.K_S_M, ex.H_S_M, t, ex.T_K) for t in T])
    J_T = (D * Ks / ex.L_M) * math.sqrt(ex.P_UP)
    Q_fit = -np.polyfit(1.0 / T, np.log(J_T), 1)[0] * ex.R_GAS
    Q_set = ex.E_D_M + ex.H_S_M
    _register(
        9, "level1-sqrt-arrhenius",
        "Level 1's two signatures, on the Example Wall's metal. (A) Flux is straight against √P "
        f"through the origin, the Sieverts signature: a straight-line fit has slope {_txt(slope)} "
        f"mol m⁻² s⁻¹ Pa⁻½, which is β, and meets the origin to within {_txt(abs(intercept) / J.max(), 1)} "
        "of the largest flux. (B) On an Arrhenius plot at "
        f"{ex.P_UP:,.0f} Pa the fitted slope recovers Q = E_D + H_s = {Q_set / 1e3:.1f} kJ/mol "
        f"({Q_fit / 1e3:.1f} kJ/mol fitted), which is how a measured permeability is decomposed. "
        "Both panels are limit checks: if either fails, the metal block is wrong.",
    )
    fig, (a1, a2) = _stacked()
    L1 = level_style("L1")
    kw = dict(color=L1["color"], ls=L1["ls"], lw=OUTLINE_PT, marker=L1["marker"], ms=9,
              markevery=12)
    a1.plot(np.sqrt(P), J, zorder=3, **kw)
    a1.set_xlim(0, np.sqrt(P).max() * 1.03)
    a1.set_ylim(0, J.max() * 1.1)
    _sci_y(a1)
    a1.set_xlabel(r"$\sqrt{P}$ (Pa$^{1/2}$)")
    a1.set_ylabel(FLUX)
    _inside(a1, np.sqrt(P), J)

    x = 1000.0 / T
    a2.plot(x, J_T, zorder=3, **kw)
    span = x.max() - x.min()
    a2.set_xlim(x.min() - 0.03 * span, x.max() + 0.03 * span)
    set_log_y(a2, J_T, pad_decades=0.15)
    a2.set_xlabel(r"1000/$T$ (K$^{-1}$)")
    a2.set_ylabel(FLUX)
    _inside(a2, x, J_T)
    _labels(fig, a1, [(kw, r"Level 1, $J = \beta\sqrt{P}$")])
    text_label(a2, 0.97, 0.94, f"Fitted $Q$ = {kj(Q_fit / 1e3)}\n$E_D + H_s$ = {kj(Q_set / 1e3)}",
               ha="right", va="top", coords="axes")
    _panel_letter(a1, "(A)")
    _panel_letter(a2, "(B)", x=0.018, y=0.06)
    a2.texts[-1].set_va("bottom")
    return _save(fig, 9, "level1-sqrt-arrhenius")


def fig10():
    """Level 2 limit check: as the oxide thins, Level 2b climbs to Level 1."""
    L_ox = np.logspace(-12, -5, 110)
    J = []
    for L in L_ox:
        props = ex.oxide_props()
        props["thickness"] = L
        J.append(calculate_oxide_metal_system(ex.P_UP, ex.P_DOWN, props, ex.metal_props())["flux"])
    J = np.asarray(J)
    J1 = ex.exact_level1_flux()
    J_wall = ex.exact_level2b_flux()
    _register(
        10, "level2-limit",
        "Limit check, in the notebooks' limit-check idiom, on the Example Wall. As the oxide is "
        "thinned (to the right) the series wall must climb to the bare-metal flux, and it does: at "
        f"{_txt(L_ox[0] * 1e6)} µm Level 2b gives {J[0] / J1:.4f} of the Level 1 flux. A solver that "
        "failed to recover the level below would show here as a curve that flattens at the wrong "
        "value, which is the point of drawing it rather than asserting it.",
    )
    fig, ax = new_figure()
    x = L_ox * 1e6
    L2b, L1 = level_style("L2b"), level_style("L1")
    series = dict(color=L2b["color"], ls=L2b["ls"], lw=OUTLINE_PT, marker=L2b["marker"], ms=9,
                  markevery=10)
    bare = dict(color=L1["color"], ls=(0, (4, 2)), lw=OUTLINE_PT)
    ax.plot(x, J, zorder=4, **series)
    ax.plot([x[0], x[-1]], [J1, J1], zorder=3, **bare)
    ax.plot([ex.L_OX * 1e6], [J_wall], "o", ms=16, mfc="none", mec=BLACK, mew=2.5, zorder=6)
    _log_axis(ax, "x", x[0] / 3, x[-1] * 3)
    ax.invert_xaxis()
    set_log_y(ax, np.r_[J, J1], pad_decades=0.25)
    ax.set_xlabel(r"Oxide thickness $L_\mathrm{ox}$ ($\mu$m)")
    ax.set_ylabel(FLUX)
    _inside(ax, x, J)
    text_label(ax, ex.L_OX * 1e6, J_wall, f"Example Wall, {ex.L_OX * 1e6:g} µm", ha="left", va="top",
               xytext=(14, -12), textcoords="offset points")
    text_label(ax, 0.97, 0.06, f"$L_\\mathrm{{ox}} \\to 0$: {J[0] / J1:.4f} of L1", ha="right",
               va="bottom", coords="axes")
    _labels(fig, ax, [(series, "L2b, oxide + metal"), (bare, "L1, metal only")])
    return _save(fig, 10, "level2-limit")


def fig11():
    """Level 3: the defect takeover threshold, and that it is not universal."""
    f = np.logspace(-6, -0.5, 90)
    cases = []
    for mult, ls, marker in ((1.0, "-", "o"), (1e-3, (0, (5, 2)), "s")):
        props = ex.oxide_props()
        props["D_ox"] = ex.D_OX * mult
        ratio = []
        for fd in f:
            r = calculate_parallel_path_flux(ex.P_UP, ex.P_DOWN, props, ex.metal_props(), ex.defect_params(fd))
            ratio.append(r["flux_defect_contribution"] / r["flux_intact_contribution"])
        ratio = np.asarray(ratio)
        cross = 10 ** np.interp(0.0, np.log10(ratio), np.log10(f))
        name = "Example Wall oxide" if mult == 1.0 else f"Oxide {1 / mult:,.0f}× less permeable"
        cases.append((name, ratio, cross, ls, marker, 1 / mult))
    _register(
        11, "level3-threshold",
        "When do defects take over? The takeover, where the defect path carries as much flux as "
        "the whole intact area, moves by orders of magnitude with the quality of the coating: at "
        f"f_d = {_txt(cases[0][2])} for the Example Wall's oxide and {_txt(cases[1][2])} for an oxide "
        f"{cases[1][5]:,.0f} times less permeable. A threshold quoted without its oxide is meaningless; the "
        "better the oxide, the smaller the defect fraction that ruins it.",
    )
    fig, ax = new_figure()
    entries = []
    for name, ratio, cross, ls, marker, _ in cases:
        kw = dict(color=BLACK, ls=ls, lw=OUTLINE_PT, marker=marker, ms=9, markevery=9)
        ax.plot(f, ratio, zorder=3, **kw)
        ax.plot([cross], [1.0], marker, ms=15, mfc="white", mec=BLACK, mew=2.5, zorder=6)
        entries.append((kw, f"{name}\ntakeover at $f_d$ = {sci(cross, 2)}"))
    equal = _ref(ax, [f[0], f[-1]], [1.0, 1.0])
    _log_axis(ax, "x", f[0] / 2, f[-1] * 2)
    set_log_y(ax, np.r_[cases[0][1], cases[1][1]], pad_decades=0.3)
    ax.set_xlabel(r"Defect area fraction $f_d$")
    ax.set_ylabel("Defect flux / intact flux")
    _inside(ax, np.r_[f, f], np.r_[cases[0][1], cases[1][1]])
    _labels(fig, ax, entries + [(equal, "Defect path = intact path")])
    return _save(fig, 11, "level3-threshold")


def fig14():
    """Level 6: the surface suppresses the interface pressure, not the flux directly."""
    k = np.logspace(-13, -4, 181)
    P_int, J, frac = [], [], []
    for kd in k:
        s = sk.solve_steady_state_flux_L1L6(ex.P_UP, ex.P_DOWN, ex.L_M, kd, ex.K_EQ, ex.D_M, ex.K_S_M)
        P_int.append(s["P_int"])
        J.append(s["J_ss"])
        frac.append(s["resistances"]["R_surface"] / s["resistances"]["R_total"])
    P_int, J, frac = np.asarray(P_int), np.asarray(J), np.asarray(frac)
    surface_lim = frac > 0.5
    k_switch = 10 ** np.interp(0.5, frac[::-1], np.log10(k)[::-1])
    J1 = ex.exact_level1_flux()
    _register(
        14, "level6-pressure-not-flux",
        "The single most consequential trap in this model, on the Example Wall's metal under "
        "L1L6. A slow surface does not throttle the flux by some efficiency factor; it starves "
        "the layers behind it by holding the interface pressure down. (A) The interface pressure "
        "collapses as dissociation slows. (B) The flux follows. The colour is the step that "
        "controls the wall: the dissociation on the bare metal (purple) below "
        f"k_diss = {_txt(k_switch)} mol m⁻² s⁻¹ Pa⁻¹, diffusion through the metal (blue) above it; the "
        "dotted line marks the change. "
        "So a conclusion drawn at Level 1 can reverse under L1L6 on the very same wall.",
    )
    styles = {True: dict(color=STEP_COLOURS["metal surface"], ls="-", lw=OUTLINE_PT, marker="P", ms=11),
              False: dict(color=STEP_COLOURS["metal diffusion"], ls="-", lw=OUTLINE_PT, marker="o", ms=9)}

    def draw(ax, y):
        cut = int(np.argmax(~surface_lim))          # first metal-limited point
        for is_surf, sl in ((True, slice(0, cut + 1)), (False, slice(cut, None))):
            ax.plot(k[sl], y[sl], zorder=3, markevery=12, **styles[is_surf])

    fig, (a1, a2) = _stacked(sharex=True)
    draw(a1, P_int)
    up = _ref(a1, [k[0], k[-1]], [ex.P_UP, ex.P_UP])
    set_log_y(a1, np.r_[P_int, ex.P_UP], pad_decades=0.4)
    a1.set_ylabel(r"$P_\mathrm{int}$ (Pa)")
    _inside(a1, k, P_int)
    draw(a2, J)
    l1 = _ref(a2, [k[0], k[-1]], [J1, J1])
    set_log_y(a2, np.r_[J, J1], pad_decades=0.3)
    a2.set_ylabel(FLUX)
    _log_axis(a2, "x", k[0], k[-1])
    a2.set_xlabel(r"Dissociation rate constant $k_\mathrm{diss}$ (mol m$^{-2}$ s$^{-1}$ Pa$^{-1}$)")
    _inside(a2, k, J)
    for a in (a1, a2):
        a.axvline(k_switch, zorder=2, **{**REF_LINE, "ls": ":"})
    _panel_letter(a1, "(A)", x=0.982, y=0.06, ha="right")
    a1.texts[-1].set_va("bottom")
    _panel_letter(a2, "(B)", x=0.982, y=0.06, ha="right")
    a2.texts[-1].set_va("bottom")
    _labels(fig, a1, [(styles[True], "Metal-surface controlled"), (up, r"$P_\mathrm{up}$, the Level 1 assumption")])
    _labels(fig, a2, [(styles[False], "Metal-diffusion controlled"), (l1, "Level 1, instant dissociation")])
    return _save(fig, 14, "level6-pressure-not-flux")


# =============================================================================
# PART III-b -- PERMEABILITY
# =============================================================================

def fig15():
    """The four permeability tiers, and what each needs to be reproduced."""
    _register(
        15, "permeability-tiers",
        "Why there is no single number called 'the permeability of this wall'. Four tiers, "
        "distinguished by what each needs before it can be reproduced. Tiers 1 to 3 follow from "
        "parameters alone; tier 4 is a property of the wall and the experiment, so it is always "
        "reported with its operating point. Under Model 1 tier 3 does not exist at all, because "
        "the two layers' units do not combine.",
    )
    H = 112
    fig, ax = dg.canvas(H)
    cols = (5, 70, 108)
    for x, s in zip(cols, ("Tier", "Depends on", "Quantity")):
        dg.text(ax, x, 104, s, DIAGRAM_PT, bold=True, ha="left")
    dg.line(ax, [4, 176], [98, 98])
    rows = [
        (89, "1  Intrinsic", "nothing", r"$D_\mathrm{m}K_\mathrm{s}$,  $D_\mathrm{ox}K_\mathrm{ox}$", None),
        (77, "2  Effective layer", "nothing", r"$\Phi_\mathrm{ox,eff}$", None),
        (64, "3  Stack", r"$L$", r"$\Phi_\mathrm{transport}$", "Model 2 only"),
        (19, "4  Apparent", r"$L$ and $P$", r"$\Phi_\mathrm{app}$", "from a solved flux"),
    ]
    for y, tier, dep, qty, note in rows:
        dg.text(ax, cols[0], y, tier, DIAGRAM_PT, ha="left")
        dg.text(ax, cols[1], y, dep, DIAGRAM_PT, ha="left")
        dg.text(ax, cols[2], y, qty, DIAGRAM_PT, ha="left")
        if note:
            dg.text(ax, cols[2] + 27, y, note, DIAGRAM_SMALL_PT, ha="left", italic=True)
    dg.text(ax, 5, 47, "Above the line: reproducible from parameters alone", DIAGRAM_SMALL_PT,
            ha="left", italic=True)
    dg.line(ax, [4, 176], [40, 40], ls=(0, (4, 2)))
    dg.text(ax, 5, 33, "Below: a property of the wall and the experiment", DIAGRAM_SMALL_PT,
            ha="left", italic=True)
    dg.line(ax, [4, 176], [8, 8])
    return _save(fig, 15, "permeability-tiers")


def fig16():
    """The pressure exponent as a model-free diagnostic."""
    P = np.logspace(2, 7, 60)

    def J_series(p):
        return calculate_oxide_metal_system(p, ex.P_DOWN, ex.oxide_props(), ex.metal_props())["flux"]

    n_series = np.array([perm.pressure_exponent(J_series, P0) for P0 in P])
    lo = calculate_oxide_metal_system(P[0], ex.P_DOWN, ex.oxide_props(), ex.metal_props())["regime"]
    hi = calculate_oxide_metal_system(P[-1], ex.P_DOWN, ex.oxide_props(), ex.metal_props())["regime"]
    words = {"oxide_limited": "the oxide controls", "metal_limited": "the metal controls",
             "transition": "control is mixed"}
    _register(
        16, "pressure-exponent",
        "The pressure exponent n = dlnJ/dlnP of the Example Wall, read off the flux with no "
        "model internals. Pure Sieverts transport gives 1/2, a Henry layer gives 1, and a mixed "
        f"wall sits between, moving as pressure shifts which step controls: n = {n_series[0]:.2f} "
        f"at {_txt(P[0])} Pa, where the regime label says {words.get(lo, lo)}, and "
        f"{n_series[-1]:.2f} at {_txt(P[-1])} Pa, where it says {words.get(hi, hi)}. This is an "
        "independent check on the regime label: if they disagree, one of them is wrong.",
    )
    fig, ax = new_figure()
    L2b = level_style("L2b")
    wall = dict(color=L2b["color"], ls=L2b["ls"], lw=OUTLINE_PT, marker=L2b["marker"], ms=9, markevery=6)
    ax.plot(P, n_series, zorder=4, **wall)
    sieverts = _ref(ax, [P[0], P[-1]], [0.5, 0.5])
    henry = _ref(ax, [P[0], P[-1]], [1.0, 1.0], ls=":")
    _log_axis(ax, "x", P[0] / 1.6, P[-1] * 1.6)
    ax.set_ylim(0.35, 1.15)
    ax.set_xlabel(r"Upstream pressure $P$ (Pa)")
    ax.set_ylabel(r"Pressure exponent $n$")
    _inside(ax, P, n_series)
    _labels(fig, ax, [(wall, "Example Wall, oxide on metal"), (sieverts, r"Pure Sieverts step, $n$ = 1/2"),
                      (henry, r"Pure Henry layer, $n$ = 1")])
    return _save(fig, 16, "pressure-exponent")


# =============================================================================
# PART IV -- THE SENSITIVITY WORKFLOW
# =============================================================================

def fig17():
    """The sensitivity pipeline, stage by stage."""
    _register(
        17, "sa-pipeline",
        "The regime-stratified sensitivity workflow. Read top to bottom. The three stages in a "
        "thick outline are the ones that make this workflow different from an ordinary global "
        "sensitivity analysis: the sample is partitioned by which physical process limits the "
        "flux, and each regime is then re-sampled on its own so that every regime has enough "
        "draws to support an index.",
    )
    stages = [("Validate the configuration", False), ("Global Latin hypercube scan", False),
              ("Partition by regime", True), ("Size the draws per regime", True),
              ("Re-scan each regime", True), (r"PAWN and $\delta$ per regime", False),
              ("Rank and compare", False)]
    h, step, top = 12.0, 18.0, 126.0
    H = 132
    fig, ax = dg.canvas(H)
    x0, x1 = 14, 114
    tops = [top - i * step for i in range(len(stages))]
    for i, ((name, key), t) in enumerate(zip(stages, tops)):
        dg.box(ax, x0, t - h, x1, t, lw=OUTLINE_PT if key else FRAME_PT)
        dg.text(ax, (x0 + x1) / 2, t - h / 2, name, DIAGRAM_PT, bold=key)
        if i:
            dg.arrow(ax, ((x0 + x1) / 2, tops[i - 1] - h - 0.6), ((x0 + x1) / 2, t + 0.6), scale=16)
    keys = [t for (_, key), t in zip(stages, tops) if key]
    a, b = keys[0], keys[-1] - h
    dg.line(ax, [x1 + 6, x1 + 10, x1 + 10, x1 + 6], [a, a, b, b])
    dg.text(ax, x1 + 14, (a + b) / 2, "What makes it\nregime-stratified", DIAGRAM_SMALL_PT, bold=True, ha="left")
    return _save(fig, 17, "sa-pipeline")


def _regime_bars(ax, heights, floor, ylim):
    """Bars for the four sensitivity regimes in their colours, on a log axis with no numbers."""
    keys = ["metal", "oxide", "surface", "defect"]
    names = ["Metal", "Oxide", "Surface", "Defects"]
    ax.bar(range(4), heights, color=[SA_REGIME_STYLE[k][0] for k in keys], edgecolor=BLACK,
           linewidth=FRAME_PT, width=0.62, zorder=3)
    ax.set_yscale("log")
    ax.set_ylim(ylim)
    ax.set_xlim(-0.6, 3.6)
    ax.set_xticks(range(4))
    ax.set_xticklabels(names)
    ax.tick_params(axis="x", which="both", top=False, bottom=False)
    ax.set_yticks([])
    ax.set_yticks([], minor=True)
    return _ref(ax, [-0.6, 3.6], [floor, floor])


def fig18():
    """Why the sampling has to be aimed. Schematic."""
    _register(
        18, "aimed-sampling",
        "Schematic, not a run. When an unaimed Latin hypercube lands mostly in one regime, the "
        "others get too few draws to support any index: they are not under-resolved, they are "
        "absent. Aiming and sizing the sample per regime gives every regime a full cluster. How "
        "lopsided the unaimed sample is depends on the study and the temperature; the sizing probe "
        "measures it on every run.",
    )
    # Shares of an illustrative sample, not a result: the figure carries no numbers.
    unaimed, aimed, floor = [0.96, 0.024, 0.010, 0.006], [0.25, 0.25, 0.25, 0.25], 0.06
    fig, (a1, a2) = _stacked(sharex=True)
    for ax, heights, words in ((a1, unaimed, "Unaimed scan"), (a2, aimed, "Targeted scans, sized per regime")):
        ref = _regime_bars(ax, heights, floor, (min(unaimed) / 3, max(unaimed) * 4))
        ax.set_ylabel("Samples")
        ax.text(0.97, 0.93, words, transform=ax.transAxes, fontsize=ANNOT_PT, fontweight="bold",
                ha="right", va="top", zorder=7)
    for i, v in enumerate(unaimed):
        if v < floor:
            text_label(a1, i, v, "Too few", ha="center", va="bottom", xytext=(0, 6), textcoords="offset points")
    _labels(fig, a1, [(ref, "Minimum cluster for an index")])
    return _save(fig, 18, "aimed-sampling")


def _index_bars(ax, names, values, floor, room=1.08):
    """Horizontal bars of an importance index, largest at the top: above the dummy floor black,
    the dummy hatched, below it grey."""
    order = np.argsort(values)
    colours, hatches = [], []
    for i in order:
        if names[i] == "dummy":
            colours.append("white")
            hatches.append("///")
        else:
            colours.append(BLACK if values[i] > floor else GREY)
            hatches.append("")
    bars = ax.barh(range(len(order)), [values[i] for i in order], color=colours, edgecolor=BLACK,
                   linewidth=FRAME_PT, height=0.66, zorder=3)
    for bar, hatch in zip(bars, hatches):
        bar.set_hatch(hatch)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([names[i] for i in order])
    ax.tick_params(axis="y", which="both", left=False, right=False)
    ax.set_xticks([])
    ax.set_xlim(0, max(values) * room)
    ax.set_ylim(-0.6, len(order) - 0.4)
    ax.set_xlabel(r"Importance index $\delta$")
    floor_kw = {**REF_LINE, "lw": OUTLINE_PT * 0.75}
    ax.axvline(floor, zorder=4, **floor_kw)
    return [names[i] for i in order]


def fig19():
    """The dummy-parameter significance floor. Schematic."""
    _register(
        19, "dummy-floor",
        "Schematic, not a run. A dummy parameter (hatched) that the model never reads is carried "
        "through the whole analysis. Whatever index it earns is noise, so it sets the floor (grey "
        "dashed): any parameter at or below it (grey bars) is indistinguishable from a parameter "
        "with no effect. Reading a ranking without this line drawn invites treating noise as a "
        "result.",
    )
    # An illustrative ranking, not a result: the figure carries no numbers.
    names = [r"$D_\mathrm{m}$", r"$K_\mathrm{s}$", r"$L_\mathrm{m}$", r"$f_\mathrm{pinhole}$",
             r"$E_\mathrm{D}$", r"$L_\mathrm{ox}$", "dummy", r"$k_\mathrm{diss}$", r"$\gamma_\mathrm{crack}$",
             r"$K_\mathrm{eq}$"]
    values = [0.41, 0.33, 0.27, 0.19, 0.12, 0.085, 0.052, 0.048, 0.031, 0.024]
    floor = values[names.index("dummy")]
    fig, ax = new_figure()
    _index_bars(ax, names, values, floor)
    text_label(ax, floor, 1.0, "Dummy floor: below it, noise", ha="left", va="center",
               xytext=(12, 0), textcoords="offset points")
    return _save(fig, 19, "dummy-floor")


def fig20():
    """Preset suppression: a pinned parameter cannot show its leverage. Schematic."""
    _register(
        20, "preset-suppression",
        "Schematic, not a run. A preset that pins a parameter to force a regime also removes that "
        "parameter's variance, so the analysis reports it as unimportant. (A) What the parameter "
        "could do: its sampled range, and the value the preset pins it to. (B) What the analysis "
        "reports: the pinned parameter below the dummy floor (grey dashed). The index is correct "
        "and the conclusion drawn from it is wrong: a below-floor result for a pinned parameter "
        "says nothing about its physical leverage. Always read a ranking against the preset that "
        "produced it.",
    )
    fig, (a1, a2) = _stacked(heights=[0.55, 1.0])
    # (A) the range the parameter spans, and the point the preset pins it to; no numbers
    a1.set_xlim(0, 1)
    a1.set_ylim(0, 1)
    a1.plot([0.08, 0.92], [0.5, 0.5], color=BLACK, lw=OUTLINE_PT, solid_capstyle="butt", zorder=3)
    for x in (0.08, 0.92):
        a1.plot([x, x], [0.38, 0.62], color=BLACK, lw=OUTLINE_PT, solid_capstyle="butt", zorder=3)
    a1.plot([0.62], [0.5], "o", ms=16, color=GREY, mec=BLACK, mew=2.0, zorder=5)
    a1.text(0.08, 0.72, "Its sampled range: real leverage on the flux", fontsize=ANNOT_PT,
            fontweight="bold", ha="left", va="bottom", zorder=6)
    a1.text(0.62, 0.30, "Pinned here by the preset", fontsize=ANNOT_PT, fontweight="bold", ha="center",
            va="top", zorder=6)
    a1.set_xticks([])
    a1.set_yticks([])
    a1.set_xlabel(r"$\log_{10} f_\mathrm{pinhole}$")
    # (B) what the analysis reports
    names = [r"$D_\mathrm{m}$", r"$K_\mathrm{s}$", "dummy", r"$f_\mathrm{pinhole}$"]
    values = [0.41, 0.33, 0.052, 0.009]
    order = _index_bars(a2, names, values, values[2], room=1.22)
    text_label(a2, values[3], order.index(names[3]), "Reads as unimportant, only because it was pinned",
               ha="left", va="center", xytext=(14, 0), textcoords="offset points")
    _panel_letter(a1, "(A)", x=0.99, ha="right")
    _panel_letter(a2, "(B)", x=0.99, ha="right")
    return _save(fig, 20, "preset-suppression")


# =============================================================================

FIGURES = {
    1: fig01, 2: fig02, 3: fig03, 4: fig04, 5: fig05,
    6: fig06, 7: fig07, 8: fig08, 9: fig09, 10: fig10,
    11: fig11, 14: fig14, 15: fig15,
    16: fig16, 17: fig17, 18: fig18, 19: fig19, 20: fig20,
}


def write_caption_index():
    """Write captions.md, the single list every chapter's figure caption comes from."""
    lines = [
        "# Figure captions",
        "",
        "Generated by `make_figures.py`. Do not edit by hand: edit the caption in the",
        "figure's own function and regenerate, so the caption and the drawing cannot",
        "drift apart. Every number in a caption is computed from the model.",
        "",
        "| # | file | caption |",
        "|---|---|---|",
    ]
    for n in sorted(_captions):
        slug, caption = _captions[n]
        lines.append(f"| {n} | `fig-{n:02d}-{slug}.{EXT}` | {caption} |")
    path = OUT / "captions.md"
    path.write_text("\n".join(lines) + "\n")
    print(f"\n  captions -> {path.name}")


def main(argv):
    wanted = [int(a) for a in argv[1:]] or sorted(FIGURES)
    unknown = [n for n in wanted if n not in FIGURES]
    if unknown:
        print(f"no such figure(s): {unknown}", file=sys.stderr)
        return 2

    print(f"Regenerating {len(wanted)} figure(s) from the Example Wall into {OUT}/\n")
    for n in wanted:
        # The model's own warnings (a solver near its limits) are expected and stay quiet. A glyph
        # missing from the typeface draws as a box that check_figure cannot see, so it fails the figure.
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            FIGURES[n]()
        missing = sorted({str(w.message) for w in caught if "missing from" in str(w.message)})
        if missing:
            _problems.setdefault(n, []).extend(missing)
            print(f"  fig {n:02d}  " + "; ".join(missing))

    if wanted == sorted(FIGURES):
        write_caption_index()
    failed = sorted(n for n in wanted if _problems.get(n))
    print(f"\n{len(wanted)} / {len(wanted)} figures written; check_figure clean on "
          f"{len(wanted) - len(failed)} / {len(wanted)}"
          + (f" (problems in {', '.join(f'fig {n:02d}' for n in failed)})" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
