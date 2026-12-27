"""The figure types of the 2026-11-30 report, as package functions in the house style.

The report (``reports/permeation-2026-11-30/``, pinned to tag ``report-2026-11-30``) drew five kinds of
figure with scripts of its own. They are here, for any study, each as a function that takes results
(arrays, DataFrames, dicts) and returns its panels, one ``calculations.plotting.output.Panel`` per
figure, for ``save_panels``. Nothing here reads a file: literature laws and measured data are passed
in by the caller (the study), and every number on a figure or in a caption is formatted by code from
what was passed.

==============================  ===========================================================================
function                        figure (ported from, under ``reports/permeation-2026-11-30/``)
==============================  ===========================================================================
``regime_grid``                 flux and wall label on a (T, P_up) grid, any level
                                (``figures/continuum-model/regime-maps/scripts/regime_grid.py``)
``regime_map_panels``           the grid as a map: colour = controlling process, hatching = a defect path
                                carries most of the flux, black lines = flux contours (``fig_regime_map.py``)
``sa_ranking_panels``           horizontal bars of Borgonovo delta per parameter, one figure per SA regime,
                                L3 solid and L3+L6 hatched (``poster/figures/scripts/fig_sa_ranking.py``)
``permeability_panels``         the model's metal permeability against published Arrhenius laws, each over
                                its own range (``figures/continuum-model/permeability-check/scripts/
                                fig_metal_permeability.py``); ``select_laws`` and ``law_ratios`` beside it
``defect_pressure_panels``      flux against upstream pressure for several defect fractions, with the
                                controlling process and local slope labelled (``figures/continuum-model/
                                pinhole-literature/scripts/fig_pinhole_pressure.py``)
``experiment_check_panels``     measured flux against pressure per isotherm with power-law fits and model
                                curves, and the fitted exponent against temperature (``figures/
                                continuum-model/rohrig-check/scripts/fig_rohrig_check.py``);
                                ``power_law_fit`` and ``isotherm_fits`` beside it
==============================  ===========================================================================

What changed from the report's scripts:

* The metal is a perfect lattice at every level. The report's grids and its defect-path figures were
  computed with the metal's grain-boundary microstructure switched on; here they use Level 3 (a
  defective oxide on a perfect metal) and L3+L6, the highest levels the package has.
* Labels are ``calculations.wall_labels``' current ones: the controlling process is the one whose
  whole-wall degree of rate control exceeds ``wall_labels.CONTROL`` (``'mixed control'`` when none
  does), and ``'undefined'`` marks a failed solve (the report wrote ``'not converged'``).
* Every value the scripts typed in (axis limits, the pressures where a regime was labelled, the
  isotherms drawn) now comes from the data. The Röhrig check's three global fits (Sieverts, one power
  law, the closed-form defective oxide) were printed numbers for the report's text, not figures, and are
  not ported; the per-isotherm power law is (``power_law_fit``).

    from calculations import report_figures as RF
    from calculations.plotting.output import save_panels
    grid = RF.regime_grid(SIM, "L3L6", T, P)
    save_panels(RF.regime_map_panels(grid), "L3L6_regime_map", FIGS, module=RF.MODULE)
"""
import contextlib
import io

import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator
from scipy.ndimage import distance_transform_edt

from calculations.config.model_config import get_surface_kinetics_from_config
from calculations.interface_solver import calculate_oxide_metal_system
from calculations.level_figures import CONDITION_MARKS
from calculations.oxide_permeation import (
    get_metal_properties_at_T, get_oxide_properties_at_T, molecular_diffusion_flux)
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
from calculations.permeability import extract_flux
from calculations.permeation_calc import calculate_simple_metal_flux
from calculations.plotting.axes import (
    bbox_frac, celsius_top_axis, cell_edges, labels_or_key, log_ticks, place_labels, set_celsius_ticks, set_linear_y,
    set_log_x, set_log_y, to_axes)
from calculations.plotting.captions import sub, tex_join, tex_num
from calculations.plotting.colours import (
    ALLOY_NAMES, GREY, REF_LINE, SA_REGIME_STYLE, STEP_COLOURS, level_style, level_wall, regime_short)
from calculations.plotting.output import Panel
from calculations.plotting.style import ANNOT_PT, COLOURS, CURVE_PT, FRAME_PT, OUTLINE_PT, new_figure
from calculations.surface_kinetics import (
    calculate_mixed_defect_flux_L6, get_all_properties, solve_steady_state_flux_direct,
    solve_steady_state_flux_L1L6, solve_steady_state_flux_L2aL6)
from calculations.wall_labels import (
    CONTROL, DOMINANCE, MIXED_CONTROL, NO_DOMINANT_PATH, label_model1, label_model2, parse)

MODULE = "calculations/report_figures.py"
R_GAS = 8.314                                        # J/(mol K)
BLACK = COLOURS["black"]

#: Model 1 (surfaces at equilibrium) and Model 2 (surface kinetics, the L6 family) level keys.
MODEL_1_LEVELS = ("L1", "L2a", "L2b", "L3")
MODEL_2_LEVELS = ("L1L6", "L2aL6", "L2bL6", "L3L6")

#: What a failed solve raises; the point is then ``'undefined'`` with no flux.
SOLVE_ERRORS = (RuntimeError, ValueError, FloatingPointError, ZeroDivisionError)

FLUX = r"Flux $J$ (mol m$^{-2}$ s$^{-1}$)"
P_UP = r"Upstream pressure $P_\mathrm{up}$ (Pa)"
INV_T = r"1000/$T$ (K$^{-1}$)"
PERMEABILITY = r"Permeability $\Phi$ (mol m$^{-1}$ s$^{-1}$ Pa$^{-1/2}$)"


# --------------------------------------------------------------------------------------------------
# Small pieces
# --------------------------------------------------------------------------------------------------

def _tex(s):
    """A name for a LaTeX caption: underscores, per cents and ampersands escaped."""
    return str(s).replace("\\", "").replace("_", r"\_").replace("%", r"\%").replace("&", r"\&")


def _alloy(name):
    """The alloy's name for a figure, from a study's metal key; else the key."""
    return ALLOY_NAMES.get(name, name)


def _oxide(name):
    """An oxide key ('Cr2O3_sample4') as a formula for a figure or caption ('Cr$_{2}$O$_{3}$')."""
    return sub(str(name).split("_")[0])


def _length(m):
    """A length for a caption in nm, µm or mm: '500~nm', '1~\\textmu m', '1~mm'."""
    for scale, unit in ((1e9, "nm"), (1e6, r"\textmu m"), (1e3, "mm")):
        if m * scale < 1000 or unit == "mm":
            return f"{tex_num(m * scale, 3)}~{unit}"


def _level_name(level):
    """'L3L6' -> 'L3+L6' for a figure; other keys as they are."""
    return f"{level[:-2]}+L6" if level.endswith("L6") and len(level) > 2 else level


def _model_words(level):
    """'Model~1' or 'Model~2' for a caption."""
    return "Model~2" if level in MODEL_2_LEVELS else "Model~1"


def _style_kw(st, ms=9, markevery=None, lw=CURVE_PT):
    kw = dict(color=st["color"], ls=st.get("ls", "-"), lw=lw)
    if st.get("marker") not in (None, "None", ""):
        kw.update(marker=st["marker"], ms=ms, mfc=st.get("mfc", st["color"]), mec=st["color"], mew=1.6)
    return kw


def _curve(ax, x, y, st, z=3, lw=CURVE_PT):
    """One series: a line in the style's colour and line style, a marker every tenth of the points.
    Returns the keyword arguments of its key handle."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    kw = _style_kw(st, lw=lw)
    ax.plot(x, y, zorder=z, markevery=max(1, len(x) // 10) if "marker" in kw else None, **kw)
    return kw


def _entries_key(fig, ax, entries, ncol=3):
    """Labels next to the data from [(handle kwargs, label)], in the series colour (grey text is black),
    or a key below the plot when they do not fit (``plotting.axes.labels_or_key``)."""
    handles = [Line2D([], [], **kw) for kw, _ in entries]
    colours = [BLACK if kw.get("color") in (GREY, None) else kw["color"] for kw, _ in entries]
    return labels_or_key(fig, ax, handles, [lab for _, lab in entries], ncol=ncol, colours=colours)


def _tidy_linear(axis, lo, hi, n=6):
    """At most n ticks inside [lo, hi] on a linear axis, at 1, 2 or 5 times a power of ten, each written
    with the decimals it needs (all the same number of them)."""
    ticks = [t for t in MaxNLocator(n, steps=[1, 2, 5, 10]).tick_values(lo, hi) if lo - 1e-12 <= t <= hi + 1e-12]
    axis.set_major_locator(FixedLocator(ticks))
    digits = next((d for d in range(7) if all(abs(round(t, d) - t) <= 1e-9 * max(1.0, abs(t)) for t in ticks)), 6)
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.{digits}f}".replace("-", "\u2212")))


# --------------------------------------------------------------------------------------------------
# 1. The regime grid: flux and the wall label at each (T, P_up), any level
# --------------------------------------------------------------------------------------------------

def layer_properties(sim, T, model2=False):
    """Every property the solvers need at temperature ``T`` (K), from a study's simulation config
    ``sim`` (``config.model_config.build_simulation_config()``).

    The materials are read from ``sim`` itself (its ``metal_props`` and ``oxide_props``), not from the
    active study's registries, so a config built with other materials or thicknesses is solved as
    given. The property getters print a line when T is outside a material's measured window; that is
    silenced here and reported once by ``regime_grid`` (``conditions['outside_window']``).

    Returns dict(T, oxide, metal, model2, metal_surface): the Model 1 oxide and metal property dicts
    (with ``thickness``), and for ``model2=True`` the Model 2 properties
    (``surface_kinetics.get_all_properties``) and the bare metal's surface kinetics.
    """
    metals = {sim["metal_name"]: sim["metal_props"]}
    oxides = {sim["oxide_name"]: sim["oxide_props"]}
    with contextlib.redirect_stdout(io.StringIO()):
        ox = get_oxide_properties_at_T(sim["oxide_name"], T, oxides=oxides)
        me = get_metal_properties_at_T(sim["metal_name"], T, metals=metals)
    ox["thickness"], me["thickness"] = sim["L_oxide"], sim["L_metal"]
    out = dict(T=T, oxide=ox, metal=me, model2=None, metal_surface=None)
    if model2:
        out["model2"] = get_all_properties(sim["oxide_name"], sim["metal_name"], T, oxides=oxides, metals=metals)
        out["metal_surface"] = get_surface_kinetics_from_config(sim["metal_name"], T, metals)
    return out


def wall_point(sim, level, P_up, props):
    """(flux, wall label) of one level at one upstream pressure, with ``props = layer_properties(sim, T)``.

    The solver calls are those of the effect-of notebooks (``solve`` and ``solve_m2``): Model 1 L3
    takes the raw ``sim['oxide_defects']``, Model 2 L3+L6 the solver-ready ``sim['defect_config']``,
    and the pinhole path runs on the metal's own surface kinetics unless the study sets
    ``use_sieverts_pinhole``. The label is ``wall_labels.label_model1`` / ``label_model2`` of the same
    solve. Raises what the solver raises; ``regime_grid`` turns that into an undefined point.
    """
    P_down, L_ox, L_m = sim["P_downstream"], sim["L_oxide"], sim["L_metal"]
    if level in MODEL_1_LEVELS:
        ox, me = props["oxide"], props["metal"]
        if level == "L1":
            r = calculate_simple_metal_flux(me["D_metal"], me["K_s_metal"], L_m, P_up, P_down)
            return extract_flux(r), label_model1("L1")
        if level == "L2a":
            return molecular_diffusion_flux(ox["D_ox"], ox["K_ox"], L_ox, P_up, P_down), label_model1("L2a")
        if level == "L2b":
            r = calculate_oxide_metal_system(P_up, P_down, ox, me)
            return extract_flux(r), label_model1("L2b", r)
        defects = sim["oxide_defects"]
        r = calculate_parallel_path_flux(P_up, P_down, ox, me, defects)
        return extract_flux(r), label_model1("L3", r, P_up, P_down, ox, me, defects)
    if level not in MODEL_2_LEVELS:
        raise ValueError(f"unknown level {level!r}; one of {MODEL_1_LEVELS + MODEL_2_LEVELS}")
    if props.get("model2") is None:
        raise ValueError(f"{level} needs layer_properties(sim, T, model2=True)")
    p, sm = props["model2"], props["metal_surface"]
    defects = sim["defect_config"]
    if level == "L1L6":
        r = solve_steady_state_flux_L1L6(P_up, P_down, L_m, sm["k_diss"], sm["K_eq"], p["D_m"], p["K_s_m"])
    elif level == "L2aL6":
        r = solve_steady_state_flux_L2aL6(P_up, P_down, p["k_diss"], p["K_eq"], p["D_ox"], p["K_ox"], L_ox)
    elif level == "L2bL6":
        r = solve_steady_state_flux_direct(P_up, P_down, L_m, p["k_diss"], p["K_eq"], p["D_ox"], p["K_ox"], L_ox,
                                           p["D_m"], p["K_s_m"])
    else:
        sieverts = sim["oxide_defects"].get("use_sieverts_pinhole", False)
        pin = {} if sieverts else dict(k_diss_metal=sm["k_diss"], K_eq_metal=sm["K_eq"])
        r = calculate_mixed_defect_flux_L6(P_up, P_down, L_m, p["k_diss"], p["K_eq"], p["D_ox"], p["K_ox"], L_ox,
                                           p["D_m"], p["K_s_m"], defects, **pin)
    return extract_flux(r), label_model2(level, r, defects)


def _outside(window, T):
    if not window:
        return None
    lo, hi = window
    out = [float(t) for t in T if not lo <= t <= hi]
    return dict(window=(float(lo), float(hi)), T=out) if out else None


def regime_grid(sim, level, T, P_up):
    """Flux and wall label of one level at every (T, P_up), the data of a regime map.

    Parameters
    ----------
    sim
        a study's simulation config (``build_simulation_config()``, with any overrides)
    level
        'L1', 'L2a', 'L2b', 'L3' (Model 1) or 'L1L6', 'L2aL6', 'L2bL6', 'L3L6' (Model 2)
    T
        temperatures (K); P_up: upstream pressures (Pa)

    Notes
    -----
    Returns dict(level, T, P, J, label, conditions): J and label are (len(P), len(T)) arrays, row j
    the pressure P[j] and column i the temperature T[i]. A point whose solve raises, or whose label is
    ``'undefined'``, has J = NaN and label ``'undefined'``. conditions: metal, oxide, L_oxide,
    L_metal, P_down, defects (the raw oxide-defect block) and outside_window ({'metal'/'oxide':
    dict(window, T)} for temperatures outside a material's measured window, the extrapolated ones).
    """
    T = np.atleast_1d(np.asarray(T, dtype=float))
    P = np.atleast_1d(np.asarray(P_up, dtype=float))
    J = np.full((len(P), len(T)), np.nan)
    lab = np.full((len(P), len(T)), "undefined", dtype=object)
    model2 = level in MODEL_2_LEVELS
    for i, Tk in enumerate(T):
        props = layer_properties(sim, float(Tk), model2=model2)
        for j, Pu in enumerate(P):
            try:
                flux, label = wall_point(sim, level, float(Pu), props)
            except SOLVE_ERRORS:
                flux, label = np.nan, "undefined"
            lab[j, i] = label
            J[j, i] = np.nan if label == "undefined" else float(flux)
    outside = {k: _outside(sim[f"{k}_props"].get("temperature_range"), T) for k in ("metal", "oxide")}
    conditions = dict(metal=sim["metal_name"], oxide=sim["oxide_name"], L_oxide=sim["L_oxide"],
                      L_metal=sim["L_metal"], P_down=sim["P_downstream"], defects=sim.get("oxide_defects"),
                      outside_window={k: v for k, v in outside.items() if v})
    return dict(level=level, T=T, P=P, J=J, label=lab, conditions=conditions)


# --------------------------------------------------------------------------------------------------
# 2. The regime map
# --------------------------------------------------------------------------------------------------

#: Dominant path -> hatch on a regime map. The intact oxide is not hatched.
PATH_HATCH = {"pinholes": "//", "cracks": "\\\\", "oxide GBs": "xx", NO_DOMINANT_PATH: ".."}
_HATCH_WORDS = {"pinholes": "pinholes (//)", "cracks": "cracks (\\textbackslash\\textbackslash)",
                "oxide GBs": "oxide grain boundaries (xx)"}
_STEP_ORDER = ["metal diffusion", "metal surface", "oxide diffusion", "oxide surface", MIXED_CONTROL]


def _flat(label):
    """Caption words of one label, path and process: 'pinholes, metal surface', 'intact oxide, mixed control'."""
    path, step = parse(label)
    words = _MAP_STEP.get(step, step).lower()
    if path is None:
        return words
    return f"{'intact oxide' if path == 'intact' else _MAP_PATH.get(path, path).lower()}, {words}"


def _contour_step(lJ):
    lo, hi = np.ceil(np.nanmin(lJ)), np.floor(np.nanmax(lJ))
    span = hi - lo
    step = 3 if span >= 9 else (2 if span >= 4 else 1)
    return step, np.arange(np.ceil(lo / step) * step, hi + 1e-9, step)


_MAP_STEP = {"metal diffusion": "Metal diffusion", "metal surface": "Metal surface",
             "oxide diffusion": "Oxide diffusion", "oxide surface": "Oxide surface", MIXED_CONTROL: "Mixed control"}
_MAP_PATH = {"pinholes": "Pinholes", "cracks": "Cracks", "oxide GBs": "Oxide GBs", NO_DOMINANT_PATH: "No dominant path"}


def map_name(label):
    """A region's name on a regime map: the controlling process ('Oxide surface'), with the dominant path
    first when it is not the intact oxide ('Pinholes:\\nmetal surface'). Mixed control is one group,
    whichever path dominates (the hatching still shows the path)."""
    path, step = parse(label)
    words = _MAP_STEP.get(step, step)
    if step == MIXED_CONTROL or path in (None, "intact"):
        return words
    return f"{_MAP_PATH.get(path, path)}:\n{words[0].lower() + words[1:]}"


def _cells(ax, x, P, box, nx=9, ny=3):
    """The grid cells (j, i) under a box in display coordinates, sampled nx x ny."""
    px, py = np.meshgrid(np.linspace(box.x0, box.x1, nx), np.linspace(box.y0, box.y1, ny))
    d = ax.transData.inverted().transform(np.column_stack([px.ravel(), py.ravel()]))
    order = np.argsort(x)
    i = np.rint(np.interp(d[:, 0], x[order], np.arange(len(x))[order])).astype(int)
    j = np.rint(np.interp(np.log10(np.maximum(d[:, 1], 1e-300)), np.log10(P), np.arange(len(P)))).astype(int)
    return np.clip(j, 0, len(P) - 1), np.clip(i, 0, len(x) - 1)


def _name_regions(ax, x, P, lab, names, code, on_line, failed, renderer, pad=6, keep=0.6, tries=400):
    """Each region's name (``map_name``) where its box lies most inside the region, interior cells and
    cells clear of the flux lines tried first, never over a name already placed; smallest regions first.
    A region whose name covers less than ``keep`` of its own cells anywhere, or that is under 1 % of the
    grid, is not named (the caption lists it). Returns (boxes, named labels)."""
    ax_box = ax.get_window_extent(renderer)
    boxes, named = [], []
    sizes = {k: int((code == k).sum()) for k in range(len(names))}
    for k in sorted(sizes, key=sizes.get):
        l, mask = names[k], code == k
        if mask.mean() < 0.01:                                           # too small to see: caption only
            continue
        free = mask & ~on_line
        for jf, i_f in failed:
            free[max(0, jf - 2):jf + 3, max(0, i_f - 2):i_f + 3] = False
        dist = distance_transform_edt(np.pad(free if free.any() else mask, 1))[1:-1, 1:-1]
        jj, ii = np.nonzero(mask)
        order = np.argsort(-dist[jj, ii], kind="stable")                 # the region's middle first
        order = order[np.linspace(0, len(order) - 1, min(tries, len(order))).astype(int)]
        name = map_name(l)
        t = ax.text(0, 1, name, ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold",
                    color=BLACK, zorder=5, linespacing=1.0,
                    bbox=dict(facecolor="white", edgecolor="none", pad=3, alpha=0.9))
        best = None                                                      # (share of own cells, position, box, text)
        for words in dict.fromkeys([name, name.replace(" ", "\n")]):    # a narrow region: one word a line
            t.set_text(words)
            for c in order:
                j, i = jj[c], ii[c]
                t.set_position((x[i], P[j]))
                bb = t.get_window_extent(renderer)
                dx = max(0, ax_box.x0 + pad - bb.x0) - max(0, bb.x1 - (ax_box.x1 - pad))   # inside the frame
                dy = max(0, ax_box.y0 + pad - bb.y0) - max(0, bb.y1 - (ax_box.y1 - pad))
                if dx or dy:
                    px, py = ax.transData.transform((x[i], P[j]))
                    t.set_position(ax.transData.inverted().transform((px + dx, py + dy)))
                    bb = t.get_window_extent(renderer)
                padded = bb.padded(pad)
                if any(padded.overlaps(b) for b in boxes):
                    continue
                cj, ci = _cells(ax, x, P, bb)
                share = float(np.mean(code[cj, ci] == k))
                if best is None or share > best[0]:
                    best = (share, t.get_position(), padded, words)
                if share >= 1.0:
                    break
            if best is not None and best[0] >= keep:
                break
        if best is None or best[0] < keep:
            t.remove()
            continue
        t.set_text(best[3])
        t.set_position(best[1])
        boxes.append(best[2])
        named.append(l)
    return boxes, named


def _label_contours(ax, cs, boxes, renderer, margin=30):
    """A flux label on each contour line, at the point nearest its middle that is clear of the frame and
    the region names."""
    ax_box = ax.get_window_extent(renderer)
    manual = []
    for path in cs.get_paths():
        if not len(path.vertices):
            continue
        starts = [0] if path.codes is None else list(np.flatnonzero(path.codes == MplPath.MOVETO))
        for a, b in zip(starts, starts[1:] + [len(path.vertices)]):  # each line, unsimplified
            seg = path.vertices[a:b]
            if len(seg) < 5:
                continue
            pix = ax.transData.transform(seg)
            ok = ((pix[:, 0] > ax_box.x0 + margin) & (pix[:, 0] < ax_box.x1 - margin)
                  & (pix[:, 1] > ax_box.y0 + margin) & (pix[:, 1] < ax_box.y1 - margin))
            for b in boxes:
                ok &= ~((pix[:, 0] > b.x0 - margin) & (pix[:, 0] < b.x1 + margin)
                        & (pix[:, 1] > b.y0 - margin) & (pix[:, 1] < b.y1 + margin))
            if not ok.any():
                continue
            arc = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(pix, axis=0).T))])
            best = np.flatnonzero(ok)[np.argmin(np.abs(arc[ok] - arc[-1] / 2))]
            manual.append(tuple(seg[best]))
    if not manual:
        return []
    texts = ax.clabel(cs, fmt=lambda v: rf"$10^{{{int(round(v))}}}$", fontsize=ANNOT_PT, inline=True,
                      inline_spacing=6, manual=manual)
    for t in texts:
        t.set_fontweight("bold")
        t.set_color(BLACK)
        t.set_bbox(dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.9))
    return texts


def regime_map_panels(grid):
    """The regime map of one level: the process controlling the flux at each (temperature, upstream
    pressure) of a grid, as the package labels it (``calculations.wall_labels``).

    Parameters
    ----------
    grid
        dict(level, T, P, J, label, conditions), as ``regime_grid`` returns it: T (K, nT values), P
        (Pa, nP values), J and label (nP, nT), conditions dict(metal, oxide, L_oxide, L_metal, P_down)
        and optionally outside_window

    Notes
    -----
    Colour = the controlling process (``plotting.colours.STEP_COLOURS``; grey is mixed control), hatching
    = a defect path carries most of the flux (``PATH_HATCH``), black lines = flux contours every 1, 2 or
    3 decades (by the flux's span), a black cross on a white cell = a failed solve. 1000/T on x with a
    °C axis on top, P_up on a log y axis. One panel, 'map'.
    """
    level, T, P = grid["level"], np.asarray(grid["T"], float), np.asarray(grid["P"], float)
    J = np.asarray(grid["J"], float)
    lab = np.asarray(grid["label"], dtype=object)
    c = grid.get("conditions", {})
    names = sorted({str(v) for v in lab.ravel()} - {"undefined", ""},
                   key=lambda l: (_STEP_ORDER.index(parse(l)[1]) if parse(l)[1] in _STEP_ORDER else 9,
                                  parse(l)[0] or ""))
    code = np.full(lab.shape, np.nan)
    for k, l in enumerate(names):
        code[lab == l] = k
    failed = np.argwhere(lab == "undefined")

    x = 1000.0 / T
    xe, ye = cell_edges(x), cell_edges(P, log=True)
    fig, ax = new_figure()
    if names:
        cmap = ListedColormap([STEP_COLOURS.get(parse(l)[1], GREY) for l in names])
        norm = BoundaryNorm(np.arange(len(names) + 1) - 0.5, len(names))
        ax.pcolormesh(xe, ye, np.ma.masked_invalid(code), cmap=cmap, norm=norm, shading="flat",
                      rasterized=True, zorder=1)
    X, Y = np.meshgrid(x, P)
    hatched = []
    for path, hatch in PATH_HATCH.items():                       # a defect path carries most of the flux
        m = np.isin(lab, [l for l in names if parse(l)[0] == path])
        if m.any() and min(m.shape) > 1:
            ax.contourf(X, Y, m.astype(float), levels=[0.5, 1.5], colors="none", hatches=[hatch], zorder=2)
            hatched.append(path)

    lJ = np.log10(np.where(J > 0, J, np.nan))
    cs, step = None, None
    if np.isfinite(lJ).sum() > 3 and min(lJ.shape) > 1:
        step, levels = _contour_step(lJ)
        if len(levels):
            cs = ax.contour(X, Y, np.ma.masked_invalid(lJ), levels=levels, colors=BLACK, linewidths=CURVE_PT,
                            linestyles="solid", zorder=3)          # solid: negative levels are not dashed
    if len(failed):
        ax.plot(x[failed[:, 1]], P[failed[:, 0]], ls="none", marker="x", ms=10, mew=2.5, color=BLACK, zorder=4)

    ax.set_xlim(min(xe), max(xe))                               # 1000/T rises to the right: hot on the left
    ax.set_yscale("log")
    ax.set_ylim(ye[0], ye[-1])
    log_ticks(ax.yaxis, ye[0], ye[-1])
    ax.set_xlabel(INV_T)
    ax.set_ylabel(P_UP)
    top = celsius_top_axis(ax)
    fig.canvas.draw()                                           # the constrained layout places the axes first
    set_celsius_ticks(ax, top)
    top.tick_params(axis="x", direction="in", which="both")
    renderer = fig.canvas.get_renderer()

    on_line = np.zeros(lab.shape, bool)                          # cells a flux line crosses: no name there
    if step is not None:
        band = np.floor(np.nan_to_num(lJ, nan=-999) / step)
        on_line[:, 1:] |= band[:, 1:] != band[:, :-1]
        on_line[1:, :] |= band[1:, :] != band[:-1, :]
    boxes, named = _name_regions(ax, x, P, lab, names, code, on_line, failed, renderer)
    if cs is not None:
        _label_contours(ax, cs, boxes, renderer)

    # ---- caption: every number from the grid
    who = [_tex(_alloy(c["metal"]))] if c.get("metal") and level not in ("L2a", "L2aL6") else []
    if c.get("oxide") and level not in ("L1", "L1L6"):
        who.append(f"{_oxide(c['oxide'])} oxide")
    who = f" ({', '.join(who)})" if who else ""
    rule = (f"Colour: the process whose degree of rate control over the whole wall exceeds {CONTROL:g} "
            f"(grey where none does: mixed control); names: that process, after the dominant path where it is "
            f"not the intact oxide")
    hatch_words = ""
    if hatched:
        defects = [_HATCH_WORDS[p] for p in hatched if p in _HATCH_WORDS]
        hatch_words = (f" Hatching: {tex_join(defects)} carry more than {100 * DOMINANCE:g}~\\% of the flux"
                       if defects else "")
        if NO_DOMINANT_PATH in hatched:
            hatch_words += ("; dots: no path carries more than half" if defects
                            else f" Dots: no path carries more than {100 * DOMINANCE:g}~\\% of the flux")
        hatch_words += "."
    ly = np.log10(P)
    even = len(P) > 2 and np.allclose(np.diff(ly), ly[1] - ly[0], rtol=1e-6, atol=1e-9)
    shares = "; ".join(f"{_flat(l)} {100 * (lab == l).mean():.0f}~\\%" for l in names)
    unnamed = [_flat(l) for l in names if l not in named]
    geometry = []
    if level not in ("L1", "L1L6") and c.get("L_oxide") is not None:
        geometry.append(f"oxide {_length(c['L_oxide'])}")
    if level not in ("L2a", "L2aL6") and c.get("L_metal") is not None:
        geometry.append(f"metal {_length(c['L_metal'])}")
    text = (f"Regime map of {level_wall(level)}{who}, {_model_words(level)} ({_level_name(level)}): the process "
            f"controlling the hydrogen flux at each temperature ({T.min():.0f}--{T.max():.0f}~K, {len(T)} values) "
            f"and upstream pressure ({tex_num(P.min())}--{tex_num(P.max())}~Pa, {len(P)} values"
            + (", evenly spaced in $\\log P$" if even else "") + "), as the package labels it. "
            f"{rule}.{hatch_words} ")
    if cs is not None:
        text += (f"Black lines: flux $J$ (mol~m$^{{-2}}$~s$^{{-1}}$), one every {step:g} "
                 + ("decade" if step == 1 else "decades") + ". ")
    if geometry or c.get("P_down") is not None:
        text += (", ".join(geometry).capitalize() + (", " if geometry else "")
                 + (f"downstream pressure {tex_num(c['P_down'])}~Pa. " if c.get("P_down") is not None else ""))
    if shares:
        text += f"Share of the grid: {shares}."
    if unnamed:
        text += f" Not named on the map (too small for its name): {tex_join(unnamed)}."
    if len(failed):
        text += (f" The solve failed at {len(failed)} of {lab.size} points (black crosses on white cells).")
    for k, o in (c.get("outside_window") or {}).items():
        text += (f" The {k} data were measured at {o['window'][0]:.0f}--{o['window'][1]:.0f}~K; the map "
                 f"extrapolates them to {len(o['T'])} of its {len(T)} temperatures.")
    xs, ys = X.ravel(), Y.ravel()
    return [Panel("map", fig, ax, text, xs, ys)]


# --------------------------------------------------------------------------------------------------
# 3. Sensitivity ranking: Borgonovo delta per parameter, one figure per regime
# --------------------------------------------------------------------------------------------------

#: SA metric -> what delta was computed on (the SA's own transforms: log10 for flux and permeability,
#: logit for the coverage; ``sensitivity.LOG_METRICS_DEFAULT`` / ``LOGIT_METRICS_DEFAULT``).
SA_QUANTITY = {"flux": r"$\log_{10} J$", "permeability": r"$\log_{10} \Phi_\mathrm{app}$",
               "theta": r"logit $\theta$", "PRF": "PRF"}
#: The second table's bars are hatched; the first's are solid.
SA_HATCH = [None, "///"]


def _param_labels(labels):
    if labels is not None:
        return lambda p: labels.get(p, p.replace("_", " "))
    try:
        from calculations.sensitivity import param_label
    except ImportError:                                   # sensitivity needs SALib
        return lambda p: p.replace("_", " ")
    return param_label


def sa_ranking_panels(tables, temperature=None, metric="flux", top=6, labels=None):
    """Which parameters control the flux in each regime: Borgonovo delta per parameter as horizontal bars,
    one figure per SA regime, the models side by side.

    Parameters
    ----------
    tables
        {name: DataFrame}, one per model (at most two), index = parameter, columns = SA regime
        keys ('oxide', 'metal', 'surface', 'defect', ...), values = delta; e.g. the
        ``compare_delta_flux_T<T>.csv`` tables of the L3 and L3L6 notebooks read with
        ``index_col=0``, as {'L3': ..., 'L3L6': ...}. Level keys are named 'L3' and 'L3+L6' on
        the figure; the first model's bars are solid, the second's hatched.
    temperature
        the scan temperature (K), for the captions
    metric
        what delta was computed for ('flux', 'permeability', 'theta', 'PRF')
    top
        the most parameters drawn per regime: the largest delta in either model
    labels
        {parameter: name on the figure}; default ``sensitivity.param_label``

    Notes
    -----
    Bars take the regime's colour (``plotting.colours.SA_REGIME_STYLE``); each value is written at its
    bar's end, and the model's name after the value on the top row. A parameter a table does not hold
    has no bar for that model. One panel per regime, named by its key.
    """
    name_of = _param_labels(labels)
    names = list(tables)[:2]
    data = {n: tables[n] for n in names}
    regimes = list(dict.fromkeys(r for n in names for r in data[n].columns))
    quantity = SA_QUANTITY.get(metric, metric)
    panels = []
    for regime in regimes:
        colour, _, regime_name = SA_REGIME_STYLE.get(regime, (GREY, "o", str(regime).capitalize()))
        have = [n for n in names if regime in data[n].columns]
        table = pd.concat({n: data[n][regime].astype(float) for n in have}, axis=1)
        table = table[table.notna().any(axis=1)]
        if table.empty:
            continue
        order = table.max(axis=1).sort_values(ascending=False).index[:top]
        table = table.loc[order]
        n, k = len(order), len(have)
        h = 0.78 / k
        fig, ax = new_figure()
        xs, ys, value_texts = [], [], []
        for j, name in enumerate(have):
            y = np.arange(n) + (j - (k - 1) / 2) * h
            v = table[name].to_numpy(dtype=float)
            ok = np.isfinite(v)
            ax.barh(y[ok], v[ok], h * 0.9, color=colour, hatch=SA_HATCH[names.index(name)], edgecolor=BLACK,
                    linewidth=1.5, zorder=3)
            for r, (yi, vi) in enumerate(zip(y, v)):
                if not np.isfinite(vi):
                    continue
                text = f"{vi:.2f}" + (f"  {_level_name(name)}" if r == int(np.flatnonzero(ok)[0]) else "")
                value_texts.append(ax.annotate(text, (vi, yi), xytext=(5, 0), textcoords="offset points",
                                               ha="left", va="center", fontsize=ANNOT_PT, fontweight="bold",
                                               color=BLACK, zorder=6))
            xs += list(v[ok])
            ys += list(y[ok])
        ax.set_yticks(np.arange(n), [name_of(p) for p in order])
        ax.tick_params(axis="y", which="both", left=False, right=False)
        ax.set_ylim(n - 0.5, -0.5)                                   # largest on top
        ax.set_xlim(0, max(xs) * 1.15)
        ax.set_xlabel(rf"Borgonovo $\delta$ of {quantity}")
        for _ in range(6):                                           # widen until every value fits inside
            fig.canvas.draw()
            renderer = fig.canvas.get_renderer()
            over = max(bbox_frac(ax, t, renderer).x1 for t in value_texts) - 0.98
            if over <= 0:
                break
            ax.set_xlim(0, ax.get_xlim()[1] * (1 + over + 0.03))
        _tidy_linear(ax.xaxis, *ax.get_xlim())
        top_param = order[0]
        lead = ", ".join(f"{_level_name(m)} {table.loc[top_param, m]:.2f}" for m in have
                         if np.isfinite(table.loc[top_param, m]))
        model_words = tex_join([f"{_level_name(m)}" + (f" ({level_wall(m)})" if _is_level(m) else "")
                                for m in have])
        at = f" at {temperature:.0f}~K" if temperature is not None else ""
        missing = int((~np.isfinite(table.to_numpy(dtype=float))).sum())
        text = (f"Regime-specific sensitivity{at}, {regime_name.lower()} samples: Borgonovo $\\delta$ of {quantity} "
                f"for the {n} parameters with the largest $\\delta$ in {model_words}"
                + (" (solid: " + _level_name(have[0]) + ", hatched: " + _level_name(have[1]) + ")" if k > 1 else "")
                + f". The most influential is {name_of(top_param)} ({lead})"
                + (f", followed by {name_of(order[1])}" if n > 1 else "") + "."
                + (f" {missing} of the {n * k} bars are missing: that model's table does not hold the parameter."
                   if missing else ""))
        panels.append(Panel(regime, fig, ax, text, np.array(xs), np.array(ys)))
    return panels


def _is_level(name):
    base = name[:-2] if name.endswith("L6") else name
    return base in ("L1", "L2a", "L2b", "L3")


# --------------------------------------------------------------------------------------------------
# 4. The metal's permeability against published laws
# --------------------------------------------------------------------------------------------------

#: Isotope -> line style of a published law; its marker is its place in the list.
ISOTOPE_LS = {"H2": "-", "D2": (0, (5, 3)), "T2": (0, (1.2, 2.2))}
LAW_MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
_SI_PERMEABILITY = "mol/(m s Pa^0.5)"
_INL = " (INL 2020)"


def _base(label):
    return label.replace(_INL, "").rstrip("\u2020*").strip()


def select_laws(tables, keys):
    """The published permeability laws of one alloy, from literature tables already loaded (the schema
    of the curated ``literature_permeability.json``: {alloy key: [dict(label, isotope, Phi0,
    Phi0_units, Ep, T_C or T_K, exclude), ...]}).

    Parameters
    ----------
    tables
        one table or several (a list), read in order
    keys
        the alloy keys to take ('316L SS'; 'Incoloy 802' and 'Incoloy 800')

    Notes
    -----
    A law is left out when it is marked ``exclude``, has no temperature range, is in units other than
    mol m^-1 s^-1 Pa^-1/2 (no conversion is guessed), or is an '(INL 2020)' copy of a study the tables
    also list directly. Returns (laws, skipped): laws as dict(label, alloy, isotope, Phi0 (SI), Ep
    (kJ/mol), T_C [low, high]); skipped as (label, alloy, reason).
    """
    tables = tables if isinstance(tables, (list, tuple)) else [tables]
    laws, skipped = [], []
    for key in keys:
        entries = [e for t in tables for e in t.get(key, []) if isinstance(e, dict)]
        for e in entries:
            if e.get("exclude"):
                skipped.append((e["label"], key, e["exclude"]))
                continue
            rng = e.get("T_C") or ([t - 273.15 for t in e["T_K"]] if e.get("T_K") else None)
            if not rng:
                skipped.append((e["label"], key, "no temperature range recorded"))
                continue
            units = e.get("Phi0_units", _SI_PERMEABILITY)
            if units != _SI_PERMEABILITY:
                skipped.append((e["label"], key, f"Phi0 in {units}, not converted"))
                continue
            twin = [o for o in entries if o is not e and _INL not in o["label"] and _base(o["label"]) == _base(e["label"])
                    and (o.get("T_C") or o.get("T_K"))]
            if _INL in e["label"] and twin:
                skipped.append((e["label"], key, f"the same study as {twin[0]['label']}"))
                continue
            laws.append(dict(label=e["label"], alloy=key, isotope=e.get("isotope", "H2"), Phi0=float(e["Phi0"]),
                             Ep=float(e["Ep"]), T_C=[float(rng[0]), float(rng[1])]))
    return laws, skipped


def law(Phi0, Ep, T):
    """Phi0 exp(-Ep / RT), Ep in kJ/mol, T in K."""
    return Phi0 * np.exp(-Ep * 1e3 / (R_GAS * np.asarray(T, float)))


def arrhenius_fit(T, phi):
    """(Phi0, Q in kJ/mol, largest relative deviation) of phi = Phi0 exp(-Q/RT), least squares in ln phi."""
    T, phi = np.asarray(T, float), np.asarray(phi, float)
    slope, icpt = np.polyfit(1 / T, np.log(phi), 1)
    Phi0, Q = float(np.exp(icpt)), float(-slope * R_GAS / 1e3)
    return Phi0, Q, float(np.max(np.abs(law(Phi0, Q, T) / phi - 1)))


def law_ratios(T, phi, laws, source_range=None):
    """The model's permeability over each published law's at the middle (in 1/T) of the law's own range.

    The model is read off its curve where the middle lies inside its temperatures, and off its Arrhenius
    fit outside them. Returns a DataFrame: label, isotope, T_lo, T_hi (°C), Ep, T_mid (K), ratio, and
    extrapolated (the middle lies outside ``source_range``, the input's measured window, in K).
    """
    T, phi = np.asarray(T, float), np.asarray(phi, float)
    Phi0, Q, _ = arrhenius_fit(T, phi)
    order = np.argsort(1 / T)
    rows = []
    for L in laws:
        Tm = 2 / (1 / (L["T_C"][0] + 273.15) + 1 / (L["T_C"][1] + 273.15))
        if T.min() <= Tm <= T.max():
            model = 10 ** np.interp(1 / Tm, (1 / T)[order], np.log10(phi)[order])
        else:
            model = law(Phi0, Q, Tm)
        rows.append(dict(label=L["label"], isotope=L["isotope"], T_lo=L["T_C"][0], T_hi=L["T_C"][1], Ep=L["Ep"],
                         T_mid=Tm, ratio=float(model / law(L["Phi0"], L["Ep"], Tm)),
                         extrapolated=bool(source_range is not None
                                           and not source_range[0] - 1e-6 <= Tm <= source_range[1] + 1e-6)))
    return pd.DataFrame(rows)


def _segments(mask):
    """[(start, stop)] of the runs where mask is True, each widened by one point so the runs join."""
    out, i, n = [], 0, len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]:
                j += 1
            out.append((max(0, i - 1), min(n, j + 1)))
            i = j
        else:
            i += 1
    return out


def permeability_panels(T, phi, laws, alloy, source_range=None, source=None, skipped=()):
    """The metal permeability the model uses against published laws, each drawn only over its own range.

    Parameters
    ----------
    T
        temperatures (K) of the model's values; phi: the model's permeability there, D K_s
        (mol m^-1 s^-1 Pa^-1/2), e.g. from ``oxide_permeation.get_metal_properties_at_T``
    laws
        published laws, as ``select_laws`` returns them (not corrected for isotope)
    alloy
        the alloy's name (or the study's metal key)
    source_range
        (low, high) K: the temperatures the input was measured over. The input is solid there
        and dashed where the model extrapolates it; None draws it solid throughout.
    source
        caption words for where the input comes from, e.g. 'Guo et al.~(2025), deuterium'
    skipped
        (label, alloy, reason) of laws left out, named in the caption

    Notes
    -----
    The input is black; the laws are grey (they step back), each with its own marker and with the line
    style of its isotope (H2 solid, D2 dashed, T2 dotted). 1000/T on x with a °C axis on top. One
    panel, 'permeability'. The ratio input/published at each law's middle (``law_ratios``) is in the
    caption.
    """
    T, phi = np.asarray(T, float), np.asarray(phi, float)
    order = np.argsort(T)
    T, phi = T[order], phi[order]
    x = 1000.0 / T
    inside = (np.ones_like(T, bool) if source_range is None
              else (T >= source_range[0] - 1e-9) & (T <= source_range[1] + 1e-9))
    fig, ax = new_figure()
    entries, xs, ys = [], [x], [phi]
    for k, L in enumerate(laws):
        Tk = np.linspace(L["T_C"][0], L["T_C"][1], 40) + 273.15
        kw = dict(color=GREY, ls=ISOTOPE_LS.get(L["isotope"], "-"), lw=CURVE_PT, marker=LAW_MARKERS[k % len(LAW_MARKERS)],
                  ms=10, mfc="white", mec=GREY, mew=2.0)
        y = law(L["Phi0"], L["Ep"], Tk)
        if L["T_C"][0] == L["T_C"][1]:                                   # one temperature: a point
            ax.plot(1000 / Tk[:1], y[:1], ls="none", zorder=3, **{a: b for a, b in kw.items() if a not in ("ls", "lw")})
            xs.append(1000 / Tk[:1])
            ys.append(y[:1])
        else:
            ax.plot(1000 / Tk, y, zorder=3, markevery=[0, 19, 39], **kw)
            xs.append(1000 / Tk)
            ys.append(y)
        entries.append((kw, L["label"].replace(_INL, "")))
    solid = dict(color=BLACK, lw=OUTLINE_PT, ls="-")
    dashed = dict(color=BLACK, lw=OUTLINE_PT, ls=(0, (4, 2)))
    for a, b in _segments(~inside):
        ax.plot(x[a:b], phi[a:b], zorder=5, **dashed)
    for a, b in _segments(inside):
        ax.plot(x[a:b], phi[a:b], zorder=6, **solid)
    head = [(solid, "Model input")] + ([(dashed, "Input, extrapolated")] if (~inside).any() else [])
    entries = head + entries
    allx, ally = np.concatenate(xs), np.concatenate(ys)
    span = allx.max() - allx.min()
    ax.set_xlim(allx.min() - 0.05 * span, allx.max() + 0.05 * span)
    set_log_y(ax, ally, pad_decades=0.3)
    ax.set_xlabel(INV_T)
    ax.set_ylabel(PERMEABILITY)
    top = celsius_top_axis(ax)
    fig.canvas.draw()
    set_celsius_ticks(ax, top)
    top.tick_params(axis="x", direction="in", which="both")
    _entries_key(fig, ax, entries, ncol=2)

    Phi0, Q, _ = arrhenius_fit(T, phi)
    ratios = law_ratios(T, phi, laws, source_range)
    name = _tex(_alloy(alloy))
    text = (f"Hydrogen permeability of {name}: the model's input $\\Phi = D K_s$ ($Q_p$ = {Q:.1f}~kJ~mol$^{{-1}}$"
            + (f", from {source}" if source else "") + ")")
    if source_range is not None and (~inside).any():
        text += (f", solid over the {source_range[0] - 273.15:.0f}--{source_range[1] - 273.15:.0f}~$^\\circ$C its "
                 f"data were measured over and dashed where the model extrapolates it "
                 f"({T.min():.0f}--{T.max():.0f}~K)")
    else:
        text += f", over {T.min():.0f}--{T.max():.0f}~K"
    if laws:
        text += (f", with {len(laws)} published " + ("law" if len(laws) == 1 else "laws")
                 + ", each over its own range and not corrected for isotope (line style: H$_2$ solid, D$_2$ dashed, "
                 "T$_2$ dotted). ")
        r = ratios.ratio.to_numpy()
        text += (f"The input is {tex_num(r.min())}" + (f"--{tex_num(r.max())}" if len(r) > 1 else "")
                 + " times the published " + ("law" if len(r) == 1 else "laws") + " at the middle of "
                 + ("its range." if len(r) == 1 else "their ranges."))
    else:
        text += ". No published law was given."
    if skipped:
        text += " Not drawn: " + "; ".join(f"{_tex(s[0])} ({_tex(s[2])})" for s in skipped) + "."
    return [Panel("permeability", fig, ax, text, allx, ally, keyed=True)]


# --------------------------------------------------------------------------------------------------
# 5. Flux against pressure for several defect fractions, with the controlling process labelled
# --------------------------------------------------------------------------------------------------

def _runs(labels):
    """[(start, stop, label)] of the runs of equal labels."""
    out, start = [], 0
    for i in range(1, len(labels) + 1):
        if i == len(labels) or labels[i] != labels[start]:
            out.append((start, i, labels[start]))
            start = i
    return out


def regime_marks(curves, labels, max_marks=3):
    """The points to label on a pressure figure: for each controlling process and dominant path (a
    wall without defects counts as the intact oxide), the middle of its longest run of points over all
    curves; the max_marks longest runs, in order of pressure. Returns [(f, index, label)]."""
    best = {}
    for f, labs in labels.items():
        for a, b, l in _runs(list(labs)):
            if l == "undefined" or not np.isfinite(np.asarray(curves[f], float)[(a + b - 1) // 2]):
                continue
            path, step = parse(l)
            key = (path or "intact", step)
            if key not in best or b - a > best[key][0]:
                best[key] = (b - a, f, (a + b - 1) // 2, l)
    chosen = sorted(best.values(), key=lambda t: -t[0])[:max_marks]
    return [(f, i, l) for _, f, i, l in sorted(chosen, key=lambda t: t[2])]


def local_slope(P, J):
    """d log J / d log P at every point."""
    return np.gradient(np.log10(np.asarray(J, float)), np.log10(np.asarray(P, float)))


def _mark_regimes(ax, marks, P, curves, renderer):
    """Each mark's words and local slope in free space near its point, with an arrow to it. Drops the
    shortest-run mark until the rest find room. Returns the marks written, with their slopes."""
    slopes = {f: local_slope(P, J) for f, J in curves.items()}
    for n in range(len(marks), 0, -1):
        use = marks[:n]
        entries = []
        for f, i, l in use:
            text = f"{regime_short(l)}\n$n$ = {slopes[f][i]:.2f}"
            entries.append((text, BLACK, to_axes(ax, [P[i]], [curves[f][i]]), None))
        artists, ok = place_labels(ax, entries, renderer)
        if not ok:
            continue
        for (f, i, l), (text, *_), t in zip(use, entries, artists[:len(use)]):
            left, bottom = t.get_position()
            t.remove()
            ax.annotate(text, xy=(P[i], curves[f][i]), xycoords="data", xytext=(left, bottom),
                        textcoords="axes fraction", ha="left", va="bottom", fontsize=ANNOT_PT, fontweight="bold",
                        color=BLACK, linespacing=1.15, zorder=7,
                        bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"),
                        arrowprops=dict(arrowstyle="-|>", color=BLACK, lw=FRAME_PT, mutation_scale=18,
                                        shrinkA=2, shrinkB=4))
        return [(f, i, l, float(slopes[f][i])) for f, i, l in use]
    return []


def defect_pressure_panels(P, curves, labels, bare, conditions, model="L3", max_marks=3):
    """Flux against upstream pressure through a defective oxide on a perfect metal, for several defect
    area fractions, with the bare metal for reference; the process controlling a few points and the local
    slope there are written on the plot.

    Parameters
    ----------
    P
        upstream pressures (Pa)
    curves
        {f: J}: the flux at each pressure for each defect area fraction f; f = 0 is the perfect
        oxide (L2b, or L2b+L6 for Model 2)
    labels
        {f: [wall label at each pressure]} (``regime_grid(...)['label'][:, 0]``)
    bare
        the bare metal's flux at each pressure (L1, or L1+L6)
    conditions
        dict(T (K), L_oxide, L_metal, P_down, metal, oxide, defect: 'pinholes' by default)
    model
        'L3' (Model 1) or 'L3L6' (Model 2)
    max_marks
        the most regimes labelled (``regime_marks``)

    Notes
    -----
    Defective walls are the L3 hue with one marker and line style per fraction, the perfect oxide the L2b
    hue, the bare metal the L1 hue, dashed. One panel, 'flux'.
    """
    c = conditions
    P = np.asarray(P, float)
    curves = {float(f): np.asarray(J, float) for f, J in curves.items()}
    labels = {float(f): list(v) for f, v in labels.items()}
    bare = np.asarray(bare, float)
    fractions = sorted(curves)
    fig, ax = new_figure()
    entries, ys, k = [], [], 0
    for f in fractions:
        if f == 0:
            kw = _curve(ax, P, curves[f], level_style("L2b"), z=5)
            entries.append((kw, "No defects (f = 0)"))
        else:
            marker, ls = CONDITION_MARKS[(k + 1) % len(CONDITION_MARKS)]
            kw = _curve(ax, P, curves[f], {**level_style("L3"), "marker": marker, "ls": ls}, z=4)
            entries.append((kw, f"f = {100 * f:g} %"))
            k += 1
        ys.append(curves[f])
    kb = _curve(ax, P, bare, {**level_style("L1"), "ls": (0, (4, 2))})
    entries.append((kb, "No oxide"))
    ys.append(bare)
    yall = np.concatenate(ys)
    set_log_x(ax, P, pad_decades=0.3)
    set_log_y(ax, yall, pad_decades=0.5)
    ax.set_xlabel(P_UP)
    ax.set_ylabel(FLUX)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    marked = _mark_regimes(ax, regime_marks(curves, labels, max_marks), P, curves, renderer)
    _entries_key(fig, ax, entries, ncol=3)

    defect = c.get("defect", "pinholes")
    temp = f"{c['T']:.0f}~K" if c.get("T") is not None else ""
    shown = [f for f in fractions if f > 0]
    slopes0 = ", ".join(f"{local_slope(P, curves[f])[0]:.2f} ($f$ = {100 * f:g}~\\%)" for f in fractions)
    words = "; ".join(
        f"{regime_short(l).replace(chr(10), ', ').lower()} at {tex_num(P[i])}~Pa on "
        + ("the perfect oxide" if f == 0 else f"the {100 * f:g}~\\% curve") + f", $n$ = {s:.2f}"
        for f, i, l, s in marked)
    text = (f"Hydrogen flux $J$ against upstream pressure through a {_length(c['L_oxide'])} {_oxide(c['oxide'])} "
            f"oxide with {defect} on {_length(c['L_metal'])} of {_tex(_alloy(c['metal']))}"
            + (f" at {temp}" if temp else "")
            + f", from {_model_words(model)} ({_level_name(model)}), for {defect} area fractions $f$ = "
            + tex_join([f"{100 * f:g}" for f in shown]) + "~\\%"
            + (" and the perfect oxide ($f$ = 0)" if 0.0 in curves else "")
            + f", with the bare metal for reference. {defect.capitalize()} are the only oxide defect"
            + (f"; downstream pressure {tex_num(c['P_down'])}~Pa" if c.get("P_down") is not None else "") + ". ")
    if marked:
        text += ("Labels name the process controlling the flux at that point, as the package labels it, and the "
                 f"local slope $n$ = d$\\log J$/d$\\log P$: {words}. ")
    text += f"At the lowest pressure the slopes are {slopes0}; the bare metal's is {local_slope(P, bare)[0]:.2f}."
    return [Panel("flux", fig, ax, text, np.tile(P, len(ys)), yall, keyed=True)]


# --------------------------------------------------------------------------------------------------
# 6. A permeation experiment against the model
# --------------------------------------------------------------------------------------------------

#: Isotherm -> marker, hottest first; the measured points are black.
ISOTHERM_MARKS = ["o", "s", "^", "D", "v", "P", "X"]


def power_law_fit(P, J):
    """(n, its standard error, A) of J = A P^n, least squares of log10 J against log10 P."""
    lp, lj = np.log10(np.asarray(P, float)), np.log10(np.asarray(J, float))
    if len(lp) > 2:
        c, V = np.polyfit(lp, lj, 1, cov=True)
        se = float(np.sqrt(V[0, 0]))
    else:
        c, se = np.polyfit(lp, lj, 1), np.nan
    return float(c[0]), se, float(10 ** c[1])


def _isotherms(T):
    T = np.round(np.asarray(T, float), 6)
    return T, sorted(set(T.tolist()), reverse=True)


def isotherm_fits(T, P, J):
    """One power law per temperature: a DataFrame with T (K), points, P_lo, P_hi (Pa), n, se and A,
    hottest first."""
    T, temps = _isotherms(T)
    P, J = np.asarray(P, float), np.asarray(J, float)
    rows = []
    for t in temps:
        m = T == t
        n, se, A = power_law_fit(P[m], J[m])
        rows.append(dict(T=t, points=int(m.sum()), P_lo=P[m].min(), P_hi=P[m].max(), n=n, se=se, A=A))
    return pd.DataFrame(rows)


def _deg(TK):
    return f"{TK - 273.15:.0f}"


def experiment_check_panels(T, P, J, model=None, source="Measured", conditions=None, show=None):
    """A permeation experiment against the model: the measured flux against pressure for a few isotherms,
    each with its power-law fit and the model's flux at the same points; and the fitted pressure exponent
    n of every isotherm against temperature, measured and modelled.

    Parameters
    ----------
    T, P, J
        the measured points: temperature (K), pressure (Pa) and flux (mol m^-2 s^-1)
    model
        {level: model flux at each measured point}, e.g. {'L3': ..., 'L3L6': ...}; each is fitted
        per isotherm exactly as the data are
    source
        the data's name on the figure and in the captions, e.g. 'Röhrig et al. (1975)'
    conditions
        caption words for the model: dict(metal, oxide, L_oxide, L_metal, specimen) (all optional)
    show
        the temperatures (K) drawn in the flux figure; default all, or the hottest, middle and
        coldest when there are more than three

    Notes
    -----
    The data are black (a marker per isotherm), the fits grey dashed, the model in its level's style.
    Panels 'flux' and 'exponent'. The measured over model flux of each level (the geometric mean over an
    isotherm's points) is in the captions.
    """
    c = conditions or {}
    T, temps = _isotherms(T)
    P, J = np.asarray(P, float), np.asarray(J, float)
    model = {lv: np.asarray(v, float) for lv, v in (model or {}).items()}
    fits = isotherm_fits(T, P, J)
    if show is None:
        show = temps if len(temps) <= 3 else [temps[0], temps[len(temps) // 2], temps[-1]]
    show = [t for t in temps if any(np.isclose(t, s) for s in show)]
    mfits = {lv: isotherm_fits(T, P, v) for lv, v in model.items()}
    ratio = {lv: np.array([float(np.exp(np.mean(np.log(J[T == t] / v[T == t])))) for t in temps])
             for lv, v in model.items()}
    out = []

    # ---- the flux at a few isotherms
    fig, ax = new_figure()
    entries, xs, ys = [], [], []
    for k, t in enumerate(show):
        m = T == t
        order = np.argsort(P[m])
        Pm, Jm = P[m][order], J[m][order]
        row = fits[fits["T"] == t].iloc[0]
        ax.plot(Pm, row.A * Pm ** row.n, zorder=2, **REF_LINE)
        marker = ISOTHERM_MARKS[k % len(ISOTHERM_MARKS)]
        for lv, v in model.items():                    # the model at the measured points: the isotherm's marker, open
            ax.plot(Pm, v[m][order], zorder=3, **_style_kw({**level_style(lv), "marker": marker, "mfc": "white"}))
            ys.append(v[m][order])
            xs.append(Pm)
        kw = dict(ls="none", marker=marker, ms=11, color=BLACK, mfc=BLACK, mec=BLACK, mew=1.6)
        ax.plot(Pm, Jm, zorder=5, **kw)
        entries.append((kw, f"{_deg(t)} °C\n$n$ = {row.n:.2f}"))
        xs.append(Pm)
        ys.append(Jm)
    entries.append((dict(REF_LINE), "Power-law fits"))
    for lv in model:
        entries.append((_style_kw({**level_style(lv), "marker": None}), f"Model, {_level_name(lv)}"))
    allx, ally = np.concatenate(xs), np.concatenate(ys)
    set_log_x(ax, allx, pad_decades=0.2)
    set_log_y(ax, ally, pad_decades=0.3)
    ax.set_xlabel(r"H$_2$ pressure $P$ (Pa)")
    ax.set_ylabel(FLUX)
    where, _ = _entries_key(fig, ax, entries, ncol=3)
    where = "in the key" if where == "key" else "beside each isotherm's temperature"
    model_words = _experiment_model_words(c, model)
    text = (f"Hydrogen flux against pressure: {_tex(source)} at {tex_join([_deg(t) for t in show])}~$^\\circ$C "
            f"({tex_join([str(int((T == t).sum())) for t in show])} points), each with its power law $J = A P^n$ "
            f"(grey dashed; $n$ {where})"
            + (f", and {model_words} at the same points (open marks in the isotherm's shape)" if model else "") + ". "
            + (f"Specimen: {_tex(c['specimen'])}. " if c.get("specimen") else ""))
    for lv, r in ratio.items():
        rr = r[[temps.index(t) for t in show]]
        text += (f"Measured over {_level_name(lv)} flux: {rr.min():.2f}" + (f"--{rr.max():.2f}" if len(rr) > 1 else "")
                 + ". ")
    out.append(Panel("flux", fig, ax, text.strip(), allx, ally, keyed=True))

    # ---- the exponent of every isotherm
    fig, ax = new_figure()
    Tc = fits["T"].to_numpy() - 273.15
    n, se = fits["n"].to_numpy(), fits["se"].to_numpy()
    meas = dict(ls="none", marker="o", ms=11, color=BLACK, mfc=BLACK, mec=BLACK, mew=1.6)
    ax.errorbar(Tc, n, yerr=np.nan_to_num(se), ecolor=BLACK, elinewidth=FRAME_PT, capsize=6, capthick=FRAME_PT,
                zorder=5, **meas)
    entries = [(meas, _tex(source))]
    vals = [n, n + np.nan_to_num(se), n - np.nan_to_num(se)]
    for lv, f in mfits.items():
        kw = _style_kw({**level_style(lv), "mfc": "white"}, ms=10)
        ax.plot(f["T"].to_numpy() - 273.15, f["n"].to_numpy(), zorder=4, **kw)
        entries.append((kw, f"Model, {_level_name(lv)}"))
        vals.append(f["n"].to_numpy())
    sieverts = ax.axhline(0.5, zorder=1, **REF_LINE)
    entries.append((dict(REF_LINE), "Sieverts' law, $n$ = 0.5"))
    span = Tc.max() - Tc.min() if len(Tc) > 1 else 50.0
    ax.set_xlim(Tc.min() - 0.08 * span, Tc.max() + 0.08 * span)
    set_linear_y(ax, np.concatenate(vals), frac=0.15, include=[sieverts.get_ydata()[0]])
    _tidy_linear(ax.yaxis, *ax.get_ylim(), n=6)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel(r"Pressure exponent $n$ ($J \propto P^n$)")
    _entries_key(fig, ax, entries, ncol=2)
    text = (f"Pressure exponent $n$ of $J = A P^n$, fitted to each isotherm of {_tex(source)} "
            f"({len(temps)} isotherms, {_deg(temps[-1])}--{_deg(temps[0])}~$^\\circ$C; error bars: one standard "
            f"error): $n$ = {n.min():.2f}--{n.max():.2f}.")
    for lv, f in mfits.items():
        text += (f" Model {_level_name(lv)}, fitted the same way at the measured pressures: "
                 f"$n$ = {f['n'].min():.3f}--{f['n'].max():.3f}; measured over model flux "
                 f"{ratio[lv].min():.2f}--{ratio[lv].max():.2f}.")
    if model_words:
        text += f" The model is {model_words}."
    text += " Grey dashed: Sieverts' law, $n$ = 0.5."
    out.append(Panel("exponent", fig, ax, text, np.r_[Tc, Tc], np.r_[n, n], keyed=True))
    return out


def _experiment_model_words(c, model):
    if not model:
        return ""
    levels = tex_join([f"{_level_name(lv)}" for lv in model])
    parts = []
    if c.get("oxide") and c.get("L_oxide") is not None:
        parts.append(f"a {_length(c['L_oxide'])} {_oxide(c['oxide'])} oxide")
    if c.get("metal"):
        parts.append(f"{_length(c['L_metal'])} of {_tex(_alloy(c['metal']))}" if c.get("L_metal") is not None
                     else _tex(_alloy(c["metal"])))
    wall = " on ".join(parts)
    return f"the model ({levels}" + (f": {wall}" if wall else "") + ")"
