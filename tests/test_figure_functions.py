"""Every figure function of the package draws in the house style.

Each public figure function is called on a few points, built the way its notebook builds them
(real model calls on short grids; small synthetic tables where the real input is an SA scan),
and every figure it returns must pass ``calculations.plotting.output.figure_problems`` with no
problem, the check ``save_panels`` runs on every panel (``plotting.style.check_figure``: TeX Gyre
Heros, no text below 14 pt, black text, a 2.2 pt black frame, no line thinner than the frame, no
grid, no legend inside the axes; and, where a panel carries the data it drew, every point inside
the axes), and be 180 mm wide, which check_figure does not measure.

Coverage is enforced: the figure functions are discovered by introspection, and one without a
builder here fails ``test_every_figure_function_has_a_builder``. In the figure modules every
public function is a figure unless it is listed in HELPERS; in ``sensitivity.py``, which is
mostly not about figures, the figure functions are the ones named ``plot_*`` or ``*_panel(s)``.
The module lists are checked against the code too: a module of ``calculations`` whose code draws
must be one of them, and a public function of ``sensitivity.py`` that draws must be named as a
figure (``test_every_drawing_module_is_checked``, ``test_every_drawing_function_is_named_as_a_figure``).
The plotly pages (``parallel_coordinates_*``) are not matplotlib figures: they are checked
against the plotly template of the house style instead.
"""
import ast
import functools
import importlib
import inspect
import pathlib

import matplotlib
matplotlib.use("Agg")                     # no window server in a test run
import matplotlib.pyplot as plt           # noqa: E402
import numpy as np                        # noqa: E402
import pandas as pd                       # noqa: E402
import pytest                             # noqa: E402
from scipy import stats                   # noqa: E402

import calculations                       # noqa: E402
from calculations.config.model_config import R as R_GAS    # noqa: E402
from calculations.plotting.output import Panel, figure_problems   # noqa: E402
from calculations.plotting.style import FIGSIZE, MM        # noqa: E402
from conftest import ROOT                 # noqa: E402

#: The modules whose figures are checked, as names under ``calculations``. In FIGURE_ONLY, every
#: public function is a figure unless HELPERS lists it; elsewhere only plot_* and *_panel(s) are.
FIGURE_ONLY = ("level_figures", "surface_figures", "sweep_figures", "two_sided_figures",
               "report_figures")
NAMED_FIGURES = ("sensitivity",)

#: Public functions of the figure modules that draw no figure.
HELPERS = {
    "surface_figures.regimes": "the regime of each point, an array of labels",
    "surface_figures.segment_slopes": "fitted log-log slopes per regime, numbers",
    "surface_figures.net_slope": "one fitted log-log slope, a number",
    "surface_figures.coincide_words": "caption words for curves that lie on each other",
    "surface_figures.fit_ref": "caption text for a fit's expected activation energy",
    "sweep_figures.level_layers": "the layers of a level's wall, a set",
    "sweep_figures.alloy_name": "an alloy's name for a caption",
    "sweep_figures.p_label": "a pressure written as a curve name",
    "sweep_figures.curve": "builds the input record that sweep_panels draws",
    "sweep_figures.fit": "an Arrhenius or power-law fit, numbers",
    "sweep_figures.exponent_text": "the key text of a fitted exponent",
    "sweep_figures.show": "displays panels already drawn, in a notebook",
    "report_figures.layer_properties": "the oxide and metal properties at T, dicts",
    "report_figures.wall_point": "one point's flux and wall label",
    "report_figures.regime_grid": "the (P, T) grid of fluxes and labels a regime map draws",
    "report_figures.map_name": "a region's short name on the map",
    "report_figures.select_laws": "the published laws that can be drawn, and why the others are not",
    "report_figures.law": "an Arrhenius law's value",
    "report_figures.arrhenius_fit": "an Arrhenius fit, numbers",
    "report_figures.law_ratios": "the input over each published law, a table",
    "report_figures.regime_marks": "where to write the controlling process on a pressure curve",
    "report_figures.local_slope": "the local log-log slope, numbers",
    "report_figures.power_law_fit": "a power-law fit, numbers",
    "report_figures.isotherm_fits": "a power-law fit per isotherm, a table",
}

N = 8          # points per sweep (the notebooks use CONDITIONS['n_points'] = 40)


def _is_figure_name(name):
    return name.startswith("plot_") or name.endswith(("_panel", "_panels"))


def _public_functions(module_name):
    mod = importlib.import_module(f"calculations.{module_name}")
    return {name for name, fn in inspect.getmembers(mod, inspect.isfunction)
            if fn.__module__ == mod.__name__ and not name.startswith("_")}


#: A call to one of these draws a figure (matplotlib or plotly).
DRAWING_CALLS = {"subplots", "figure", "new_figure", "use_style", "Figure", "Parcoords", "imshow", "pcolormesh"}


def _drawing_functions(module_name):
    """Top-level functions of ``calculations/<module_name>.py`` whose body draws."""
    tree = ast.parse((ROOT / "calculations" / f"{module_name}.py").read_text(encoding="utf-8"))
    found = set()
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            calls = {c.func.attr if isinstance(c.func, ast.Attribute) else getattr(c.func, "id", None)
                     for c in ast.walk(node) if isinstance(c, ast.Call)}
            if calls & DRAWING_CALLS:
                found.add(node.name)
    return found


def _discovered():
    """'module.function' of every figure function the modules define."""
    found = {f"{m}.{n}" for m in FIGURE_ONLY for n in _public_functions(m)}
    found |= {f"{m}.{n}" for m in NAMED_FIGURES for n in _public_functions(m) if _is_figure_name(n)}
    return found - set(HELPERS)


# --------------------------------------------------------------------------------------------------
# Shared inputs: the study's configuration and the sweeps several builders draw
# --------------------------------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def _setup():
    from calculations.config.model_config import CONDITIONS, build_simulation_config
    return build_simulation_config(), CONDITIONS


def _logspace(bounds, n=N):
    return np.logspace(np.log10(bounds[0]), np.log10(bounds[1]), n)


def _loglog(x, y):
    """(slope, intercept, r2) of log10 y against log10 x."""
    f = stats.linregress(np.log10(x), np.log10(y))
    return f.slope, f.intercept, f.rvalue ** 2


def _layers(T):
    """Model 1 oxide and metal properties at T, with the study's thicknesses."""
    from calculations.oxide_permeation import get_metal_properties_at_T, get_oxide_properties_at_T
    sim, _ = _setup()
    ox = dict(get_oxide_properties_at_T(sim["oxide_name"], T), thickness=sim["L_oxide"])
    me = dict(get_metal_properties_at_T(sim["metal_name"], T), thickness=sim["L_metal"])
    return ox, me


def _surface_props(T):
    """Model 2 properties at T: the oxide surface and transport (get_all_properties) and the bare
    metal surface, as the Surface_proposal and effect-of notebooks take them."""
    from calculations.config.model_config import METALS, get_surface_kinetics_from_config
    from calculations.surface_kinetics import get_all_properties
    sim, _ = _setup()
    props = get_all_properties(sim["oxide_name"], sim["metal_name"], T)
    sm = get_surface_kinetics_from_config(sim["metal_name"], T, METALS)
    return {k: props[k] for k in ("k_diss", "K_eq", "D_ox", "K_ox", "D_m", "K_s_m")}, sm


def _crossover(P, frac_a, frac_b):
    """The pressure where frac_a falls below frac_b (Surface_proposal's find_crossover)."""
    ok = np.isfinite(frac_a) & np.isfinite(frac_b)
    diff, Pv = frac_a[ok] - frac_b[ok], P[ok]
    sc = np.where(np.diff(np.sign(diff)))[0]
    if len(sc) and diff[sc[0]] > 0 and diff[sc[0] + 1] < 0:
        return Pv[sc[0]]
    return None


def _surface_fractions(r):
    res = r["resistances"]
    return tuple(res.get(f"fraction_{k}", np.nan) for k in ("surface", "oxide", "metal"))


@functools.lru_cache(maxsize=None)
def _l2l6():
    """L2+L6 (Surface_proposal, L2+L6 cells) on 15 pressures and 8 temperatures: real solver calls."""
    from calculations.config.model_config import METALS, OXIDES
    from calculations.surface_kinetics import solve_steady_state_flux_direct
    sim, C = _setup()
    T_op, L_m, L_ox, P_down = sim["T_operating"], sim["L_metal"], sim["L_oxide"], sim["P_downstream"]
    pr, _ = _surface_props(T_op)
    P = _logspace(C["P_range"], 15)

    def solve(Pk, props, k_diss=None):
        return solve_steady_state_flux_direct(Pk, P_down, L_m, k_diss or props["k_diss"], props["K_eq"],
                                              props["D_ox"], props["K_ox"], L_ox, props["D_m"], props["K_s_m"])
    rs = [solve(Pk, pr) for Pk in P]
    J = np.array([r["J_ss"] for r in rs])
    theta = np.array([r["theta"] for r in rs])
    fs, fo, fm = (np.array(v) for v in zip(*[_surface_fractions(r) for r in rs]))

    # Arrhenius: one fixed pressure per regime, the median of where that step holds over 90 %
    T = np.linspace(*C["T_range"], N)
    oxide, metal = OXIDES[sim["oxide_name"]], METALS[sim["metal_name"]]
    E_ref = {"surface": oxide["surface_kinetics"]["E_diss"], "oxide": oxide["E_D_ox"] + oxide["H_sol_ox"],
             "metal": metal["E_D"] + metal["H_s"]}
    cases = []
    for regime, frac in (("surface", fs), ("oxide", fo), ("metal", fm)):
        dom = P[frac > 0.90]
        if len(dom) <= 3:
            cases.append({"regime": regime, "P_fixed": None, "J": None, "E_ref": E_ref[regime]})
            continue
        P_fixed = float(np.median(dom))
        Jt, classes = [], []
        for Tk in T:
            r = solve(P_fixed, _surface_props(Tk)[0])
            Jt.append(r["J_ss"])
            f = dict(zip(("surface", "oxide", "metal"), _surface_fractions(r)))
            top = max(f, key=f.get)
            classes.append(f"pure_{top}" if f[top] >= 0.99 else (f"mixed_{top}" if f[top] >= 0.5 else "mixed"))
        Jt, classes = np.array(Jt), np.array(classes)
        pure = (classes == f"pure_{regime}") & (Jt > 0)
        fit = None
        if pure.sum() >= 3:
            lr = stats.linregress(1000 / T[pure], np.log(Jt[pure]))
            fit = {"slope": lr.slope, "intercept": lr.intercept, "r_sq": lr.rvalue ** 2,
                   "E_a": -lr.slope * R_GAS * 1000, "valid": pure, "n_pure": int(pure.sum())}
        cases.append({"regime": regime, "P_fixed": P_fixed, "J": Jt, "classes": classes, "fit": fit,
                      "E_ref": E_ref[regime]})

    # the limit check: fast dissociation recovers the series-resistance flux
    k_fast = 1e-3
    alpha, beta = pr["D_ox"] * pr["K_ox"] / L_ox, pr["D_m"] * pr["K_s_m"] / L_m
    J_series = (np.sqrt(P) - np.sqrt(P_down)) / (1 / alpha + 1 / beta)
    J_fast = np.array([solve(Pk, pr, k_diss=k_fast)["J_ss"] for Pk in P])
    return dict(P=P, J=J, theta=theta, fs=fs, fo=fo, fm=fm, T_C=T_op - 273.15, k_fast=k_fast,
                crossovers=[("S→O", _crossover(P, fs, fo)), ("O→M", _crossover(P, fo, fm))],
                arrhenius={"inv_T": 1000 / T, "cases": cases}, J_series=J_series, J_fast=J_fast)


# --------------------------------------------------------------------------------------------------
# level_figures (Proposal.ipynb): real model calls on N-point sweeps
# --------------------------------------------------------------------------------------------------

def _single_layer(level):
    from calculations.config.model_config import METALS, OXIDES
    from calculations.level_figures import single_layer_panels
    from calculations.oxide_permeation import get_oxide_properties_at_T, molecular_diffusion_flux
    from calculations.permeation_calc import calculate_simple_metal_flux
    from calculations.utils import get_diffusivity, get_permeability, get_solubility
    sim, C = _setup()
    T_op, P_down = sim["T_operating"], sim["P_downstream"]
    P, T = _logspace(C["P_range"]), np.linspace(*C["T_range"], N)
    if level == "L1":
        metal = METALS[sim["metal_name"]]
        name, L, L_sweep = sim["metal_name"], sim["L_metal"], _logspace(C["L_metal_range"])

        def flux(Tk, Pk, Lk):
            return calculate_simple_metal_flux(get_diffusivity(Tk, metal), get_solubility(Tk, metal), Lk, Pk,
                                               P_down)["flux"]
        phi = np.array([get_permeability(Tk, metal) for Tk in T])
        E_expected, slope_expected = metal["E_D"] + metal["H_s"], 0.5
        analytical = lambda Tk, Pk: get_permeability(Tk, metal) * np.sqrt(Pk) / L     # noqa: E731
    else:
        oxide = OXIDES[sim["oxide_name"]]
        name, L, L_sweep = sim["oxide_name"], sim["L_oxide"], _logspace(C["L_oxide_range"])

        def flux(Tk, Pk, Lk):
            p = get_oxide_properties_at_T(sim["oxide_name"], Tk)
            return molecular_diffusion_flux(p["D_ox"], p["K_ox"], Lk, Pk, P_down)
        phi = np.array([np.prod([get_oxide_properties_at_T(name, Tk)[k] for k in ("D_ox", "K_ox")]) for Tk in T])
        E_expected, slope_expected = oxide["E_D_ox"] + oxide["H_sol_ox"], 1.0

        def analytical(Tk, Pk):
            p = get_oxide_properties_at_T(name, Tk)
            return p["D_ox"] * p["K_ox"] * (Pk - P_down) / L
    J_P = np.array([flux(T_op, Pk, L) for Pk in P])
    s_P, i_P, r2_P = _loglog(P, J_P)
    lr = stats.linregress(1000 / T, np.log(phi))
    P_ref = C["P_upstream"]
    J_L = np.array([flux(T_op, P_ref, Lk) for Lk in L_sweep])
    s_L, _, r2_L = _loglog(L_sweep, J_L)
    J_theory = J_L[N // 2] * L_sweep[N // 2] / L_sweep
    parity = [(Tk, np.array([analytical(Tk, Pk) for Pk in P]), np.array([flux(Tk, Pk, L) for Pk in P]))
              for Tk in np.linspace(*C["T_range"], 4)]
    return single_layer_panels(
        level,
        pressure=dict(P=P, J=J_P, slope=s_P, intercept=i_P, r2=r2_P, expected=slope_expected),
        temperature=dict(T=T, phi=phi, E=-lr.slope * R_GAS * 1000, E_expected=E_expected, r2=lr.rvalue ** 2,
                         slope=lr.slope, intercept=lr.intercept),
        thickness=dict(L=L_sweep, J=J_L, J_theory=J_theory, slope=s_L, r2=r2_L, expected=-1.0),
        parity=parity, conditions=dict(name=name, T=T_op, P_ref=P_ref, L=L, P_down=P_down))


def build_single_layer_panels():
    """Level 1 and Level 2a: calculate_simple_metal_flux and molecular_diffusion_flux (real)."""
    return _single_layer("L1") + _single_layer("L2a")


def build_level2b_panels():
    """Level 2b: calculate_oxide_metal_system against Level 1 and 2a (real)."""
    from calculations.interface_solver import calculate_oxide_metal_system
    from calculations.level_figures import level2b_panels
    from calculations.oxide_permeation import molecular_diffusion_flux
    from calculations.permeation_calc import calculate_simple_metal_flux
    sim, C = _setup()
    T_op, P_down = sim["T_operating"], sim["P_downstream"]
    ox, me = _layers(T_op)
    P, T = _logspace(C["P_range"]), np.linspace(*C["T_range"], N)
    l1 = lambda Pk, m, L: calculate_simple_metal_flux(m["D_metal"], m["K_s_metal"], L, Pk, P_down)["flux"]  # noqa: E731
    J2b = np.array([calculate_oxide_metal_system(Pk, P_down, ox, me)["flux"] for Pk in P])
    J1 = np.array([l1(Pk, me, me["thickness"]) for Pk in P])
    J2a = np.array([molecular_diffusion_flux(ox["D_ox"], ox["K_ox"], ox["thickness"], Pk, P_down) for Pk in P])
    P_fixed = C["P_upstream"]
    J2b_T, J1_T = [], []
    for Tk in T:
        o, m = _layers(Tk)
        J2b_T.append(calculate_oxide_metal_system(P_fixed, P_down, o, m)["flux"])
        J1_T.append(l1(P_fixed, m, m["thickness"]))
    lr = stats.linregress(1000 / T, np.log(J2b_T))
    thin = dict(ox, thickness=C["L_oxide_range"][0])
    L_m = _logspace(C["L_metal_range"])
    J2b_L = np.array([calculate_oxide_metal_system(P_fixed, P_down, thin, dict(me, thickness=L))["flux"] for L in L_m])
    J1_L = np.array([l1(P_fixed, me, L) for L in L_m])
    J_ox = molecular_diffusion_flux(thin["D_ox"], thin["K_ox"], thin["thickness"], P_fixed, 0)
    i_tr = int(np.argmax(J2b_L / J_ox < 0.9))
    delta = _logspace(C["L_oxide_range"][::-1])
    P_norm = np.array([calculate_oxide_metal_system(P_fixed, P_down, dict(ox, thickness=d), me)
                       ["P_interface_normalized"] for d in delta])
    return level2b_panels(
        pressure=dict(P=P, J2b=J2b, J1=J1, J2a=J2a),
        temperature=dict(T=T, J2b=np.array(J2b_T), J1=np.array(J1_T), P=P_fixed, E_app=-lr.slope * R_GAS * 1000,
                         r2=lr.rvalue ** 2),
        thickness=dict(L=L_m, J2b=J2b_L, J1=J1_L, J_oxide_limit=J_ox, delta=thin["thickness"], P=P_fixed,
                       L_transition=L_m[i_tr] if i_tr > 0 else None),
        limit=dict(delta=delta, P_norm=P_norm, delta_99=delta[P_norm > 0.99][0] if (P_norm > 0.99).any() else None),
        conditions=dict(metal=sim["metal_name"], oxide=sim["oxide_name"], T=T_op, L_oxide=sim["L_oxide"],
                        L_metal=sim["L_metal"]))


def build_level3_panels():
    """Level 3: calculate_parallel_path_flux with pinholes, against Level 2b and Level 1 (real)."""
    from calculations.interface_solver import calculate_oxide_metal_system
    from calculations.level_figures import level3_panels
    from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
    from calculations.permeation_calc import calculate_simple_metal_flux
    sim, C = _setup()
    T_op, P_down = sim["T_operating"], sim["P_downstream"]
    ox, me = _layers(T_op)
    P = _logspace(C["P_range"])
    pin = lambda f: {"area_fraction": f, "type": "pinhole"}      # noqa: E731
    l1 = lambda Pk: calculate_simple_metal_flux(me["D_metal"], me["K_s_metal"], me["thickness"], Pk, P_down)["flux"]  # noqa: E731
    curves = [(f, np.array([calculate_oxide_metal_system(Pk, P_down, ox, me)["flux"] if f == 0 else
                            calculate_parallel_path_flux(Pk, P_down, ox, me, pin(f))["flux_total"] for Pk in P]))
              for f in C["defect_fractions_compare"]]
    P_fixed = C["P_upstream"]
    f_sweep = _logspace(C["defect_fraction_range"])
    rs = [calculate_parallel_path_flux(P_fixed, P_down, ox, me, pin(f)) for f in f_sweep]
    J_tot = np.array([r["flux_total"] for r in rs])
    J_def = np.array([r["flux_defect_contribution"] for r in rs])
    J_int = np.array([r["flux_intact_contribution"] for r in rs])
    J_L2b, J_L1 = calculate_oxide_metal_system(P_fixed, P_down, ox, me)["flux"], l1(P_fixed)
    crosses = J_def > J_int
    PRF = J_L1 / J_tot
    PRF_perfect = J_L1 / J_L2b
    T = np.linspace(*C["T_range"], N)
    J2b_T, J3_T = [], []
    for Tk in T:
        o, m = _layers(Tk)
        J2b_T.append(calculate_oxide_metal_system(P_fixed, P_down, o, m)["flux"])
        J3_T.append(calculate_parallel_path_flux(P_fixed, P_down, o, m, pin(C["defect_limit_check"]))["flux_total"])
    return level3_panels(
        pressure=dict(P=P, curves=curves, J1=np.array([l1(Pk) for Pk in P])),
        fraction=dict(f=f_sweep, J_total=J_tot, J_defect=J_def, J_intact=J_int, J_L2b=J_L2b, J_L1=J_L1,
                      f_crossover=f_sweep[np.argmax(crosses)] if crosses.any() else None, P=P_fixed),
        prf=dict(f=f_sweep, PRF=PRF, PRF_perfect=PRF_perfect,
                 f_half=f_sweep[np.argmin(np.abs(PRF - PRF_perfect / 2))]),
        limit=dict(T=T, J_L2b=np.array(J2b_T), J_L3=np.array(J3_T), f_check=C["defect_limit_check"]),
        conditions=dict(metal=sim["metal_name"], oxide=sim["oxide_name"], T=T_op, L_oxide=sim["L_oxide"],
                        L_metal=sim["L_metal"], defect_type="pinhole"))


# --------------------------------------------------------------------------------------------------
# surface_figures (Surface_proposal.ipynb): real solver calls on 15 pressures
# --------------------------------------------------------------------------------------------------

L2L6_MODEL = "L2+L6 (a perfect oxide on a perfect metal, with oxide-surface kinetics)"


def build_regime_flux_panel():
    """L2+L6 flux coloured by the limiting step: solve_steady_state_flux_direct (real)."""
    from calculations.surface_figures import regime_flux_panel
    d = _l2l6()
    panel, _ = regime_flux_panel(d["P"], d["J"], d["fs"], d["fo"], d["fm"], model=L2L6_MODEL,
                                 what=f" at {d['T_C']:.0f}~\\textdegree C")
    return [panel]


def build_resistance_panel():
    """L2+L6 resistance fractions and crossovers: solve_steady_state_flux_direct (real)."""
    from calculations.surface_figures import resistance_panel
    d = _l2l6()
    return [resistance_panel(d["P"], {"surface": d["fs"], "oxide": d["fo"], "metal": d["fm"]}, d["crossovers"],
                             model="L2+L6")]


def build_parity_panel():
    """L2+L6 at fast dissociation against the series-resistance flux (real)."""
    from calculations.plotting.colours import level_style
    from calculations.surface_figures import parity_panel
    d = _l2l6()
    J_unit = r"mol m$^{-2}$ s$^{-1}$"
    return [parity_panel([(d["J_series"], d["J_fast"], "L2+L6, $k_\\mathrm{diss}$ = 1e-3", level_style("L2bL6"))],
                         f"Series-resistance flux ({J_unit})", f"L2+L6 flux ({J_unit})",
                         ["$k_\\mathrm{diss} \\to \\infty$", "validated"],
                         "Limit check: fast dissociation recovers the series-resistance flux.")]


def build_arrhenius_panel():
    """L2+L6 flux against 1000/T at one pressure per regime (real; the metal case has no pressure)."""
    from calculations.surface_figures import arrhenius_panel
    return [arrhenius_panel(_l2l6()["arrhenius"], "L2+L6")]


def build_l2l6_panels():
    """The four L2+L6 figures from the same real sweeps."""
    from calculations.surface_figures import l2l6_panels
    d = _l2l6()
    return l2l6_panels(d["P"], d["J"], d["fs"], d["fo"], d["fm"], d["crossovers"], d["arrhenius"],
                       d["J_series"], d["J_fast"], k_fast=d["k_fast"], T_C=d["T_C"])


def build_two_resistance_panels():
    """L1+L6 (bare metal surface) and L2a+L6 (oxide surface alone): solve_steady_state_flux_L1L6 and
    solve_steady_state_flux_L2aL6 (real), each with its fast-dissociation limit."""
    from calculations.surface_figures import two_resistance_panels
    from calculations.surface_kinetics import solve_steady_state_flux_L1L6, solve_steady_state_flux_L2aL6
    sim, C = _setup()
    T_op, L_m, L_ox, P_down = sim["T_operating"], sim["L_metal"], sim["L_oxide"], sim["P_downstream"]
    pr, sm = _surface_props(T_op)
    P = _logspace(C["P_range"], 15)
    panels = []
    for layer in ("metal", "oxide"):
        if layer == "metal":
            K_eq, k_fast = sm["K_eq"], C["k_diss_sweep_range"][1]
            solve = lambda Pk, k: solve_steady_state_flux_L1L6(Pk, P_down, L_m, k, K_eq, pr["D_m"], pr["K_s_m"])  # noqa: E731
            k_diss, permeance = sm["k_diss"], pr["D_m"] * pr["K_s_m"] / L_m
        else:
            K_eq, k_fast = pr["K_eq"], 1e-3
            solve = lambda Pk, k: solve_steady_state_flux_L2aL6(Pk, P_down, k, K_eq, pr["D_ox"], pr["K_ox"], L_ox)  # noqa: E731
            k_diss, permeance = pr["k_diss"], pr["D_ox"] * pr["K_ox"] / L_ox
        rs = [solve(Pk, k_diss) for Pk in P]
        fs = np.array([r["resistances"]["fraction_surface"] for r in rs])
        fd = np.array([r["resistances"][f"fraction_{layer}"] for r in rs])
        P_cross = _crossover(P, fs, np.full_like(fs, 0.5))     # the surface share falls below half
        panels += two_resistance_panels(
            P, np.array([r["J_ss"] for r in rs]), np.array([r["theta"] for r in rs]), fs, fd, K_eq, P_cross,
            permeance * (np.sqrt(P) - np.sqrt(P_down)), np.array([solve(Pk, k_fast)["J_ss"] for Pk in P]),
            layer=layer, k_fast=k_fast, T_C=T_op - 273.15)
    return panels


def build_l3l6_panels():
    """L3+L6: calculate_mixed_defect_flux_L6, calculate_path_flux_L6 and the L2+L6 baseline (real)."""
    from calculations.surface_figures import l3l6_panels
    from calculations.surface_kinetics import (calculate_mixed_defect_flux_L6, calculate_path_flux_L6,
                                               solve_steady_state_flux_direct)
    sim, C = _setup()
    T_op, L_m, L_ox, P_down = sim["T_operating"], sim["L_metal"], sim["L_oxide"], sim["P_downstream"]
    pr, sm = _surface_props(T_op)
    k, Keq, Dox, Kox, Dm, Ksm = (pr[key] for key in ("k_diss", "K_eq", "D_ox", "K_ox", "D_m", "K_s_m"))
    dc = sim["defect_config"]
    pin = {} if sim["oxide_defects"].get("use_sieverts_pinhole") else dict(k_diss_metal=sm["k_diss"],
                                                                           K_eq_metal=sm["K_eq"])
    P = _logspace(C["P_range"], 12)
    mixed = lambda Pk, cfg, **kw: calculate_mixed_defect_flux_L6(Pk, P_down, L_m, k, Keq, Dox, Kox, L_ox, Dm, Ksm,  # noqa: E731
                                                                cfg, **kw)
    l2l6 = lambda Pk: solve_steady_state_flux_direct(Pk, P_down, L_m, k, Keq, Dox, Kox, L_ox, Dm, Ksm)["J_ss"]  # noqa: E731

    J_base = np.array([l2l6(Pk) for Pk in P])
    curves = [("baseline", 0.0, J_base)]
    total = sum(v["area_fraction"] for v in dc.values())
    for f_total in (0.001, 0.01, 0.1):
        scaled = {path: {**cfg, "area_fraction": cfg["area_fraction"] * f_total / total} for path, cfg in dc.items()}
        curves.append(("fraction", f_total, np.array([mixed(Pk, scaled, **pin)["J_total"] for Pk in P])))
    dom = max(dc, key=lambda key: dc[key]["area_fraction"])
    alpha = {"pinhole": np.inf, "crack": Dox * Kox / L_ox / dc.get("crack", {}).get("thickness_factor", 0.1),
             "grain_boundary": dc.get("grain_boundary", {}).get("diffusivity_factor", 100.0) * Dox * Kox / L_ox}[dom]
    curves.append(("full", dom, np.array([calculate_path_flux_L6(Pk, P_down, L_m, k, Keq, alpha, Dm, Ksm, path_type=dom,
                                                                 **(pin if dom == "pinhole" else {}))["flux"]
                                          for Pk in P])))

    # resistance fractions of the path carrying the most flux, at each pressure
    fracs = []
    for Pk in P:
        r = mixed(Pk, dc, **pin)
        path = r["dominant_path"]
        res = (r["defect_paths"][path]["path_result"]["resistances"] if path in r.get("defect_paths", {})
               else r["intact_path"]["resistances"])
        fracs.append(tuple(res.get(f"fraction_{s}", np.nan) for s in ("surface", "oxide", "metal")))
    fs, fo, fm = (np.array(v, float) for v in zip(*fracs))

    P_fixed = C["P_upstream"]
    f_sweep = _logspace(C["defect_fraction_range"])
    J_ref = l2l6(P_fixed)
    od = sim["oxide_defects"]
    types, f_cross = [], {}
    for dtype, extra in (("pinhole", {}), ("crack", {"thickness_factor": od.get("thickness_factor", 0.1)}),
                         ("grain_boundary", {"diffusivity_factor": od.get("diffusivity_factor", 100.0)})):
        J = np.array([mixed(P_fixed, {dtype: {**extra, "area_fraction": f}}, **(pin if dtype == "pinhole" else {}))
                      ["J_total"] for f in f_sweep])
        types.append((dtype, J))
        above = np.flatnonzero(J > J_ref)
        f_cross[dtype] = f_sweep[above[0]] if len(above) else None
    f_limit = C["defect_limit_check"]
    zero = {path: {**cfg, "area_fraction": f_limit} for path, cfg in dc.items()}
    return l3l6_panels(P, curves, stats.linregress(np.log10(P), np.log10(J_base)).slope, fs, fo, fm,
                       [("S→O", _crossover(P, fs, fo)), ("O→M", _crossover(P, fo, fm))],
                       {"P": P_fixed, "f": f_sweep, "J_ref": J_ref, "types": types, "f_cross": f_cross},
                       J_base, np.array([mixed(Pk, zero, **pin)["J_total"] for Pk in P]), f_limit=f_limit,
                       T_C=T_op - 273.15, total_fraction=total)


# --------------------------------------------------------------------------------------------------
# sweep_figures (effect-of-*.ipynb): real Model 1 calls with the wall labels
# --------------------------------------------------------------------------------------------------

def build_sweep_panels():
    """Three sweeps as the effect-of notebooks draw them, Model 1 with label_model1 (real): L3 against
    pressure at the operating point, L2b against temperature at three pressures (the 3P variant, a
    Celsius top axis), and L3 against the pinhole fraction with its no-pinhole limit."""
    from calculations import sweep_figures as sf
    from calculations.config.model_config import OXIDE_DEFECTS
    from calculations.interface_solver import calculate_oxide_metal_system
    from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
    from calculations.permeability import UNITS_SIEVERTS
    from calculations.wall_labels import label_model1
    sim, C = _setup()
    T_op, P_down, L_ox, L_m = sim["T_operating"], sim["P_downstream"], sim["L_oxide"], sim["L_metal"]
    alloy = sf.alloy_name(sim["metal_name"])

    def point(level, Tk, Pk, defects=OXIDE_DEFECTS):
        ox, me = _layers(Tk)
        r = (calculate_oxide_metal_system(Pk, P_down, ox, me) if level == "L2b" else
             calculate_parallel_path_flux(Pk, P_down, ox, me, defects))
        label = label_model1(level, r, Pk, P_down, ox, me, defects)
        return (np.nan if label == "undefined" else r.get("flux_total", r.get("flux"))), label

    def phi(J, Pk):
        return J * (L_ox + L_m) / (np.sqrt(Pk) - np.sqrt(P_down))

    panels = []
    P = _logspace(C["P_range"], 10)
    J, reg = map(np.array, zip(*[point("L3", T_op, Pk) for Pk in P]))
    panels += sf.sweep_panels("pressure", "L3", [sf.curve(f"{T_op:.0f} K", P, J, phi(J, P), reg, T_op, P, L_ox, L_m)],
                              UNITS_SIEVERTS, P_down, variant="op", alloy=alloy, group="pressure")

    T = np.linspace(*C["T_range"], N)
    P_lo, P_hi = C["P_range"]
    curves = []
    for Pc in (P_lo, np.sqrt(P_lo * P_hi), P_hi):
        J, reg = map(np.array, zip(*[point("L2b", Tk, Pc) for Tk in T]))
        curves.append(sf.curve(sf.p_label(Pc), T, J, phi(J, Pc), reg, T, Pc, L_ox, L_m))
    panels += sf.sweep_panels("temperature", "L2b", curves, UNITS_SIEVERTS, P_down, variant="3P", alloy=alloy,
                              group="temperature")

    P_up = C["P_upstream"]
    F = _logspace(C["defect_fraction_range"])
    pin = lambda f: {"type": "pinhole", "area_fraction": f}       # noqa: E731
    J, reg = map(np.array, zip(*[point("L3", T_op, P_up, pin(f)) for f in F]))
    J0 = point("L3", T_op, P_up, pin(C["defect_limit_check"]))[0]
    panels += sf.sweep_panels("pinholes", "L3", [sf.curve(f"{T_op:.0f} K", F, J, phi(J, P_up), reg, T_op, P_up, L_ox,
                                                          L_m, J0=J0, phi0=phi(J0, P_up))],
                              UNITS_SIEVERTS, P_down, variant="op", alloy=alloy, group="pinholes")
    return panels


# --------------------------------------------------------------------------------------------------
# two_sided_figures (effect-of-downstream-oxide.ipynb): real two_sided_model_wrapper calls
# --------------------------------------------------------------------------------------------------

NO_DEFECTS = {k: 0.0 for k in ("f_pinhole", "f_crack", "f_gb_defect", "f_pinhole_dn", "f_crack_dn", "f_gb_defect_dn")}


def _two_sided(params, model=1, **kw):
    from calculations.sensitivity import two_sided_model_wrapper
    r = two_sided_model_wrapper(params, model=model, **kw)
    assert not r.get("error"), r.get("error")
    return r


def _p_set():
    from calculations.plotting.captions import bold_sci
    _, C = _setup()
    P_lo, P_hi = C["P_range"]
    return {rf"$P_\mathrm{{up}}$ = {bold_sci(P, 2)} Pa": P for P in (P_lo, P_hi)}


MODEL1 = "Model 1 (L3, Henry oxide)"


def build_split_panels():
    """Model 1, a fixed total oxide split between the faces, 6 splits at two pressures (real)."""
    from calculations.two_sided_figures import split_panels
    _, C = _setup()
    L_ox, phi = C["L_oxide"], np.linspace(0.0, 1.0, 6)
    ratios = {}
    for tag, P in _p_set().items():
        J = np.array([_two_sided({**NO_DEFECTS, "P_upstream": P, "oxide_thickness": f * L_ox,
                                  "oxide_thickness_dn": (1 - f) * L_ox})["flux"] for f in phi])
        ratios[tag] = J / J[-1]
    return split_panels(MODEL1, phi, ratios, L_ox)


def build_add_downstream_panels():
    """Model 1, an oxide added on the downstream face, 5 thicknesses at two pressures (real)."""
    from calculations.two_sided_figures import add_downstream_panels
    _, C = _setup()
    L_dn = _logspace(C["L_oxide_range"], 5)
    columns, mixed = {}, {}
    for tag, P in _p_set().items():
        J0 = _two_sided({"P_upstream": P, "oxide_thickness_dn": 0.0})["flux"]
        recs = [_two_sided({"P_upstream": P, "oxide_thickness_dn": L}) for L in L_dn]
        columns[tag] = np.array([r["flux"] for r in recs]) / J0
        mixed[tag] = np.array([r["flux_mixed"] for r in recs]) / J0
    return add_downstream_panels(MODEL1, L_dn, columns, mixed, C["L_oxide"])


def build_pinhole_map_panels():
    """Model 1, oxide on both faces, a 4 x 4 map of upstream and downstream pinhole fractions (real)."""
    from calculations.two_sided_figures import pinhole_map_panels
    _, C = _setup()
    clean = {**NO_DEFECTS, "oxide_thickness_dn": C["L_oxide"]}
    F = np.logspace(-5, -1, 4)
    J0 = _two_sided(clean)["flux"]
    Jc, Sr = np.empty((4, 4)), np.empty((4, 4))
    for i, fd in enumerate(F):
        for j, fu in enumerate(F):
            r = _two_sided({**clean, "f_pinhole": fu, "f_pinhole_dn": fd})
            Jc[i, j], Sr[i, j] = r["flux"] / J0, r["spread_ratio"]
    return pinhole_map_panels(MODEL1, F, Jc, Sr, C["L_oxide"])


def build_overlap_panels():
    """Model 1, the same pinhole fraction on both faces, three overlaps and the mixed limit (real)."""
    from calculations.two_sided_figures import overlap_panels
    _, C = _setup()
    clean = {**NO_DEFECTS, "oxide_thickness_dn": C["L_oxide"]}
    F = np.logspace(-5, np.log10(0.3), 5)
    J0 = _two_sided(clean)["flux"]
    columns = {ov: np.array([_two_sided({**clean, "f_pinhole": f, "f_pinhole_dn": f}, overlap=ov, mixed=False)["flux"]
                             for f in F]) / J0 for ov in ("never", "independent", "aligned")}
    mixed = np.array([_two_sided({**clean, "f_pinhole": f, "f_pinhole_dn": f})["flux_mixed"] for f in F]) / J0
    return overlap_panels(MODEL1, F, columns, mixed)


def build_downstream_pressure_panels():
    """Model 2, the downstream pressure raised, two walls with finite and instant recombination: four
    curves and the Sieverts reference (real)."""
    from calculations.two_sided_figures import downstream_pressure_panels
    _, C = _setup()
    P_up, ratio = C["P_upstream"], np.logspace(-8, np.log10(0.5), 6)
    curves = {}
    for wall, v in (("Upstream oxide only", {"oxide_thickness_dn": 0.0}),
                    ("Oxide on both faces", {"oxide_thickness_dn": C["L_oxide"]})):
        for mode in ("finite", "instant"):
            p = {**v, "downstream_recombination": mode}
            J0 = _two_sided({**p, "P_downstream": 0.0}, model=2)["flux"]
            curves[f"{wall}, {mode} recombination"] = np.array(
                [_two_sided({**p, "P_downstream": x * P_up}, model=2)["flux"] for x in ratio]) / J0
    return downstream_pressure_panels("Model 2 (L3L6, surface kinetics)", ratio, curves, P_up)


# --------------------------------------------------------------------------------------------------
# sensitivity.py: synthetic regime clusters and given-data results of the right shape
# --------------------------------------------------------------------------------------------------

def _sa_params():
    from calculations.config.model_config import SUGGESTED_RANGES_LEVEL3
    return {p: r for p, r in SUGGESTED_RANGES_LEVEL3.items() if p != "temperature"}


def _clusters(regimes, metrics, n=200, seed=0):
    """{regime: DataFrame}: the L3 parameters drawn log-uniform (linear where a range is not
    positive or spans less than a decade) in the study's SA ranges, the temperature pinned at the
    operating point, and each metric drawn around a different median per regime."""
    rng = np.random.default_rng(seed)
    sim, _ = _setup()
    out = {}
    for k, reg in enumerate(regimes):
        cols = {}
        for p, (lo, hi) in _sa_params().items():
            log = lo > 0 and hi / lo >= 10
            u = rng.uniform(size=n)
            cols[p] = 10 ** (np.log10(lo) + u * np.log10(hi / lo)) if log else lo + u * (hi - lo)
        df = pd.DataFrame(cols)
        df["temperature"] = float(sim["T_operating"])
        for m in metrics:
            df[m] = (rng.uniform(0.05, 0.95, n) if m == "theta" else
                     10 ** rng.normal({"flux": -8, "permeability": -11, "PRF": 2}[m] + k, 0.5, n))
        out[reg] = df
    return out


def _givendata(regimes, metrics, seed=1):
    """{regime: {metric: entry}} as givendata_sensitivity_by_regime returns it, synthetic values."""
    rng = np.random.default_rng(seed)
    names = list(_sa_params())
    out = {}
    for reg in regimes:
        out[reg] = {}
        for m in metrics:
            delta = rng.uniform(0.01, 0.5, len(names))
            out[reg][m] = {"n": 1500, "log": m != "theta", "logit": m == "theta", "floor": 0.06, "floor_pawn": 0.05,
                           "delta": {"delta": delta, "delta_conf": 0.1 * delta, "S1": delta / 2, "names": names},
                           "pawn": {"median": rng.uniform(0.02, 0.4, len(names)), "names": names}}
    return out


def build_plot_regime_exploration():
    """Box plots per regime: synthetic L3 clusters (flux, permeability, PRF: log axes) and the
    coverage of synthetic L3L6 clusters (theta: the linear 0-1 axis)."""
    from calculations.sensitivity import (REGIME_LABELS, REGIME_LABELS_L3, REGIME_SA_METRICS,
                                          REGIME_SA_METRICS_L3, plot_regime_exploration)
    return (plot_regime_exploration(_clusters(REGIME_LABELS_L3, REGIME_SA_METRICS_L3),
                                    output_metrics=tuple(REGIME_SA_METRICS_L3), show=False)
            + plot_regime_exploration(_clusters(REGIME_LABELS, REGIME_SA_METRICS),
                                      output_metrics=("theta",), show=False))


def build_plot_givendata_results():
    """Delta and PAWN bars of the oxide-limited L3 cluster, top 5 of the study's SA parameters
    (synthetic results; the notebook draws one such pair per regime)."""
    from calculations.sensitivity import REGIME_LABELS_L3, REGIME_SA_METRICS_L3, plot_givendata_results
    sim, _ = _setup()
    return plot_givendata_results(_givendata(REGIME_LABELS_L3, REGIME_SA_METRICS_L3), "oxide", "flux",
                                  list(_sa_params()), top_n=5, show=False, temperature=sim["T_operating"])


def build_plot_regime_comparison_heatmap():
    """The delta heatmap across the L3 regimes, top 3 of each (synthetic results)."""
    from calculations.sensitivity import REGIME_LABELS_L3, REGIME_SA_METRICS_L3, plot_regime_comparison_heatmap
    sim, _ = _setup()
    return plot_regime_comparison_heatmap(_givendata(REGIME_LABELS_L3, REGIME_SA_METRICS_L3), "flux",
                                          list(_sa_params()), index="delta", top_union=3, show=False,
                                          temperature=sim["T_operating"])


def build_plot_regime_geometry():
    """The L3 clusters on two log parameters (synthetic clusters)."""
    from calculations.sensitivity import REGIME_LABELS_L3, REGIME_SA_METRICS_L3, plot_regime_geometry
    return plot_regime_geometry(_clusters(REGIME_LABELS_L3, REGIME_SA_METRICS_L3), axes=("P_upstream", "f_pinhole"),
                                log_x=True, log_y=True, drivers_of="defect", show=False)


# --------------------------------------------------------------------------------------------------
# The builders: one per figure function, 'module.function' -> a function returning its panels
# --------------------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------------------
# report_figures: the report's figure types. A real regime grid; the other inputs are those of
# tests/test_report_figures.py (small SA tables, published laws, pressure curves, an experiment).
# --------------------------------------------------------------------------------------------------

def build_regime_map_panels():
    from calculations import report_figures as RF
    sim, _ = _setup()
    T = np.linspace(*sim["T_range"], 8)
    P = np.logspace(*np.log10(sim["P_range"]), 8)
    return RF.regime_map_panels(RF.regime_grid(sim, "L3L6", T, P))


def build_sa_ranking_panels():
    from calculations import report_figures as RF
    from test_report_figures import sa_tables
    return RF.sa_ranking_panels(sa_tables(), temperature=1073.0, top=4)


def build_permeability_panels():
    from calculations import report_figures as RF
    T = np.linspace(573.0, 1273.0, 30)
    laws = [dict(label="A et al., 2000", alloy="316L SS", isotope="H2", Phi0=8e-8, Ep=57.8, T_C=[311, 556]),
            dict(label="B et al., 2016", alloy="316L SS", isotope="D2", Phi0=3.9e-7, Ep=64.3, T_C=[440, 529])]
    return RF.permeability_panels(T, RF.law(6.8e-8, 61.75, T), laws, "316L_Guo_2025",
                                  source_range=(468.0, 823.0))


def build_defect_pressure_panels():
    from calculations import report_figures as RF
    from test_report_figures import pressure_curves
    P, curves, labels, bare = pressure_curves()
    cond = dict(T=873.0, L_oxide=1e-6, L_metal=1e-3, P_down=0.0, metal="316L_Guo_2025", oxide="Cr2O3_sample4")
    return RF.defect_pressure_panels(P, curves, labels, bare, cond, model="L3")


def build_experiment_check_panels():
    from calculations import report_figures as RF
    from test_report_figures import experiment
    T, P, J, _ = experiment()
    return RF.experiment_check_panels(T, P, J, model={"L3": J / 2.0, "L3L6": J / 4.0}, source="Test et al. (2000)")


BUILDERS = {
    "level_figures.single_layer_panels": build_single_layer_panels,
    "level_figures.level2b_panels": build_level2b_panels,
    "level_figures.level3_panels": build_level3_panels,
    "surface_figures.regime_flux_panel": build_regime_flux_panel,
    "surface_figures.resistance_panel": build_resistance_panel,
    "surface_figures.parity_panel": build_parity_panel,
    "surface_figures.two_resistance_panels": build_two_resistance_panels,
    "surface_figures.l2l6_panels": build_l2l6_panels,
    "surface_figures.arrhenius_panel": build_arrhenius_panel,
    "surface_figures.l3l6_panels": build_l3l6_panels,
    "sweep_figures.sweep_panels": build_sweep_panels,
    "two_sided_figures.split_panels": build_split_panels,
    "two_sided_figures.add_downstream_panels": build_add_downstream_panels,
    "two_sided_figures.pinhole_map_panels": build_pinhole_map_panels,
    "two_sided_figures.overlap_panels": build_overlap_panels,
    "two_sided_figures.downstream_pressure_panels": build_downstream_pressure_panels,
    "sensitivity.plot_regime_exploration": build_plot_regime_exploration,
    "sensitivity.plot_givendata_results": build_plot_givendata_results,
    "sensitivity.plot_regime_comparison_heatmap": build_plot_regime_comparison_heatmap,
    "sensitivity.plot_regime_geometry": build_plot_regime_geometry,
    "report_figures.regime_map_panels": build_regime_map_panels,
    "report_figures.sa_ranking_panels": build_sa_ranking_panels,
    "report_figures.permeability_panels": build_permeability_panels,
    "report_figures.defect_pressure_panels": build_defect_pressure_panels,
    "report_figures.experiment_check_panels": build_experiment_check_panels,
}

#: Builders that take 10 s or more: each draws four or more panels, and a labelled panel costs
#: about 2.5 s in the figure code itself (the label search of plotting.axes.place_labels), not in
#: the model. Deselect them with -m "not slow".
SLOW = {
    "level_figures.single_layer_panels", "level_figures.level2b_panels", "level_figures.level3_panels",
    "surface_figures.two_resistance_panels", "surface_figures.l2l6_panels", "surface_figures.l3l6_panels",
    "sweep_figures.sweep_panels",
}


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def test_the_package_under_test_is_this_checkout():
    """An editable install elsewhere must not stand in for the code in this tree."""
    assert ROOT in pathlib.Path(calculations.__file__).resolve().parents


def test_every_drawing_module_is_checked():
    """A new module that draws must join FIGURE_ONLY or NAMED_FIGURES, or its figures go unchecked."""
    modules = sorted(p.stem for p in (ROOT / "calculations").glob("*.py") if p.stem != "__init__")
    drawing = {m for m in modules if _drawing_functions(m)}
    assert drawing, "found no module that draws: the search is broken"
    unchecked = sorted(drawing - set(FIGURE_ONLY) - set(NAMED_FIGURES))
    assert not unchecked, f"modules that draw but are in neither FIGURE_ONLY nor NAMED_FIGURES: {unchecked}"


def test_every_drawing_function_is_named_as_a_figure():
    """In NAMED_FIGURES modules a public function that draws must be found by its name."""
    misnamed = sorted(f"{m}.{n}" for m in NAMED_FIGURES for n in _drawing_functions(m)
                      if not n.startswith("_") and not _is_figure_name(n) and f"{m}.{n}" not in PLOTLY_BUILDERS)
    assert not misnamed, f"public functions that draw but are not named plot_* or *_panel(s): {misnamed}"


def test_helpers_are_real_functions():
    stale = sorted(k for k in HELPERS if k.split(".")[1] not in _public_functions(k.split(".")[0]))
    assert not stale, f"HELPERS lists functions that no longer exist: {stale}"


def test_every_figure_function_has_a_builder():
    found = _discovered()
    missing, stale = sorted(found - set(BUILDERS)), sorted(set(BUILDERS) - found)
    assert not missing, f"figure functions without a builder in this file (add one, or list a helper in HELPERS): {missing}"
    assert not stale, f"builders for functions that no longer exist: {stale}"


@pytest.mark.parametrize("key", [pytest.param(k, marks=pytest.mark.slow) if k in SLOW else k for k in sorted(BUILDERS)])
def test_figure_is_in_the_house_style(key):
    result = BUILDERS[key]()
    panels = [p for p in (result if isinstance(result, (list, tuple)) else [result]) if p is not None]
    assert panels and all(isinstance(p, Panel) for p in panels), f"{key} returned {result!r}, not panels"
    faults = []
    try:
        for p in panels:
            for problem in figure_problems(p.fig, p.ax, p.x, p.y, p.keyed):
                faults.append(f"{key} [{p.name}]: {problem}")
            width = p.fig.get_figwidth()             # check_figure does not measure the width
            if abs(width - FIGSIZE[0]) > 1e-6:
                faults.append(f"{key} [{p.name}]: {width / MM:.1f} mm wide, not {FIGSIZE[0] / MM:.0f} mm")
    finally:
        for p in panels:
            plt.close(p.fig)
    assert not faults, "\n".join(faults)


# --------------------------------------------------------------------------------------------------
# The plotly pages
# --------------------------------------------------------------------------------------------------

def build_parallel_coordinates_samples():
    """Synthetic L3 clusters, coloured by regime and by flux (regime_parallel_coords_L3.ipynb)."""
    from calculations.sensitivity import REGIME_LABELS_L3, REGIME_SA_METRICS_L3, parallel_coordinates_samples
    master = pd.concat([df.assign(regime=r) for r, df in _clusters(REGIME_LABELS_L3, REGIME_SA_METRICS_L3).items()],
                       ignore_index=True)
    dims = ["P_upstream", "f_pinhole", "oxide_thickness", "flux"]
    return [parallel_coordinates_samples(master, dims, color_by="regime", log_dims=dims, title="A"),
            parallel_coordinates_samples(master, dims, color_by="flux", log_dims=dims, title="B")]


def build_parallel_coordinates_sensitivity():
    """A parameter x regime table of delta over its floor (synthetic results)."""
    from calculations.sensitivity import REGIME_LABELS_L3, REGIME_SA_METRICS_L3, parallel_coordinates_sensitivity, \
        summarize_givendata
    tidy = summarize_givendata(_givendata(REGIME_LABELS_L3, REGIME_SA_METRICS_L3), list(_sa_params()))
    mat = (tidy[tidy.metric == "flux"].pivot(index="parameter", columns="regime", values="delta_over_floor")
           .reset_index())
    return [parallel_coordinates_sensitivity(mat, regimes=REGIME_LABELS_L3, title="C")]


PLOTLY_BUILDERS = {
    "sensitivity.parallel_coordinates_samples": build_parallel_coordinates_samples,
    "sensitivity.parallel_coordinates_sensitivity": build_parallel_coordinates_sensitivity,
}


def test_every_plotly_page_has_a_builder():
    found = {f"sensitivity.{n}" for n in _public_functions("sensitivity") if n.startswith("parallel_coordinates_")}
    assert found == set(PLOTLY_BUILDERS)


@pytest.mark.parametrize("key", sorted(PLOTLY_BUILDERS))
def test_plotly_page_uses_the_house_template(key):
    from calculations.plotting import style
    house = style.plotly_template().layout.to_plotly_json()
    faults = []
    for k, fig in enumerate(PLOTLY_BUILDERS[key]()):
        where = f"{key} [figure {k}]"
        if fig.layout.template.layout.to_plotly_json() != house:
            faults.append(f"{where}: the layout template is not style.plotly_template()")
        # The page's own fonts override the template's: each may be left unset, or set to the house values.
        for font, what in ((fig.layout.font, "page font"), (fig.layout.title.font, "title font")):
            if font.family not in (None, style.PLOTLY_FONT):
                faults.append(f"{where}: {what} family is {font.family!r}")
            if font.size is not None and font.size < style.MIN_TEXT_PT:
                faults.append(f"{where}: {what} is {font.size} px, below {style.MIN_TEXT_PT}")
            if font.color not in (None, style.COLOURS["black"]):
                faults.append(f"{where}: {what} is {font.color}, not black")
        for font, what in [(fig.layout.template.layout.font, "layout font")] + [
                (getattr(t, attr), f"trace {attr}") for t in fig.data for attr in ("labelfont", "tickfont", "rangefont")
        ] + [(f, "colour bar font") for t in fig.data for f in (t.line.colorbar.tickfont, t.line.colorbar.title.font)]:
            if font.family != style.PLOTLY_FONT:
                faults.append(f"{where}: {what} family is {font.family!r}")
            if font.size is None or font.size < style.MIN_TEXT_PT:
                faults.append(f"{where}: {what} is {font.size} px, below {style.MIN_TEXT_PT}")
            if font.color not in (None, style.COLOURS["black"]):
                faults.append(f"{where}: {what} is {font.color}, not black")
    assert not faults, "\n".join(faults)
