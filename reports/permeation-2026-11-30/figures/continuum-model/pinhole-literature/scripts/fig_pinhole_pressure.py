"""Flux against upstream pressure through a Cr2O3 oxide with pinholes on a perfect metal (Level 3, pinholes
only), for several pinhole area fractions, from the Type 1 or the Type 2 continuum model.

The model counterpart of Strehlow & Savage (1974) Fig. 2 and Zarchy & Axtmann (1979) Fig. 7. The solver
calls are those of incoloy802_cr2o3/Proposal.ipynb cell 6 (Type 1) and of solve_m2() in
incoloy802_cr2o3/effect-of-temperature.ipynb (Type 2), with pinholes as the only oxide defect.
Three regime labels name the step the code itself gives that point (calculations/wall_labels.py) and the
local log-log slope there. Writes <out>.pdf, <out>.png (600 dpi) and <out>_caption.tex; every number
in the caption is computed here.

Usage: PERMEATION_STUDY=<study_config.py> python fig_pinhole_pressure.py <repo> <1|2> <out stem>
"""
import sys

repo, model, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
sys.path.insert(0, repo)

import numpy as np
import matplotlib
matplotlib.use("Agg")
from calculations.research_style import save, check_figure, ANNOT_PT
from calculations import house_style as hs
from calculations import level_figures as LF
from calculations.config.model_config import (CONDITIONS, METALS, MICROSTRUCTURE, build_simulation_config,
                                              get_surface_kinetics_from_config)
from calculations.oxide_permeation import get_oxide_properties_at_T, get_metal_properties_at_T
from calculations.interface_solver import calculate_oxide_metal_system
from calculations.permeation_calc import calculate_simple_metal_flux
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
from calculations.surface_kinetics import (get_all_properties, solve_steady_state_flux_direct,
                                           solve_steady_state_flux_L1L6, calculate_mixed_defect_flux_L6)
from calculations.wall_labels import label_model1, label_model2, parse

SIM = build_simulation_config()
P_down, L_ox, L_m = SIM["P_downstream"], SIM["L_oxide"], SIM["L_metal"]
T = float(CONDITIONS["T_operating"])
FRACTIONS = list(CONDITIONS["defect_fractions_compare"])            # f = 0 is the perfect oxide (L2b)
P = np.logspace(np.log10(CONDITIONS["P_range"][0]), np.log10(CONDITIONS["P_range"][1]), 141)

# ---------------------------------------------------------------- the model
ox = get_oxide_properties_at_T(SIM["oxide_name"], T); ox["thickness"] = L_ox
me = get_metal_properties_at_T(SIM["metal_name"], T); me["thickness"] = L_m
micro = dict(microstructure_params=MICROSTRUCTURE, lattice_density=MICROSTRUCTURE["N_L"], mode="both")
pr = get_all_properties(SIM["oxide_name"], SIM["metal_name"], T)
sm = get_surface_kinetics_from_config(SIM["metal_name"], T, METALS)


def point(f, p):
    """Flux and the code's own regime label at one pressure, for pinhole area fraction f."""
    if model == 1:
        if f == 0:
            r = calculate_oxide_metal_system(p, P_down, ox, me)
            return r["flux"], label_model1("L2b", r, p, P_down, ox, me, {}, T, micro)
        d = {"area_fraction": f, "type": "pinhole"}
        r = calculate_parallel_path_flux(p, P_down, ox, me, d)
        return r["flux_total"], label_model1("L3", r, p, P_down, ox, me, d, T, micro)
    args = (p, P_down, L_m, pr["k_diss"], pr["K_eq"], pr["D_ox"], pr["K_ox"], L_ox, pr["D_m"], pr["K_s_m"])
    if f == 0:
        r = solve_steady_state_flux_direct(*args)
        return r.get("J_ss", r.get("flux")), label_model2("L2bL6", r, {})
    d = {"pinhole": {"area_fraction": f}}
    r = calculate_mixed_defect_flux_L6(*args, d, k_diss_metal=sm["k_diss"], K_eq_metal=sm["K_eq"])
    return r["J_total"], label_model2("L3L6", r, d)


curves, labels = {}, {}
for f in FRACTIONS:
    res = [point(f, float(p)) for p in P]
    curves[f] = np.array([j for j, _ in res], float)
    labels[f] = [lab for _, lab in res]
if model == 1:
    bare = np.array([calculate_simple_metal_flux(me["D_metal"], me["K_s_metal"], L_m, p, P_down)["flux"] for p in P])
else:
    bare = np.array([solve_steady_state_flux_L1L6(p, P_down, L_m, sm["k_diss"], sm["K_eq"], pr["D_m"], pr["K_s_m"])["J_ss"]
                     for p in P])
for name, J in [("bare metal", bare)] + [(f"f={f}", curves[f]) for f in FRACTIONS]:
    assert np.all(np.isfinite(J)) and np.all(J > 0), f"{name}: the solver failed at some pressure"


def slope(J, i):
    return float(np.gradient(np.log10(J), np.log10(P))[i])


def at(p):
    return int(np.argmin(np.abs(np.log10(P) - np.log10(p))))


STEP = {"metal diffusion": "metal diffusion", "oxide diffusion": "oxide diffusion",
        "metal surface": "metal surface", "oxide surface": "oxide surface", "mixed": "mixed"}
PATH = {"pinholes": "Pinholes", "intact": "Intact oxide"}


def words(label):
    path, step, _ = parse(label)
    step = STEP.get(step, step)
    return f"{PATH.get(path, 'Intact oxide')}: {step}" if path else step[0].upper() + step[1:]


# Three regimes, as in Strehlow & Savage (1974) Fig. 2: low pressure on the curve with the most
# pinholes, and the perfect oxide (f = 0) in the middle and at the high end of the pressure range.
f_max = max(FRACTIONS)
REGIMES = [("low", f_max, at(1e-6)), ("middle", 0.0, at(1e-3)), ("high", 0.0, at(1e6))]
regimes = []
for name, f, i in REGIMES:
    regimes.append(dict(name=name, f=f, i=i, P=float(P[i]), J=float(curves[f][i]), n=slope(curves[f], i),
                        label=labels[f][i], text=words(labels[f][i])))

# ---------------------------------------------------------------- the figure
s1, s2b, s3 = hs.level_style("L1"), hs.level_style("L2b"), hs.level_style("L3")
fig, ax = hs.new_figure()
entries, ys, k = [], [], 0
for f in FRACTIONS:
    if f == 0:
        kw = LF._draw(ax, P, curves[f], s2b, z=5)
        entries.append((kw, "No pinholes"))
    else:
        marker, ls = LF.CONDITION_MARKS[(k + 1) % len(LF.CONDITION_MARKS)]
        kw = LF._draw(ax, P, curves[f], {**s3, "marker": marker, "ls": ls}, z=4)
        entries.append((kw, f"f = {100 * f:g} %"))
        k += 1
    ys.append(curves[f])
kb = LF._draw(ax, P, bare, {**s1, "ls": (0, (4, 2))})
entries.append((kb, "No oxide"))
ys.append(bare)
YLIM = (1e-16, 1e-4)                                  # the same on the Type 1 and Type 2 panels
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(P[0] / 10 ** 0.3, P[-1] * 10 ** 0.3)
ax.set_ylim(*YLIM)
hs.log_ticks(ax.xaxis, *ax.get_xlim())
hs.log_ticks(ax.yaxis, *YLIM)
ax.set_xlabel(LF.P_UP)
ax.set_ylabel(LF.FLUX)
for J in ys:
    assert hs.points_outside(ax, P, J) == 0, "a data point falls outside the axes"

# regime labels (black, bold) with arrows to their point: the pinhole branch from the empty upper left
# (its arrow crosses only the bare-metal line), the perfect oxide from the empty lower right
TEXT_AT = {"low": (0.03, 0.84), "middle": (0.47, 0.22), "high": (0.66, 0.45)}
for r in regimes:
    ax.annotate(f"{r['text']}\n$n$ = {r['n']:.2f}", xy=(r["P"], r["J"]), xycoords="data",
                xytext=TEXT_AT[r["name"]], textcoords="axes fraction", ha="left", va="center",
                fontsize=ANNOT_PT, fontweight="bold", color="black", linespacing=1.15, zorder=7,
                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"),
                arrowprops=dict(arrowstyle="-|>", color="black", lw=1.8, mutation_scale=18,
                                shrinkA=2, shrinkB=4))
# curve names in a frameless key below the plot: next to the curves they would crowd the pinhole branch.
# Read row by row: no oxide, then the pinhole fractions from most to fewest, then no pinholes.
order = [entries[-1]] + [e for e in entries[:-1] if e[1] != "No pinholes"][::-1] + [entries[0]]
order = [order[i] for i in (0, 3, 1, 4, 2)]             # the key fills columns first: rows A B C / D E
hs.key_below(fig, [LF._handle(kw) for kw, _ in order], [lab for _, lab in order], ncol=3,
             colours=[kw["color"] for kw, _ in order])

problems = check_figure(fig)
for p_ in problems:
    print("check_figure:", p_)
save(fig, out)

# ---------------------------------------------------------------- the caption
TYPE = {1: "Type~1", 2: "Type~2"}[model]
alloy = LF._alloy(SIM["metal_name"])
lo_slopes = ", ".join(f"{slope(curves[f], 0):.2f} ($f$ = {100 * f:g}~\\%)" for f in FRACTIONS)
def where(r):
    return "the perfect oxide" if r["f"] == 0 else f"the {100 * r['f']:g}~\\% curve"


reg = "; ".join(f"{r['text']} at {hs.tex_num(r['P'], 2)}~Pa on {where(r)}, $n$ = {r['n']:.2f}" for r in regimes)
cap = (f"% Written by fig_pinhole_pressure.py. Do not edit the numbers by hand.\n"
       f"Hydrogen flux $J$ against upstream pressure through a {LF._length(L_ox)} Cr$_2$O$_3$ oxide with pinholes "
       f"on {LF._length(L_m)} of {alloy} at {T:.0f}~K, from the {TYPE} model, for pinhole area fractions "
       f"$f$ = {', '.join(f'{100 * f:g}' for f in FRACTIONS if f)}~\\% and the perfect oxide ($f$ = 0), with the bare "
       f"metal for reference. Pinholes are the only oxide defect; downstream pressure {P_down:g}~Pa. "
       f"Labels name the limiting step the code gives that point and the local slope $n$ = d$\\log J$/d$\\log P$: "
       f"{reg}. At the lowest pressure the slopes are {lo_slopes}.")
open(out + "_caption.tex", "w").write(cap + "\n")
print(cap)
print(f"bare metal slope at lowest P: {slope(bare, 0):.2f}; at highest P: {slope(bare, -1):.2f}")
for f in FRACTIONS:
    first = [i for i, l in enumerate(labels[f]) if (parse(l)[0] == 'pinholes')]
    print(f"f={f}: pinholes carry most of the flux up to P = "
          f"{P[max(first)]:.3g} Pa" if first else f"f={f}: pinholes never carry most of the flux")
