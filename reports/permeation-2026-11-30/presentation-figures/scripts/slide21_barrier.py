"""Slide 21 (takeaway: "A perfect oxide could cut the flux thousands of times, but 1% pinholes cap the wall
at about 100-fold").

Permeation reduction factor of the wall, PRF = J(bare metal) / J(oxide with pinholes), against the pinhole area
fraction f, for Incoloy 802 with a 1 um Cr2O3 oxide (incoloy802_cr2o3/study_config.py: metal 1 mm) at 873 K and an
upstream pressure of 1e-7 Pa, the conditions of the report's "7500-fold" statement. Computed with the continuum code:
  Type 1: bare metal calculate_simple_metal_flux; f = 0 calculate_oxide_metal_system; f > 0 calculate_parallel_path_flux
          (pinholes only);
  Type 2: bare metal solve_steady_state_flux_L1L6; f = 0 solve_steady_state_flux_direct; f > 0
          calculate_mixed_defect_flux_L6 (pinholes only, the metal's own surface kinetics in the pinholes).
The grey line is the cap 1/f: pinholes pass at least f times the bare-metal flux, whatever the oxide.
Drawn at slide size (260 x 140 mm). Writes <out>.pdf/.png/_notes.txt.

Usage: PERMEATION_STUDY=<incoloy802_cr2o3/study_config.py> python slide21_barrier.py <repo> <out stem>
"""
import contextlib, io, sys
import numpy as np

repo, out = sys.argv[1:3]
sys.path.insert(0, repo)
with contextlib.redirect_stdout(io.StringIO()):
    from calculations.config.model_config import METALS, build_simulation_config, get_surface_kinetics_from_config
    from calculations.oxide_permeation import get_oxide_properties_at_T, get_metal_properties_at_T
    from calculations.interface_solver import calculate_oxide_metal_system
    from calculations.permeation_calc import calculate_simple_metal_flux
    from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
    from calculations.surface_kinetics import (get_all_properties, solve_steady_state_flux_direct,
                                               solve_steady_state_flux_L1L6, calculate_mixed_defect_flux_L6)
    SIM = build_simulation_config()
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from calculations.research_style import use_research_style, save, check_figure, MM, COLOURS, OUTLINE_PT, CURVE_PT, ANNOT_PT
from calculations import house_style as hs

T, P = 873.0, 1e-7
L_ox, L_m = SIM["L_oxide"], SIM["L_metal"]
with contextlib.redirect_stdout(io.StringIO()):
    ox = get_oxide_properties_at_T(SIM["oxide_name"], T); ox["thickness"] = L_ox
    me = get_metal_properties_at_T(SIM["metal_name"], T); me["thickness"] = L_m
    pr = get_all_properties(SIM["oxide_name"], SIM["metal_name"], T)
    sk = get_surface_kinetics_from_config(SIM["metal_name"], T, METALS)
args2 = (P, 0.0, L_m, pr["k_diss"], pr["K_eq"], pr["D_ox"], pr["K_ox"], L_ox, pr["D_m"], pr["K_s_m"])

bare1 = calculate_simple_metal_flux(me["D_metal"], me["K_s_metal"], L_m, P, 0.0)["flux"]
bare2 = solve_steady_state_flux_L1L6(P, 0.0, L_m, sk["k_diss"], sk["K_eq"], pr["D_m"], pr["K_s_m"])["J_ss"]
J1_0 = calculate_oxide_metal_system(P, 0.0, ox, me)["flux"]
r2 = solve_steady_state_flux_direct(*args2); J2_0 = r2.get("J_ss", r2.get("flux"))
F = np.logspace(-6, np.log10(0.5), 80)
J1 = np.array([calculate_parallel_path_flux(P, 0.0, ox, me, {"area_fraction": f, "type": "pinhole"})["flux_total"] for f in F])
J2 = np.array([calculate_mixed_defect_flux_L6(*args2, {"pinhole": {"area_fraction": f}}, k_diss_metal=sk["k_diss"],
                                              K_eq_metal=sk["K_eq"])["J_total"] for f in F])
PRF1, PRF2 = bare1 / J1, bare2 / J2
PRF1_0, PRF2_0 = bare1 / J1_0, bare2 / J2_0
f1 = 0.01
PRF1_1 = bare1 / calculate_parallel_path_flux(P, 0.0, ox, me, {"area_fraction": f1, "type": "pinhole"})["flux_total"]
PRF2_1 = bare2 / calculate_mixed_defect_flux_L6(*args2, {"pinhole": {"area_fraction": f1}}, k_diss_metal=sk["k_diss"],
                                                K_eq_metal=sk["K_eq"])["J_total"]
assert np.all(np.isfinite(PRF1)) and np.all(np.isfinite(PRF2))

# ---------------------------------------------------------------- figure
use_research_style()
fig, ax = plt.subplots(figsize=(260 * MM, 140 * MM), layout="constrained")
G = hs.level_style("L3")["color"]; GR = hs.GREY
x = 100 * F
ax.plot(x, 1 / F, color=GR, lw=CURVE_PT, ls=(0, (5, 3)), zorder=2)
ax.plot(x, PRF1, color=G, lw=OUTLINE_PT, zorder=4)
ax.plot(x, PRF2, color=G, lw=OUTLINE_PT, ls=(0, (6, 3)), marker="s", ms=10, mfc="white", mew=2.2, markevery=8, zorder=4)
ax.axhline(PRF1_0, color=G, lw=2.4, ls=":", zorder=1)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(x[0], x[-1] * 1.3)
ax.set_ylim(1, 10 ** np.ceil(np.log10(PRF1_0 * 3)))
hs.log_ticks(ax.xaxis, *ax.get_xlim()); hs.log_ticks(ax.yaxis, *ax.get_ylim())
ax.set_xlabel("Pinhole area fraction (%)")
ax.set_ylabel("Reduction of the flux by the wall")
# the 1 % point of Type 1
ax.plot([100 * f1], [PRF1_1], ls="none", marker="o", ms=16, mfc="black", mec="black", zorder=6)
ax.annotate(f"1% pinholes: {PRF1_1:.0f}×", (100 * f1, PRF1_1), xytext=(0.03, 18), textcoords="data",
            fontsize=ANNOT_PT + 2, fontweight="bold", color="black", ha="left", va="center", zorder=7,
            arrowprops=dict(arrowstyle="-|>", color="black", lw=2.0, mutation_scale=18, shrinkA=4, shrinkB=10))
ax.text(0.3, PRF1_0 * 1.35, f"Perfect oxide: {PRF1_0:,.0f}×", fontsize=ANNOT_PT + 2, fontweight="bold",
        color=G, va="bottom", ha="left")
leg = fig.legend([Line2D([], [], color=G, lw=OUTLINE_PT),
                  Line2D([], [], color=G, lw=OUTLINE_PT, ls=(0, (6, 3)), marker="s", ms=10, mfc="white", mew=2.2),
                  Line2D([], [], color=GR, lw=CURVE_PT, ls=(0, (5, 3)))],
                 ["Type 1", "Type 2", "Pinhole cap, 1/f"], loc="outside right center", frameon=False, fontsize=ANNOT_PT + 2)
for t, c in zip(leg.get_texts(), [G, G, "black"]):
    t.set_color(c); t.set_fontweight("bold")
for line in ax.get_lines():
    xd, yd = np.asarray(line.get_xdata(), float), np.asarray(line.get_ydata(), float)
    if xd.size > 2:
        k = (yd >= ax.get_ylim()[0]) & (yd <= ax.get_ylim()[1])       # the 1/f guide may leave the axes; the data may not
        if line.get_color() != GR:
            assert hs.points_outside(ax, xd, yd) == 0
for p in check_figure(fig):
    print("check_figure:", p)
save(fig, out)

notes = [f"Incoloy 802 with {L_ox * 1e6:g} um Cr2O3, metal {L_m * 1e3:g} mm, {T:.0f} K, upstream {P:g} Pa, pinholes the only defect.",
         f"Perfect oxide: Type 1 reduces the flux {PRF1_0:,.0f}-fold, Type 2 {PRF2_0:,.0f}-fold (bare metal of the same type as reference).",
         f"With 1% pinholes: Type 1 {PRF1_1:.0f}-fold, Type 2 {PRF2_1:.0f}-fold. The cap 1/f = {1 / f1:.0f}.",
         f"Half the flux crosses the pinholes once f exceeds about 1/PRF of the intact oxide: {100 / PRF1_0:.3f}% in Type 1."]
open(out + "_notes.txt", "w").write("\n".join(notes) + "\n")
print("\n".join(notes))
