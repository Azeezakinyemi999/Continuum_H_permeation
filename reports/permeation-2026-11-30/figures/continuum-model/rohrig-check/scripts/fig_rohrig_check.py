"""The continuum model against the Incoloy 800 permeation data of Röhrig et al. (1975), Fig. 1 (digitised by
digitise_rohrig1975.py): hydrogen flux through a 3.3 mm tube wall at 600-950 C and 0.5-500 mbar H2.

1. The data alone: one power law J = A P^n per isotherm (n and its standard error), and three global fits over
   all points: Sieverts' law with an Arrhenius permeability; one power law with an Arrhenius pre-factor; and the
   Type 1 defective-oxide model with pinholes (Level 3; its closed form below is checked against the code's
   calculate_parallel_path_flux):
       J = (1 - f) J_intact + f beta sqrt(P),  alpha (P - P_i) = beta sqrt(P_i),  J_intact = beta sqrt(P_i),
   beta = Phi_m(T)/L_m and alpha = D_ox K_ox / L_ox Arrhenius, f constant (five parameters).
2. The model as configured for Incoloy 802 (incoloy802_cr2o3/study_config.py: 1 um Cr2O3 with 2 % defects),
   Type 1 and Type 2, with the metal 3.3 mm thick, at the measured temperatures and pressures; and the same with
   the metal permeability of Incoloy 800 from Masui et al. 1979 (read from permeability-check/scripts/
   literature_extra.json). Its exponent n is fitted exactly as for the data, at the measured pressures.
Writes <outdir>/rohrig_flux[_masui].pdf/.png/_caption.tex, <outdir>/rohrig_exponent[_masui].pdf/.png/_caption.tex
and <outdir>/rohrig_table.tex; prints every number the report quotes.

Usage: PERMEATION_STUDY=<incoloy802_cr2o3/study_config.py> python fig_rohrig_check.py <repo> <digitised.csv> <outdir>
"""
import csv
import json
import os
import sys

import numpy as np

repo, data_csv, outdir = sys.argv[1:4]
sys.path.insert(0, repo)
import matplotlib
matplotlib.use("Agg")
import matplotlib.ticker
from matplotlib.lines import Line2D
from scipy.optimize import least_squares
from calculations.research_style import save, check_figure, CURVE_PT, ANNOT_PT
from calculations import house_style as hs
from calculations import level_figures as LF
from calculations.config.model_config import (METALS, OXIDE_DEFECTS, build_simulation_config,
                                              get_surface_kinetics_from_config)
from calculations.oxide_permeation import get_oxide_properties_at_T, get_metal_properties_at_T
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
from calculations.surface_kinetics import get_all_properties, calculate_mixed_defect_flux_L6
from calculations.wall_labels import label_model2

R = 8.314
L_M = 3.3e-3                                   # wall of the Röhrig tubes, m
T_REF = 1073.15                                # reference temperature of the global fits (800 C)
MARK = {950: ("D", True), 900: ("o", False), 850: ("^", False), 800: ("o", True), 750: ("s", False),
        700: ("x", True), 600: ("v", True)}    # Röhrig's own symbols: marker, filled
SHOW = [950, 800, 600]                         # isotherms drawn in the flux figure

rows = list(csv.DictReader(open(data_csv)))
T_C = np.array([float(r["T_C"]) for r in rows]); TK = T_C + 273.15
P = np.array([float(r["P_Pa"]) for r in rows]); J = np.array([float(r["J_mol_m2_s"]) for r in rows])
TEMPS = sorted(set(T_C.astype(int)), reverse=True)


def powerlaw(x, y):
    """n and its standard error of log10 y = c + n log10 x."""
    c, V = np.polyfit(np.log10(x), np.log10(y), 1, cov=True)
    return float(c[0]), float(np.sqrt(V[0, 0]))


def fit(res, x0, lo, hi, starts=None):
    best = None
    for s0 in (starts or [x0]):
        s = least_squares(res, s0, bounds=(lo, hi))
        if best is None or s.cost < best.cost:
            best = s
    dof = best.fun.size - best.x.size
    cov = np.linalg.inv(best.jac.T @ best.jac) * (2 * best.cost / dof)
    return best.x, np.sqrt(np.diag(cov)), float(np.sqrt(np.mean(best.fun ** 2)))


def arr(T):
    return -1e3 / R * (1 / T - 1 / T_REF)


# ---------------------------------------------------------------- 1. the data alone
n_meas = {T: powerlaw(P[T_C == T], J[T_C == T]) for T in TEMPS}
lj = np.log10(J)
q_s, e_s, rms_s = fit(lambda q: q[0] + q[1] * arr(TK) / np.log(10) + 0.5 * np.log10(P) - np.log10(L_M) - lj,
                      [-9.6, 75], [-13, 0], [-6, 300])
q_p, e_p, rms_p = fit(lambda q: q[0] + q[1] * arr(TK) / np.log(10) + q[2] * np.log10(P) - lj,
                      [-9.0, 75, 0.5], [-15, 0, 0.2], [-3, 300, 1.2])


def type1(P, alpha, beta, f):
    """Type 1, defective oxide with pinholes (Level 3), downstream pressure 0."""
    sq = (-beta + np.sqrt(beta ** 2 + 4 * alpha ** 2 * P)) / (2 * alpha)
    return (1 - f) * beta * sq + f * beta * np.sqrt(P)


ox_t = dict(D_ox=1e-14, K_ox=2e-2, thickness=1e-6); me_t = dict(D_metal=2e-9, K_s_metal=5e-2, thickness=L_M)
for p_, f_ in ((10.0, 0.01), (1e4, 0.2)):        # the closed form is the code's Level 3 pinhole model
    code = calculate_parallel_path_flux(p_, 0.0, ox_t, me_t, {"area_fraction": f_, "type": "pinhole"})["flux_total"]
    mine = type1(p_, ox_t["D_ox"] * ox_t["K_ox"] / ox_t["thickness"], me_t["D_metal"] * me_t["K_s_metal"] / L_M, f_)
    assert abs(mine / code - 1) < 1e-6, (mine, code)


def res_do(q):
    beta = 10 ** q[0] * np.exp(q[1] * arr(TK)) / L_M
    alpha = 10 ** q[2] * np.exp(q[3] * arr(TK))
    return np.log10(type1(P, alpha, beta, 10 ** q[4])) - lj


q_d, e_d, rms_d = fit(res_do, None, [-13, 20, -15, 0, -4], [-6, 200, -3, 400, 0],
                      starts=[[-9.6, 75, -9.0, E0, -0.5] for E0 in (1, 50, 100, 200, 300)])
print(f"data: {len(J)} points, {len(TEMPS)} isotherms, {P.min():.3g}-{P.max():.3g} Pa")
for T in TEMPS:
    print(f"   {T} C: n = {n_meas[T][0]:.3f} +- {n_meas[T][1]:.3f}")
print(f"global Sieverts: Phi(800 C) = {10 ** q_s[0]:.3g} (+-{100 * e_s[0] * np.log(10):.1f}%), E = {q_s[1]:.1f} +- {e_s[1]:.1f}, "
      f"rms {rms_s:.3f} decades")
print(f"global power law: n = {q_p[2]:.3f} +- {e_p[2]:.3f}, E = {q_p[1]:.1f} +- {e_p[1]:.1f}, rms {rms_p:.3f}")
print(f"global Type 1 defective oxide: Phi_m(800 C) = {10 ** q_d[0]:.3g} (+-{100 * e_d[0] * np.log(10):.0f}%), "
      f"E_m = {q_d[1]:.1f} +- {e_d[1]:.1f}; alpha(800 C) = {10 ** q_d[2]:.3g}, E_ox = {q_d[3]:.1f} +- {e_d[3]:.1f} "
      f"(lower bound 0); f = {10 ** q_d[4]:.3f}; rms {rms_d:.3f}")

# ---------------------------------------------------------------- 2. the model: as configured, and with Incoloy 800
SIM = build_simulation_config()
metal, oxide, L_OX = SIM["metal_name"], SIM["oxide_name"], SIM["L_oxide"]
# Incoloy 800 permeability of Masui et al. 1979 (as tabulated in JAERI-Tech 2002-090, Table 2.1), read from the
# provenance file of the permeability check. Both model types depend on D and K_s only through D K_s, so the
# metal's D is scaled to give this permeability; oxide, defects and surface kinetics stay as configured.
EXTRA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "permeability-check", "scripts", "literature_extra.json")
masui = [e for e in json.load(open(EXTRA))["Incoloy 800"] if e["label"].startswith("Masui")][0]
PHI_MASUI = lambda Tk: masui["Phi0"] * np.exp(-masui["Ep"] * 1e3 / (R * Tk))
CASES = {"802": None, "masui": PHI_MASUI}


def model_at(T, Ps, phi=None, labels=False):
    Tk = T + 273.15
    o = get_oxide_properties_at_T(oxide, Tk); o["thickness"] = L_OX
    mm = get_metal_properties_at_T(metal, Tk); mm["thickness"] = L_M
    pr = get_all_properties(oxide, metal, Tk); sk = get_surface_kinetics_from_config(metal, Tk, METALS)
    if phi is not None:
        mm["D_metal"] = phi(Tk) / mm["K_s_metal"]; pr["D_m"] = phi(Tk) / pr["K_s_m"]
    r1 = [calculate_parallel_path_flux(p_, 0.0, o, mm, OXIDE_DEFECTS) for p_ in Ps]
    r2 = [calculate_mixed_defect_flux_L6(p_, 0.0, L_M, pr["k_diss"], pr["K_eq"], pr["D_ox"], pr["K_ox"], L_OX,
                                         pr["D_m"], pr["K_s_m"], SIM["defect_config"],
                                         k_diss_metal=sk["k_diss"], K_eq_metal=sk["K_eq"]) for p_ in Ps]
    j1 = np.array([r["flux_total"] for r in r1]); j2 = np.array([r["J_total"] for r in r2])
    assert np.all(np.isfinite(j1)) and np.all(np.isfinite(j2)), T
    if labels:
        return j1, j2, [label_model2("L3L6", r, SIM["defect_config"]) for r in r2]
    return j1, j2


tables = {}
for case, phi in CASES.items():
    table, labs = [], []
    for T in TEMPS:
        m = T_C == T
        j1, j2, l2 = model_at(T, P[m], phi, labels=True)
        labs += l2
        table.append(dict(T=T, npts=int(m.sum()), Plo=P[m].min(), Phi=P[m].max(), n=n_meas[T][0], se=n_meas[T][1],
                          n1=powerlaw(P[m], j1)[0], n2=powerlaw(P[m], j2)[0],
                          r1=float(np.exp(np.mean(np.log(J[m] / j1)))), r2=float(np.exp(np.mean(np.log(J[m] / j2))))))
        t = table[-1]
        print(f"   [{case}] {T} C: n measured {t['n']:.3f}, Type 1 {t['n1']:.3f}, Type 2 {t['n2']:.3f}; "
              f"measured/Type 1 {t['r1']:.2f}, measured/Type 2 {t['r2']:.2f}")
    print(f"   [{case}] Type 2 labels at the {len(labs)} measured points:", {k: labs.count(k) for k in sorted(set(labs))})
    order = [T for T in TEMPS for _ in range(int((T_C == T).sum()))]
    print(f"   [{case}] Type 2 points not 'intact/metal diffusion', by temperature:",
          {T: sum(1 for l, t in zip(labs, order) if t == T and l != "intact/metal diffusion") for T in TEMPS})
    tables[case] = table
inp = get_metal_properties_at_T(metal, T_REF)
print(f"input Phi_m(800 C) = {inp['D_metal'] * inp['K_s_metal']:.3g}; Masui: {PHI_MASUI(T_REF):.3g}; Röhrig Table 1: "
      f"{7.44e-2 / (22414 * 316.228) * 100 * np.exp(-17.7 * 4.184e3 / (R * T_REF)):.3g} (74.1 kJ/mol)")

# ---------------------------------------------------------------- figures
green = hs.level_style("L3")["color"]
DASH = (0, (5, 3))
WORDS = {"802": "as configured", "masui": "with Incoloy 800 permeability"}
Pm = {T: np.logspace(np.log10(P[T_C == T].min()), np.log10(P[T_C == T].max()), 40) for T in SHOW}   # measured range
curves = {case: {T: model_at(T, Pm[T], phi) for T in SHOW} for case, phi in CASES.items()}
ys = [J[np.isin(T_C, SHOW)]] + [c for case in curves for T in SHOW for c in curves[case][T]]
FLUX_YLIM = (min(y.min() for y in ys) / 1.6, max(y.max() for y in ys) * 1.6)     # shared by (a) and (c)
SUFFIX = {"802": "", "masui": "_masui"}

for case in CASES:
    # flux: data and the model, three isotherms
    fig, ax = hs.new_figure()
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(P.min() / 12, P.max() * 9); ax.set_ylim(*FLUX_YLIM)
    hs.log_ticks(ax.xaxis, *ax.get_xlim()); hs.log_ticks(ax.yaxis, *FLUX_YLIM)
    ax.set_xlabel(r"H$_2$ pressure $P$ (Pa)"); ax.set_ylabel(LF.FLUX)
    for T in SHOW:
        j1, j2 = curves[case][T]
        ax.plot(Pm[T], j1, color=green, lw=CURVE_PT, zorder=4)
        ax.plot(Pm[T], j2, color=green, lw=CURVE_PT, ls=DASH, zorder=4)
        ax.annotate(f"{T} °C", (Pm[T][0], np.sqrt(j1[0] * j2[0])), xytext=(-10, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=ANNOT_PT, fontweight="bold", color=green)
        m = T_C == T
        mk, filled = MARK[T]
        ax.plot(P[m], J[m], ls="none", marker=mk, ms=11, mew=2.2, mec="black", mfc="black" if filled else "white", zorder=5)
        ax.annotate(f"{T} °C", (P[m].max(), J[m][np.argmax(P[m])]), xytext=(12, 0), textcoords="offset points",
                    va="center", fontsize=ANNOT_PT, fontweight="bold", color="black")
        assert hs.points_outside(ax, P[m], J[m]) == 0
    hs.key_below(fig, [Line2D([], [], ls="none", marker="o", ms=11, mew=2.2, mec="black", mfc="black"),
                       Line2D([], [], color=green, lw=CURVE_PT), Line2D([], [], color=green, lw=CURVE_PT, ls=DASH)],
                 ["Röhrig et al. (1975)", f"Type 1 {WORDS[case]}", f"Type 2 {WORDS[case]}"], ncol=2,
                 colours=["black", green, green])
    for problem in check_figure(fig):
        print(f"flux figure ({case}): check_figure:", problem)
    save(fig, os.path.join(outdir, "rohrig_flux" + SUFFIX[case]))

    # exponent against temperature
    table = tables[case]
    fig, ax = hs.new_figure()
    Tc = np.array([t["T"] for t in table], float)
    ax.errorbar(Tc, [t["n"] for t in table], yerr=[t["se"] for t in table], ls="none", marker="o", ms=12, mew=2.2,
                mec="black", mfc="black", ecolor="black", elinewidth=2.2, capsize=6, zorder=5)
    ax.plot(Tc, [t["n1"] for t in table], color=green, lw=CURVE_PT, marker="o", ms=10, mfc="white", mec=green, mew=2.2, zorder=4)
    ax.plot(Tc, [t["n2"] for t in table], color=green, lw=CURVE_PT, ls=DASH, marker="s", ms=10, mfc="white", mec=green, mew=2.2, zorder=4)
    ax.set_xlabel("Temperature (°C)"); ax.set_ylabel(r"Pressure exponent $n$ ($J \propto P^n$)")
    ax.set_xlim(575, 975)
    allv = [t[k] for tb in tables.values() for t in tb for k in ("n", "n1", "n2")] + [t["n"] + t["se"] for t in table]
    ax.set_ylim(0.45, max(0.65, max(allv) + 0.02))                       # the same for (b) and (d)
    ax.set_yticks(np.arange(0.45, ax.get_ylim()[1] + 1e-9, 0.05))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
    hs.key_below(fig, [Line2D([], [], ls="none", marker="o", ms=12, mec="black", mfc="black"),
                       Line2D([], [], color=green, lw=CURVE_PT, marker="o", ms=10, mfc="white", mec=green, mew=2.2),
                       Line2D([], [], color=green, lw=CURVE_PT, ls=DASH, marker="s", ms=10, mfc="white", mec=green, mew=2.2)],
                 ["Röhrig et al. (1975)", f"Type 1 {WORDS[case]}", f"Type 2 {WORDS[case]}"], ncol=2,
                 colours=["black", green, green])
    for problem in check_figure(fig):
        print(f"exponent figure ({case}): check_figure:", problem)
    save(fig, os.path.join(outdir, "rohrig_exponent" + SUFFIX[case]))

# ---------------------------------------------------------------- table and captions
def rat(v):
    """A flux ratio: one decimal from 1 up, two below."""
    return f"{v:.1f}" if v >= 1 else f"{v:.2f}"


BLOCK = {"802": "Model as configured (Incoloy~802 input)",
         "masui": "Model with the Incoloy~800 permeability of Masui et al.\\ (1979)"}
lines = ["% Written by fig_rohrig_check.py. Do not edit the numbers by hand.",
         "\\begin{tabular}{@{}cccccccc@{}}", "  \\toprule",
         "  & & & \\multicolumn{3}{c}{Pressure exponent $n$} & \\multicolumn{2}{c}{Measured / model flux} \\\\",
         "  \\cmidrule(lr){4-6}\\cmidrule(l){7-8}",
         "  $T$ (\\textdegree C) & Points & $P$ (Pa) & Measured & Type~1 & Type~2 & Type~1 & Type~2 \\\\", "  \\midrule"]
for case in CASES:
    lines.append(f"  \\multicolumn{{8}}{{@{{}}l}}{{\\textit{{{BLOCK[case]}}}}} \\\\")
    for t in tables[case]:
        lines.append(f"  {t['T']} & {t['npts']} & {t['Plo']:.0f}--{t['Phi']:.0f} & {t['n']:.2f} $\\pm$ {t['se']:.2f} & "
                     f"{t['n1']:.2f} & {t['n2']:.2f} & {rat(t['r1'])} & {rat(t['r2'])} \\\\")
    lines.append("  \\addlinespace")
lines[-1] = "  \\bottomrule"
lines.append("\\end{tabular}")
open(os.path.join(outdir, "rohrig_table.tex"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
for case in CASES:
    tb = tables[case]
    for name, text in (("rohrig_flux", f"Measured flux and the model {WORDS[case]} at {', '.join(map(str, SHOW))} C; measured/Type 1 "
                                       f"{min(t['r1'] for t in tb):.2f}-{max(t['r1'] for t in tb):.2f}, measured/Type 2 "
                                       f"{min(t['r2'] for t in tb):.2f}-{max(t['r2'] for t in tb):.2f} over all isotherms."),
                       ("rohrig_exponent", f"n measured {min(t['n'] for t in tb):.2f}-{max(t['n'] for t in tb):.2f}; Type 1 "
                                           f"{min(t['n1'] for t in tb):.3f}-{max(t['n1'] for t in tb):.3f}; Type 2 "
                                           f"{min(t['n2'] for t in tb):.3f}-{max(t['n2'] for t in tb):.3f}.")):
        open(os.path.join(outdir, name + SUFFIX[case] + "_caption.tex"), "w").write(
            "% Written by fig_rohrig_check.py. Do not edit the numbers by hand.\n" + text + "\n")
