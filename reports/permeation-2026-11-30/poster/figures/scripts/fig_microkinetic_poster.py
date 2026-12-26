"""Poster 4 (microkinetic model): the figures the poster needs that the report does not have.
Case 9 (H2 with O2) is left out of every figure: with the gas-phase reactions switched off it is a
hypothetical case (decided 2026-11-29).

    M6_kd-eff_vs_T     effective adsorption coefficient k_d,eff against 1000/T, every case but Case 9:
                       the computed points and a straight Arrhenius fit for every case
    M7_Ea-app_bars     apparent activation energy of H2 dissociation, every case but Case 9: the slopes
                       of those straight fits as plain bars (no straight/curved distinction), with the
                       clean-surface value as a dashed line
                       (user, 2026-11-29: straight fits only, no "curved" category on the poster)
    M8_slowdown_bars   slowdown of the steady-state H2 dissociation at 600, 900 and 1200 K against Case 1
                       (pure H2) at the same total pressure, on a log scale; one solid bar per case
                       (user, 2026-11-29: relative to Case 1, no blocking/dilution split)

Reads the run's tables through paper_figures/paper_style.py and changes nothing in that repository.
Writes PDF, 600 dpi PNG and a caption .tex per figure into poster/figures/microkinetic/.
Every figure is drawn to the paper standard (180 mm wide) and placed on the poster at 1.8x.

    python poster/figures/scripts/fig_microkinetic_poster.py <Hydrogen-Surface-kinetics folder> [run folder]
"""
import argparse
import pathlib
import sys

if len(sys.argv) not in (2, 3) or sys.argv[1].startswith("-"):
    sys.exit(__doc__)
REPO = pathlib.Path(sys.argv[1]).resolve()               # the Hydrogen-Surface-kinetics folder
sys.path.insert(0, str(REPO / "paper_figures"))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

import fig_arrhenius as fa  # noqa: E402
import paper_style as ps  # noqa: E402
from research_style import MM, use_research_style  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "microkinetic"
SCRIPT = "poster/figures/scripts/fig_microkinetic_poster.py"
LEFT_OUT = ("Case 9",)
TEMPS = (600.0, 900.0, 1200.0)
SINGLE_GAS = {"Case 5": r"CH$_4$", "Case 6": "CO", "Case 7": r"CO$_2$", "Case 8": r"H$_2$O", "Case 10": r"N$_2$"}


def label(case):
    """'Case 6 (CO)' for a single impurity, 'Case 2' for a mixture."""
    return f"{case} ({SINGLE_GAS[case]})" if case in SINGLE_GAS else ps.case_label(case)


def bold_num(v):
    """A bold value for a label: '30', or 3.9x10^9 in bold mathtext (fontweight does not reach mathtext)."""
    if v < 1000:
        return f"{v:.0f}" if v >= 10 else f"{v:.1f}"
    k = int(np.floor(np.log10(v)))
    return rf"$\mathbf{{{v / 10 ** k:.1f}\times10^{{{k}}}}}$"


def fig_kdeff(run):
    """k_d,eff per case against 1000/T: the computed steady states as points, and a straight Arrhenius fit
    over the whole range for every case, curved plots included (user, 2026-11-29: straight fits only)."""
    sweep = run.temperature_sweep[run.temperature_sweep.converged.astype(bool)]
    obs = run.arrhenius_fits[(run.arrhenius_fits.level == "observed") & (run.arrhenius_fits.quantity == fa.Q_KDEFF)]
    obs = obs.set_index("case")
    cases = [c for c in run.cases if c in obs.index]
    fig, ax = plt.subplots(figsize=(180 * MM, 128 * MM))
    xs, ys, fit_y = [], [], []
    for case in cases:
        d = sweep[sweep.case == case].sort_values("T_K")
        kw = ps.line_kw(case)
        fx, fy = fa.fit_curve(obs.loc[case])
        ax.plot(fx, fy, color=kw["color"], ls=kw["ls"], lw=kw["lw"], zorder=kw["zorder"])
        ax.plot(1000.0 / d.T_K, d.kd_eff_mol_m2_s_Pa, ls="none", marker=kw["marker"], ms=9, mfc=kw["color"],
                mec=kw["color"], zorder=kw["zorder"] + 1)
        xs.append(1000.0 / d.T_K.to_numpy())
        ys.append(d.kd_eff_mol_m2_s_Pa.to_numpy())
        fit_y.append(fy)
    x, y = np.concatenate(xs), np.concatenate(ys)
    ps.inverse_temperature_axis(ax, sweep.T_K)
    ps.set_log_y(ax, np.concatenate([y[np.isfinite(y)]] + fit_y))     # room for the fits as well as the points
    ax.set_ylabel(r"$k_{d,\mathrm{eff}}$ (mol m$^{-2}$ s$^{-1}$ Pa$^{-1}$)")
    ps.case_key(fig, cases)
    name = "M6_kd-eff_vs_T"
    p = run.settings["reference_pressure"] / 1e5
    fits = ps.tex_join([f"{ps.tex_case(c)} {ps.kj(obs.loc[c].Ea_kJ_per_mol)}" for c in cases])
    text = (r"Effective H$_2$ adsorption coefficient $k_{d,\mathrm{eff}} = J_\mathrm{diss}/p_{\mathrm{H_2}}$ on Ni(111) "
            rf"against inverse temperature for each case ({sweep.T_K.min():.0f} to {sweep.T_K.max():.0f}~K, each at "
            rf"{p:g}~bar total). Points: the steady states; lines: straight Arrhenius fits over the whole range, "
            rf"$E_a$ = {fits}~kJ~mol$^{{-1}}$. Case~9 is left out.")
    problems = ps.finish(fig, ax, OUT, name, ps.caption_tex(name, SCRIPT, text), np.concatenate([x, x]),
                         np.concatenate([y, y]))
    plt.close(fig)
    return name, problems


def fig_ea_bars(run):
    """Apparent activation energy of the forward dissociation rate per case, as plain bars."""
    f = run.arrhenius_fits
    obs = f[(f.level == "observed") & (f.quantity == fa.Q_FWD)].set_index("case")
    cases = [c for c in run.cases if c in obs.index]
    vals = np.array([obs.loc[c].Ea_kJ_per_mol for c in cases])
    e_int = fa.intrinsic(f).loc[fa.Q_KDISS].Ea_kJ_per_mol
    fig, ax = plt.subplots(figsize=(180 * MM, 128 * MM))
    xs = np.arange(len(cases))
    for i, c in enumerate(cases):
        ps.bar(ax, xs[i], vals[i], 0.72, ps.CASE_STYLE[c]["color"])
        ax.annotate(f"{vals[i]:.0f}", (xs[i], vals[i]), xytext=(0, 4), textcoords="offset points", ha="center",
                    va="bottom", fontsize=ps.ANNOT_PT, fontweight="bold", zorder=6)
    ps.reference_line(ax, e_int)
    top = max(vals.max(), e_int) * 1.16
    ax.set_ylim(min(0.0, e_int) - 0.06 * top, top)
    ax.set_xlim(-0.6, len(cases) - 0.4)
    ax.set_xticks(xs, [ps.case_label(c) for c in cases], rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", which="both", bottom=False, top=False)
    ax.set_ylabel(r"$E_a$ (kJ mol$^{-1}$)")
    ps.key_below(fig, [Line2D([], [], **ps.REF_LINE)], ["Intrinsic dissociation, clean surface"], ncol=1)
    name = "M7_Ea-app_bars"
    T0, T1 = obs.T_min_K.min(), obs.T_max_K.max()
    lo, hi = cases[int(np.argmin(vals))], cases[int(np.argmax(vals))]
    curved = [c for c in cases if bool(obs.loc[c].curved)]
    text = (r"Apparent activation energy of the forward H$_2$ dissociation rate on Ni(111) for each case, over "
            rf"{T0:.0f} to {T1:.0f}~K: from {vals.min():.0f}~kJ~mol$^{{-1}}$ ({ps.tex_case(lo)}) to {vals.max():.0f}~kJ~mol$^{{-1}}$ "
            rf"({ps.tex_case(hi)}). For {ps.tex_join([ps.tex_case(c) for c in curved])} the Arrhenius plot is curved, so "
            r"the value is the average slope over the range. Case~9 is left out.")
    problems = ps.finish(fig, ax, OUT, name, ps.caption_tex(name, SCRIPT, text))
    plt.close(fig)
    return name, problems


def fig_slowdown(run):
    d = run.steady_state_results
    d = d[d.T_K.isin(TEMPS)].set_index(["case", "T_K"])
    cases = [c for c in run.cases if c != run.ref and c not in LEFT_OUT]
    cases.sort(key=lambda c: 1.0 / d.loc[(c, TEMPS[0]), "overall_factor"])     # weakest to strongest at 600 K
    # slowdown against Case 1 (pure H2) at the same total pressure: J_diss(Case 1) / J_diss(case)
    total = {(c, T): 1.0 / d.loc[(c, T), "overall_factor"] for c in cases for T in TEMPS}
    for (c, T), v in total.items():                   # the same ratio straight from the dissociation fluxes
        ref = d.loc[(run.ref, T), "J_diss_mol_m2_s"]
        assert np.isclose(v, ref / d.loc[(c, T), "J_diss_mol_m2_s"], rtol=1e-6), (c, T)

    fig, ax = plt.subplots(figsize=(180 * MM, 128 * MM))
    w = 0.84 / len(cases)
    xs, ys = [], []
    for g, T in enumerate(TEMPS):
        for i, c in enumerate(cases):
            x = g + (i - (len(cases) - 1) / 2) * w
            t = total[(c, T)]
            ps.bar(ax, x, t - 1.0, w * 0.92, ps.CASE_STYLE[c]["color"], bottom=1.0, lw=1.2)
            xs.append(x)
            ys.append(t)
    ax.set_yscale("log")
    top = 10 ** np.ceil(np.log10(max(ys)) + 0.6)
    ax.set_ylim(1.0, top)
    ps.log_ticks(ax.yaxis, 1.0, top)
    ax.set_xlim(-0.5, len(TEMPS) - 0.38)      # room for the value label over the last bar
    ax.set_xticks(range(len(TEMPS)), [f"{T:.0f} K" for T in TEMPS])
    ax.tick_params(axis="x", which="both", bottom=False, top=False)
    ax.set_ylabel(r"Slowdown of H$_2$ dissociation")
    # the strongest poison's value over each group; the non-poisons named at the base of each group
    strongest = cases[-1]
    for g, T in enumerate(TEMPS):
        v = total[(strongest, T)]
        ax.annotate(bold_num(v), (g + (len(cases) - 1) / 2 * w, v),
                    xytext=(0, 5), textcoords="offset points", ha="center", va="bottom",
                    fontsize=ps.ANNOT_PT, fontweight="bold", zorder=6)
    # the cases that barely slow it: named in the free space at the top right, above the low groups
    weak = [c for c in cases if max(total[(c, T)] for T in TEMPS) < 1.5]
    if weak:
        hi = max(total[(c, T)] for c in weak for T in TEMPS)
        ps.text_label(ax, 0.97, 0.95, f"{ps.tex_join([label(c) for c in weak])}:\nat most {hi:.2f} at any temperature",
                      ha="right", va="top", coords="axes")
    handles = [Patch(facecolor=ps.CASE_STYLE[c]["color"], **ps.BAR_EDGE) for c in cases]
    ps.key_below(fig, handles, [label(c) for c in cases], ncol=3)

    name = "M8_slowdown_bars"
    p = run.settings["reference_pressure"] / 1e5
    text = (r"Slowdown of the steady-state H$_2$ dissociation rate on Ni(111) in each case against Case~1, pure "
            rf"H$_2$, at the same total pressure ({p:g}~bar), at {', '.join(f'{T:.0f}' for T in TEMPS[:-1])} and "
            rf"{TEMPS[-1]:.0f}~K, on a logarithmic scale. The strongest poison, {ps.tex_case(strongest)}, slows "
            rf"dissociation {ps.tex_num(total[(strongest, 600.0)], 2)} times at 600~K and "
            rf"{ps.tex_num(total[(strongest, 1200.0)], 2)} times at 1200~K. Case~9 (H$_2$ with O$_2$) is left out: with "
            r"the gas-phase reactions switched off it is hypothetical.")
    problems = ps.finish(fig, ax, OUT, name, ps.caption_tex(name, SCRIPT, text), np.array(xs), np.array(ys))
    plt.close(fig)
    return name, problems


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("repo", help="the Hydrogen-Surface-kinetics folder, with paper_figures/ and runs/")
    ap.add_argument("run", nargs="?", default=str(REPO / "runs" / "Ni_library_1"))
    run = ps.load_run(pathlib.Path(ap.parse_args().run))
    run.cases = [c for c in run.cases if c not in LEFT_OUT]       # Case 9 out of every figure
    run.paper = OUT                                               # write here, not into the repository
    use_research_style()
    made = [fig_kdeff(run), fig_ea_bars(run), fig_slowdown(run)]
    ps.report(SCRIPT, len(made), made)


if __name__ == "__main__":
    main()
