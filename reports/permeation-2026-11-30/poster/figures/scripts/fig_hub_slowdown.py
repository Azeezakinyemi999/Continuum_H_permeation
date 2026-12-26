"""Poster 5 (continuum hub), figure H9: CO slows H2 splitting on nickel; CH4 and H2O do not.

Slowdown of the steady-state H2 dissociation rate on Ni(111) against temperature (600-1200 K, the run's
13 temperatures) for three single impurities, each against pure H2 at the same total pressure (50 bar):
    Case 6  20% CO        Case 5  20% CH4        Case 8  36.4% H2O
slowdown = J_diss(H2 only) / J_diss(case). The values at 600, 900 and 1200 K are checked against the
steady-state table that the report's Table "mk-slowdown" and Poster 4's M8 bars use.
Lines and markers keep each case's style from paper_figures/paper_style.py (CASE_STYLE), as on Poster 4;
labels sit next to the lines (no key).

Reads the run's tables through paper_figures/paper_style.py and changes nothing in that repository.
Writes poster/figures/hub/H9_slowdown_CO_CH4_H2O.pdf, .png (600 dpi) and _caption.tex (180 mm wide).

    python poster/figures/scripts/fig_hub_slowdown.py <Hydrogen-Surface-kinetics folder> [run folder]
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

import paper_style as ps  # noqa: E402
from research_style import MM, use_research_style  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "hub"
SCRIPT = "poster/figures/scripts/fig_hub_slowdown.py"
NAME = "H9_slowdown_CO_CH4_H2O"
CASES = {"Case 6": "20% CO", "Case 5": r"20% CH$_4$", "Case 8": r"36.4% H$_2$O"}
CHECK_T = (600.0, 900.0, 1200.0)


def bold_num(v):
    """A bold value: '30', or 3.9x10^9 in bold mathtext (fontweight does not reach mathtext)."""
    if v < 1000:
        return f"{v:.0f}" if v >= 10 else f"{v:.2f}"
    k = int(np.floor(np.log10(v)))
    return rf"$\mathbf{{{v / 10 ** k:.1f}\times10^{{{k}}}}}$"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("repo", help="the Hydrogen-Surface-kinetics folder, with paper_figures/ and runs/")
    ap.add_argument("run", nargs="?", default=str(REPO / "runs" / "Ni_library_1"))
    run = ps.load_run(pathlib.Path(ap.parse_args().run))
    use_research_style()

    s = run.temperature_sweep
    s = s[s.converged.astype(bool)]
    assert s.groupby(["basis", "series"]).ngroups == 1, "expected one temperature series"
    ref = s[s.case == run.ref].set_index("T_K").J_diss_mol_m2_s
    slow = {}
    for c in CASES:
        d = s[s.case == c].set_index("T_K").J_diss_mol_m2_s.sort_index()
        slow[c] = (ref.loc[d.index] / d).rename(c)
    # the same numbers as the steady-state table at 600, 900 and 1200 K (report Table mk-slowdown, M8)
    ss = run.steady_state_results.set_index(["case", "T_K"])
    for c in CASES:
        for T in CHECK_T:
            assert np.isclose(slow[c].loc[T], 1.0 / ss.loc[(c, T), "overall_factor"], rtol=1e-3), (c, T)
    P_total = float(s.P_total_bar.iloc[0])

    fig, ax = plt.subplots(figsize=(180 * MM, 118 * MM))
    xs, ys = [], []
    for c in CASES:
        v = slow[c]
        ax.plot(v.index, v.to_numpy(), **ps.line_kw(c))
        xs += list(v.index)
        ys += list(v.to_numpy())
    ax.set_yscale("log")
    lo, hi = 0.2, 10 ** np.ceil(np.log10(max(ys)) + 0.9)
    ax.set_ylim(lo, hi)
    ps.log_ticks(ax.yaxis, lo, hi)
    ps.temperature_axis(ax, slow["Case 6"].index)
    ax.set_ylabel(r"Slowdown of H$_2$ dissociation")

    co = slow["Case 6"]
    for T, dy, ha in ((600.0, 10, "left"), (1200.0, 10, "right")):        # CO's values at the two ends
        ax.annotate(bold_num(co.loc[T]), (T, co.loc[T]), xytext=(0, dy), textcoords="offset points",
                    ha=ha, va="bottom", fontsize=ps.ANNOT_PT, fontweight="bold", zorder=6)
    # direct labels: CO beside its line; CH4 and H2O lie on top of each other near 1, so one black label
    # above them names both, with their largest slowdown
    ps.text_label(ax, 900.0, co.loc[900.0] * 40, CASES["Case 6"], color=ps.CASE_STYLE["Case 6"]["color"],
                  ha="left", va="bottom")
    weak = max(slow["Case 5"].max(), slow["Case 8"].max())
    ps.text_label(ax, 1185.0, 2.6, f"{CASES['Case 5']} and {CASES['Case 8']}: at most {weak:.2f}",
                  ha="right", va="bottom")
    ps.text_label(ax, 0.97, 0.95, f"Ni(111), {P_total:g} bar", ha="right", va="top", coords="axes")

    weak_max = max(slow["Case 5"].max(), slow["Case 8"].max())
    text = (rf"Slowdown of the steady-state H$_2$ dissociation rate on Ni(111) against temperature "
            rf"({co.index.min():.0f}--{co.index.max():.0f}~K, {len(co)} temperatures), each case against pure H$_2$ "
            rf"at the same total pressure ({P_total:g}~bar): 20\% CO slows dissociation "
            rf"{ps.tex_num(co.loc[600.0], 2)} times at 600~K, {ps.tex_num(co.loc[900.0], 3)} times at 900~K and "
            rf"{co.loc[1200.0]:.0f} times at 1200~K; 20\% CH$_4$ and 36.4\% H$_2$O slow it at most "
            rf"{slow['Case 5'].max():.2f} and {slow['Case 8'].max():.2f} times, no more than the dilution of the "
            rf"hydrogen. Cases~6, 5 and~8 of the microkinetic run (RMG mechanism, Cantera steady state).")
    problems = ps.finish(fig, ax, OUT, NAME, ps.caption_tex(NAME, SCRIPT, text), np.array(xs), np.array(ys),
                         keyed=False)
    plt.close(fig)
    print(NAME, "ok" if not problems else problems)
    print(f"  CO: {co.loc[600.0]:.3g} / {co.loc[900.0]:.3g} / {co.loc[1200.0]:.3g};  "
          f"CH4 max {slow['Case 5'].max():.3f}, H2O max {slow['Case 8'].max():.3f} (weakest max {weak_max:.3f})")


if __name__ == "__main__":
    main()
