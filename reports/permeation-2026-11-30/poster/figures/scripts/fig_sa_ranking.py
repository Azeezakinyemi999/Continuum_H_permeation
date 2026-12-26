"""Poster 2 (continuum) and poster 1 (overview): which parameters control the flux in each regime.
Regime-specific sensitivity analysis of the defective oxide on defective Incoloy 802 at 1073 K
(Borgonovo delta of log10 J), as horizontal bars, one figure per regime:

    C10a_SA-oxide     oxide-limited regime, Type 1 (solid) and Type 2 (hatched)
    C10b_SA-metal     metal-limited regime, Type 1 and Type 2
    C10c_SA-surface   surface-limited regime (Type 2 only)
    C10d_SA-defect    defect-dominated regime (Type 1 only)

Bars take the project's regime colours (calculations/house_style.SA_REGIME_STYLE: oxide vermilion,
metal blue, surface green, defect orange) and its parameter names (calculations/sensitivity.PARAM_LABELS,
read from the source because sensitivity.py needs SALib, which the plotting environment lacks).
Reads   <Type 1 table>: incoloy802_cr2o3/sa_results_L5/compare_delta_flux_T1073.csv of the 2026-10-06 scan
        <Type 2 table>: incoloy802_cr2o3/sa_results/compare_delta_flux_T1073.csv of the same scan
Writes  poster/figures/continuum/C10*_SA-*.pdf, .png and _caption.tex (180 mm, placed at 1.8x)

    python poster/figures/scripts/fig_sa_ranking.py <model repo> <Type 1 table> <Type 2 table>
"""
import ast
import pathlib
import sys

import numpy as np
import pandas as pd

if len(sys.argv) != 4:
    sys.exit(__doc__)
REPO = pathlib.Path(sys.argv[1]).resolve()               # the model repository (Continuum_H_permeation)
sys.path.insert(0, str(REPO))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from calculations import house_style as hs  # noqa: E402
from calculations.research_style import ANNOT_PT, MM, check_figure, save, use_research_style  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "continuum"
SCRIPT = "poster/figures/scripts/fig_sa_ranking.py"
T_K = 1073
TABLES = {"Type 1": pathlib.Path(sys.argv[2]).resolve(), "Type 2": pathlib.Path(sys.argv[3]).resolve()}
FIGURES = [("C10a_SA-oxide", "oxide"), ("C10b_SA-metal", "metal"),
           ("C10c_SA-surface", "surface"), ("C10d_SA-defect", "defect")]
TOP = 6            # parameters shown per regime: the largest delta in either type
HATCH = {"Type 1": None, "Type 2": "///"}


def param_labels():
    """PARAM_LABELS from calculations/sensitivity.py, without importing the module."""
    tree = ast.parse((REPO / "calculations" / "sensitivity.py").read_text())
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) or isinstance(node, ast.Assign):
            targets = [node.target] if isinstance(node, ast.AnnAssign) else node.targets
            if any(getattr(t, "id", None) == "PARAM_LABELS" for t in targets):
                return ast.literal_eval(node.value)
    raise KeyError("PARAM_LABELS not found in calculations/sensitivity.py")


def figure(name, regime, data, labels):
    colour, _, regime_name = hs.SA_REGIME_STYLE[regime]
    types = [t for t, d in data.items() if regime in d.columns]
    table = pd.concat({t: data[t][regime] for t in types}, axis=1)
    order = table.max(axis=1).sort_values(ascending=False).index[:TOP]
    table = table.loc[order]
    n, k = len(order), len(types)
    h = 0.78 / k
    fig, ax = plt.subplots(figsize=(180 * MM, (52 + 11 * n * k) * MM))
    xs, ys = [], []
    for j, t in enumerate(types):
        y = np.arange(n) + (j - (k - 1) / 2) * h
        v = table[t].to_numpy(dtype=float)
        ok = np.isfinite(v)
        ax.barh(y[ok], v[ok], h * 0.9, color=colour, hatch=HATCH[t], edgecolor="black", linewidth=1.5, zorder=3)
        for yi, vi in zip(y[ok], v[ok]):
            ax.annotate(f"{vi:.2f}", (vi, yi), xytext=(5, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=ANNOT_PT, fontweight="bold", zorder=6)
        xs += list(v[ok])
        ys += list(y[ok])
    ax.set_yticks(np.arange(n), [labels.get(p, p.replace("_", " ")) for p in order])
    ax.invert_yaxis()                                           # largest on top
    ax.tick_params(axis="y", which="both", left=False, right=False)
    xmax = max(xs) * 1.22
    ax.set_xlim(0, xmax)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xlabel(r"Borgonovo $\delta$ of log$_{10}J$")
    if k > 1:
        ax.legend([Patch(facecolor=colour, hatch=HATCH[t], edgecolor="black", linewidth=1.5) for t in types], types,
                  loc="lower right", frameon=False, handlelength=1.6, borderaxespad=0.6)
    else:
        ax.annotate(types[0], (0.97, 0.06), xycoords="axes fraction", ha="right", va="bottom",
                    fontsize=ANNOT_PT, fontweight="bold")
    (x0, x1), (y0, y1) = sorted(ax.get_xlim()), sorted(ax.get_ylim())
    assert all(x0 <= x <= x1 for x in xs) and all(y0 <= y <= y1 for y in ys), "a bar falls outside the axes"
    for spine in ax.spines.values():
        spine.set_zorder(10)
    problems = [p for p in check_figure(fig) if "legend" not in p]
    save(fig, OUT / name)
    plt.close(fig)

    top = order[0]
    second = order[1]
    lead = {t: table.loc[top, t] for t in types if np.isfinite(table.loc[top, t])}
    text = (rf"Regime-specific sensitivity of the hydrogen flux through a defective Cr$_2$O$_3$ oxide on defective "
            rf"Incoloy~802 at {T_K}~K, {regime_name.lower()} regime: Borgonovo $\delta$ of $\log_{{10}} J$ for the {n} "
            rf"parameters with the largest $\delta$ in {' or '.join(types)}"
            + (" (solid: Type~1, hatched: Type~2)" if k > 1 else "") + ". "
            rf"The most influential is {labels.get(top, top)} ("
            + ", ".join(f"{t.replace(' ', '~')} {v:.2f}" for t, v in lead.items())
            + rf"), followed by {labels.get(second, second)}.")
    (OUT / f"{name}_caption.tex").write_text(
        f"% Written by {SCRIPT}. Do not edit the numbers by hand.\n\\begin{{figure}}\n  \\centering\n"
        f"  \\includegraphics[width=180mm]{{{name}.pdf}}\n  \\caption{{{text}}}\n  \\label{{fig:{name}}}\n\\end{{figure}}\n")
    return problems


def main():
    use_research_style()
    OUT.mkdir(parents=True, exist_ok=True)
    data = {t: pd.read_csv(p).set_index("parameter") for t, p in TABLES.items()}
    labels = param_labels()
    for name, regime in FIGURES:
        problems = figure(name, regime, data, labels)
        print(name, "ok" if not problems else problems)


if __name__ == "__main__":
    main()
