"""Poster 5 (continuum hub), figure H7: which inputs control the hydrogen flux in each regime.

Regime-specific sensitivity analysis of the Type 2 model for a defective Cr2O3 oxide on defective
Incoloy 802 (System 5) at 1073 K: Borgonovo delta of log10 J, as horizontal bars, the three regimes
stacked on one delta axis (oxide-limited, metal-limited, surface-limited), the TOP inputs of each.
The trap inputs are left off: traps do not change a steady-state flux, and their delta is an artefact
of folding them into the steady-state calculation (report, System 5).
A "Calculated by" column on the right names the model that calculates each input, and those bars are
outlined (user, 2026-12-01: the oxide- and metal-limited inputs are atomistic quantities):
  atomistic: the heat of solution of hydrogen in the oxide (oxide- and metal-limited), the barrier
             to H2 dissociation on the oxide surface (oxide-limited; user, 2026-12-01), the metal
             solubility K_s and the metal diffusivity D;
  microkinetic: the dissociation rate constant of the bare metal surface (surface-limited).
Pressure, pinhole fraction and the thicknesses are operating conditions or geometry: no tag.

Bars take the project's regime colours (calculations/house_style.SA_REGIME_STYLE).
Reads   <Type 2 table>: incoloy802_cr2o3/sa_results/compare_delta_flux_T1073.csv of the 2026-10-06 scan (the Type 2 table of
        report Fig. "sa-incoloy802-1073" b, and of Poster 2's C10 bars)
Writes  poster/figures/hub/H7_SA_type2_1073K.pdf, .png (600 dpi) and _caption.tex (180 mm wide)

    python poster/figures/scripts/fig_hub_sa.py <model repo> <Type 2 table>
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd

if len(sys.argv) != 3:
    sys.exit(__doc__)
REPO = pathlib.Path(sys.argv[1]).resolve()               # the model repository (Continuum_H_permeation)
TABLE = pathlib.Path(sys.argv[2]).resolve()
sys.path.insert(0, str(REPO))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from calculations import house_style as hs  # noqa: E402
from calculations.research_style import ANNOT_PT, MM, check_figure, save, use_research_style  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "hub"
SCRIPT = "poster/figures/scripts/fig_hub_sa.py"
NAME = "H7_SA_type2_1073K"
T_K = 1073
REGIMES = ["oxide", "metal", "surface"]
TOP = 4
LABELS = {"H_sol_ox": "Oxide heat of solution", "oxide_thickness": "Oxide thickness",
          "E_diss": "Oxide-surface barrier", "metal_thickness": "Metal thickness",
          "K_s_ref": r"Metal solubility $K_s$", "D_ref": r"Metal diffusivity $D$",
          "P_upstream": "Upstream pressure", "f_pinhole": "Pinhole fraction",
          "k_diss_metal_ref": r"Bare-metal $k_\mathrm{diss}$"}
TAGS = {("oxide", "H_sol_ox"): "Atomistic", ("oxide", "E_diss"): "Atomistic", ("metal", "H_sol_ox"): "Atomistic",
        ("metal", "K_s_ref"): "Atomistic", ("metal", "D_ref"): "Atomistic",
        ("surface", "k_diss_metal_ref"): "Microkinetic"}


def main():
    use_research_style()
    OUT.mkdir(parents=True, exist_ok=True)
    data = pd.read_csv(TABLE).set_index("parameter")
    traps = [p for p in data.index if p.startswith("trap_")]
    shown = {}
    for r in REGIMES:
        col = data[r].drop(traps).sort_values(ascending=False)
        shown[r] = col.head(TOP)
        missing = [p for p in shown[r].index if p not in LABELS]
        assert not missing, f"no label for {missing}"
    for (r, p) in TAGS:
        assert p in shown[r].index, f"{p} is not among the top {TOP} of the {r}-limited regime"

    xmax = 0.62
    fig, axes = plt.subplots(len(REGIMES), 1, sharex=True, figsize=(180 * MM, 160 * MM),
                             gridspec_kw=dict(hspace=0.24))
    fig.subplots_adjust(right=0.80)                                   # room for the "Calculated by" column
    TAG_X = 1.04                                                      # the column, in axes fractions
    axes[0].annotate("Calculated by", (TAG_X, 1.03), xycoords="axes fraction", ha="left", va="bottom",
                     fontsize=ANNOT_PT, fontweight="bold", zorder=6)
    tag_artists = {}
    for ax, r in zip(axes, REGIMES):
        colour, _, regime_name = hs.SA_REGIME_STYLE[r]
        v = shown[r]
        y = np.arange(len(v))
        for yi, (p, val) in zip(y, v.items()):
            tagged = (r, p) in TAGS
            ax.barh(yi, val, 0.72, color=colour, edgecolor="black", linewidth=4.0 if tagged else 1.5, zorder=3)
            t = ax.annotate(f"{val:.2f}", (val, yi), xytext=(6, 0), textcoords="offset points", ha="left",
                            va="center", fontsize=ANNOT_PT, fontweight="bold", zorder=6,
                            bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none"))
            if tagged:                                       # the model, in the column right of the frame
                tag = ax.annotate(TAGS[(r, p)], (TAG_X, yi), xycoords=ax.get_yaxis_transform(), ha="left",
                                  va="center", fontsize=ANNOT_PT, fontweight="bold", zorder=6, annotation_clip=False,
                                  bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="black",
                                            linewidth=2.2))
                tag_artists[f"{r}:{p}"] = tag
        ax.set_yticks(y, [LABELS[p] for p in v.index])
        ax.set_ylim(len(v) - 0.5, -0.5)                         # largest on top
        ax.tick_params(axis="y", which="both", left=False, right=False)
        ax.set_xlim(0, xmax)
        ax.annotate(f"{regime_name} regime", (0.0, 1.03), xycoords="axes fraction", ha="left", va="bottom",
                    fontsize=ANNOT_PT, fontweight="bold", color="black", zorder=6)   # a title above the panel
        assert v.max() < xmax and v.min() >= 0, "a bar falls outside the axes"
        for spine in ax.spines.values():
            spine.set_zorder(10)
    axes[-1].set_xlabel(r"Borgonovo $\delta$ of log$_{10}J$")
    problems = check_figure(fig)
    save(fig, OUT / NAME)
    # where each tag's box sits, in mm from the figure's top-left corner at paper size: the poster build draws
    # its arrows from these (poster 5, step 4)
    fig.canvas.draw()
    W, H = fig.get_size_inches() * 25.4
    boxes = {}
    for key, tag in tag_artists.items():
        bb = tag.get_bbox_patch().get_window_extent().transformed(fig.dpi_scale_trans.inverted())
        boxes[key] = dict(x0=bb.x0 * 25.4, x1=bb.x1 * 25.4, y0=H - bb.y1 * 25.4, y1=H - bb.y0 * 25.4)
    (OUT / f"{NAME}_tags.json").write_text(json.dumps(dict(figure_mm=[W, H], tags=boxes), indent=1))
    plt.close(fig)

    def listing(r):
        return ", ".join(f"{LABELS[p].replace('$K_s$', '$K_s$')} {val:.2f}" for p, val in shown[r].items())
    trap_max = data.loc[traps, REGIMES].max().max()
    text = (rf"Which inputs control the hydrogen flux in each regime: Borgonovo $\delta$ of $\log_{{10}} J$ from the "
            rf"regime-specific sensitivity analysis of the Type~2 model, defective Cr$_2$O$_3$ oxide on defective "
            rf"Incoloy~802 at {T_K}~K, the {TOP} largest inputs of each regime. Oxide-limited: {listing('oxide')}. "
            rf"Metal-limited: {listing('metal')}. Surface-limited: {listing('surface')}. Outlined, with the model "
            rf"that calculates them on the right: the heat of solution of hydrogen in the oxide, the barrier to H$_2$ "
            rf"dissociation on the oxide surface, and the solubility and diffusivity of hydrogen in the metal "
            rf"(atomistic model), and the dissociation rate constant of the "
            rf"bare metal surface (microkinetic model). The trap inputs ($\delta$ up to {trap_max:.2f}) are "
            rf"left out: traps do not change a steady-state flux, so their $\delta$ is an artefact of the calculation. "
            rf"The ranking also reflects the ranges sampled for each input.")
    (OUT / f"{NAME}_caption.tex").write_text(
        f"% Written by {SCRIPT}. Do not edit the numbers by hand.\n\\begin{{figure}}\n  \\centering\n"
        f"  \\includegraphics[width=180mm]{{{NAME}.pdf}}\n  \\caption{{{text}}}\n  \\label{{fig:{NAME}}}\n\\end{{figure}}\n")
    print(NAME, "ok" if not problems else problems)
    for r in REGIMES:
        print(f"  {r:8s}", "; ".join(f"{p} {val:.4f}" for p, val in shown[r].items()))
    print(f"  traps left out: {traps}, max delta {trap_max:.4f}")


if __name__ == "__main__":
    main()
