"""Poster 2, variation A (continuum): the opening sketch. On log-log axes, permeation through a bare metal
follows Sieverts' law (J ~ P^1/2, slope 1/2), while permeation limited by an oxide layer has been observed to
be first order (J ~ P, slope 1). A schematic: no numbers on the axes, no data.

    C13_sketch_slopes   two lines with their slopes, in the limiting-step colours of the project
                        (metal diffusion blue, oxide diffusion vermilion; calculations/house_style.STEP_COLOURS)

Writes poster/figures/continuum/C13_sketch_slopes.pdf and .png (180 mm, placed on the poster at 1.8x).

    python poster/figures/scripts/fig_sketch_slopes.py <model repo>
"""
import pathlib
import sys

import numpy as np

if len(sys.argv) != 2:
    sys.exit(__doc__)
REPO = pathlib.Path(sys.argv[1]).resolve()               # the model repository (Continuum_H_permeation)
sys.path.insert(0, str(REPO))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from calculations import house_style as hs  # noqa: E402
from calculations.research_style import ANNOT_PT, MM, OUTLINE_PT, check_figure, save, use_research_style  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parents[1] / "continuum"


def slope_triangle(ax, x0, y0, dx, slope, colour, below=True):
    """A right triangle under (or over) a line of the given slope, in log10 units, labelled with the rise."""
    x1, y1 = x0 + dx, y0 + slope * dx
    xs = [x0, x1, x1] if below else [x0, x0, x1]
    ys = [y0, y0, y1] if below else [y0, y1, y1]
    ax.plot(xs + [xs[0]], ys + [ys[0]], color=colour, lw=2.2, solid_joinstyle="miter", zorder=4)
    ax.annotate("1", ((x0 + x1) / 2, y0), xytext=(0, -6), textcoords="offset points", ha="center", va="top",
                fontsize=ANNOT_PT, fontweight="bold", color=colour)
    ax.annotate("1/2" if slope == 0.5 else "1", (x1, (y0 + y1) / 2), xytext=(8, 0), textcoords="offset points",
                ha="left", va="center", fontsize=ANNOT_PT, fontweight="bold", color=colour)


def main():
    use_research_style()
    blue, red = hs.STEP_COLOURS["metal diffusion"], hs.STEP_COLOURS["oxide diffusion"]
    fig, ax = plt.subplots(figsize=(180 * MM, 128 * MM))
    x = np.array([0.0, 10.0])                       # log10 P, arbitrary units: a sketch
    metal = lambda v: 3.0 + 0.5 * v                 # the oxide-limited line stays below the bare metal
    oxide = lambda v: -5.0 + 1.0 * v
    ax.plot(x, metal(x), color=blue, lw=OUTLINE_PT, zorder=3)
    ax.plot(x, oxide(x), color=red, lw=OUTLINE_PT, zorder=3)
    slope_triangle(ax, 5.6, metal(5.6), 1.8, 0.5, blue)
    slope_triangle(ax, 2.4, oxide(2.4), 1.8, 1.0, red)
    ax.annotate("Bare metal\n" + r"$J \propto \sqrt{P}$ (Sieverts' law)", (0.03, 0.96), xycoords="axes fraction",
                ha="left", va="top", fontsize=ANNOT_PT, fontweight="bold", color=blue)
    ax.annotate("Limited by an oxide layer\n" + r"$J \propto P$ (observed)", (0.97, 0.05), xycoords="axes fraction",
                ha="right", va="bottom", fontsize=ANNOT_PT, fontweight="bold", color=red)
    ax.set_xlim(0, 10)
    ax.set_ylim(-6, 10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.minorticks_off()
    ax.set_xlabel(r"log pressure, log $P$")
    ax.set_ylabel(r"log flux, log $J$")
    for spine in ax.spines.values():
        spine.set_zorder(10)
    problems = check_figure(fig)
    OUT.mkdir(parents=True, exist_ok=True)
    save(fig, OUT / "C13_sketch_slopes")
    plt.close(fig)
    print("C13_sketch_slopes", "ok" if not problems else problems)


if __name__ == "__main__":
    main()
