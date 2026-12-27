"""Drawing pieces shared by the documentation's figures: a diagram canvas in millimetres, its
text, boxes, arrows, atoms and molecules, and the SVG writer every figure goes through.

Every size and colour comes from ``calculations.plotting`` (``style``'s "Diagrams" section for the
diagram sizes and fills). Nothing here sets a style of its own.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle  # noqa: E402

from calculations.plotting.output import save_svg as _save_svg  # noqa: E402
from calculations.plotting.style import (  # noqa: E402
    DIAGRAM_ARROW, DIAGRAM_FILLS, DIAGRAM_PT, DIAGRAM_RIM_PT, DIAGRAM_SMALL_PT, FRAME_PT,
    HYDROGEN, IMPURITY, MM, OUTLINE_PT, check_figure, use_style,
)

WIDTH_MM = 180


# -----------------------------------------------------------------------------
# Writing a figure
# -----------------------------------------------------------------------------

def save_svg(fig, path):
    """Write ``fig`` as SVG, text as paths, byte for byte stable (``plotting.output.save_svg``)."""
    return _save_svg(fig, path)


def problems(fig):
    """What ``check_figure`` finds, as a list of strings."""
    return check_figure(fig)


# -----------------------------------------------------------------------------
# A diagram canvas, in millimetres
# -----------------------------------------------------------------------------

def canvas(h_mm):
    """A 180 mm wide diagram, ``h_mm`` tall; data coordinates are millimetres from the lower left."""
    use_style()
    fig = plt.figure(figsize=(WIDTH_MM * MM, h_mm * MM), layout="none")   # one axes over the whole figure
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_MM)
    ax.set_ylim(0, h_mm)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig, ax


def text(ax, x, y, s, size=DIAGRAM_PT, bold=False, colour="black", ha="center", va="center",
         italic=False, z=6, backing=False):
    return ax.text(x, y, s, fontsize=size, fontweight="bold" if bold else "normal", color=colour,
                   ha=ha, va=va, style="italic" if italic else "normal", zorder=z, linespacing=1.2,
                   bbox=dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none")
                   if backing else None)


def rect(ax, x0, y0, x1, y1, fill="none", edge=None, lw=FRAME_PT, ls="-", z=1):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=fill, edgecolor=edge or "none",
                           linewidth=lw if edge else 0, linestyle=ls, zorder=z))


def box(ax, x0, y0, x1, y1, fill="white", edge="black", lw=FRAME_PT, ls="-", z=2, rounding=2.0):
    """A rounded box; its text is written separately."""
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0,
                                boxstyle=f"round,pad=0,rounding_size={rounding}",
                                facecolor=fill, edgecolor=edge, linewidth=lw, linestyle=ls, zorder=z))


def line(ax, xs, ys, lw=FRAME_PT, colour="black", ls="-", z=3):
    ax.plot(xs, ys, color=colour, lw=lw, ls=ls, solid_capstyle="butt", zorder=z)


def arrow(ax, start, end, colour="black", lw=FRAME_PT, both=False, z=4, scale=DIAGRAM_ARROW):
    ax.annotate("", xy=end, xytext=start, zorder=z,
                arrowprops=dict(arrowstyle="<|-|>" if both else "-|>", lw=lw, color=colour,
                                mutation_scale=scale, shrinkA=0, shrinkB=0))


def width_mm(ax, s, size=DIAGRAM_PT, bold=False, italic=False):
    """The drawn width of a piece of text, in millimetres."""
    t = ax.text(0, 0, s, fontsize=size, fontweight="bold" if bold else "normal",
                style="italic" if italic else "normal")
    ax.figure.canvas.draw()
    bb = t.get_window_extent().transformed(ax.transData.inverted())
    t.remove()
    return bb.x1 - bb.x0


# -----------------------------------------------------------------------------
# Hydrogen and the regions of a wall
# -----------------------------------------------------------------------------

GAS, OXIDE, METAL = DIAGRAM_FILLS["gas"], DIAGRAM_FILLS["oxide"], DIAGRAM_FILLS["metal"]


def atom(ax, x, y, r=0.95, colour=HYDROGEN):
    ax.add_patch(Circle((x, y), r, facecolor=colour, edgecolor="black", linewidth=DIAGRAM_RIM_PT, zorder=5))


def h2(ax, x, y, r=1.45):
    for dx in (-0.85 * r, 0.85 * r):
        atom(ax, x + dx, y, r)


def impurity(ax, x, y, r=2.0):
    atom(ax, x, y, r, IMPURITY)


def legend(ax, y, items, x0, gap=6.0, size=DIAGRAM_SMALL_PT):
    """A row of (kind, label) entries from x0; kind is h2, atom, impurity, gas, oxide, metal, or
    ('line', colour) for an OUTLINE_PT line sample. Returns the x where the row ends."""
    x = x0
    for kind, label in items:
        if kind == "h2":
            h2(ax, x + 2.5, y)
            x += 6.5
        elif kind == "atom":
            atom(ax, x + 1, y)
            x += 3.5
        elif kind == "impurity":
            impurity(ax, x + 2, y)
            x += 5.5
        elif isinstance(kind, tuple) and kind[0] == "line":
            line(ax, [x + 1, x + 1], [y - 2.6, y + 2.6], lw=OUTLINE_PT, colour=kind[1])
            x += 3.5
        else:
            rect(ax, x, y - 2, x + 4, y + 2, DIAGRAM_FILLS[kind], "black", 1.2)
            x += 6
        t = ax.text(x, y, label, fontsize=size, va="center", ha="left", zorder=6)
        ax.figure.canvas.draw()
        x = t.get_window_extent().transformed(ax.transData.inverted()).x1 + gap
    return x


def centred_legend(ax, y, items, gap=6.0, size=DIAGRAM_SMALL_PT):
    """The legend row measured on a throwaway canvas of the same size, then drawn centred."""
    h = ax.get_ylim()[1]
    tmp_fig, tmp_ax = canvas(h)
    width = legend(tmp_ax, h / 2, items, 0, gap, size) - gap
    plt.close(tmp_fig)
    legend(ax, y, items, (WIDTH_MM - width) / 2, gap, size)
