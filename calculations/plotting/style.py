"""The plotting style of this package: matplotlib settings, colours, saving, and a check.

This is the project's own style. It started as a copy of the research-plots skill 1.0.0
(``assets/research_style.py``, 2026-11-24); it is now package code, and changes are made here, by
pull request. Its values come from the figure the user approved on 2026-11-06 ("Keep this version"):
180 mm wide, TeX Gyre Heros, 17 pt tick labels, 20 pt axis titles, 2.2 pt black frame and ticks
(inside, four sides), 4 pt data outlines, all text black, Okabe-Ito colours, white background, no grid,
PDF and 600 dpi PNG. Nothing outside ``calculations/plotting/`` sets rcParams, font sizes or colours
(``tests/test_plot_style.py`` refuses each where the code writes it out).

A figure function starts from ``new_figure()``::

    from calculations.plotting.style import new_figure, check_figure
    fig, ax = new_figure()          # 180 x 128 mm, the style applied
    ...
    for problem in check_figure(fig):
        print(problem)

and returns its panels for ``calculations.plotting.output.save_panels``.
"""
import colorsys
import functools
import os
import glob
import pathlib
import re
import subprocess

import matplotlib as mpl
from matplotlib import font_manager
from matplotlib.colors import to_rgb
from matplotlib.text import Text

MM = 1 / 25.4                 # inches per millimetre; figsize=(180 * MM, 128 * MM)

TICK_PT = 17                  # tick labels
LABEL_PT = 20                 # axis titles
ANNOT_PT = 16                 # direct labels inside the plot, bold
MIN_TEXT_PT = 14              # check_figure flags visible text smaller than this

FRAME_PT = 2.2                # axes frame and major ticks
MINOR_PT = 1.5                # minor ticks
OUTLINE_PT = 4.0              # boxes and outlines, as in the approved figure
CURVE_PT = 3.0                # default curve width: thicker than the frame; use OUTLINE_PT for 3 curves or fewer

# Okabe-Ito, full strength. Purple is darkened for thick lines and labels (approved figure).
OKABE_ITO = {
    "black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73",
    "yellow": "#F0E442", "blue": "#0072B2", "vermilion": "#D55E00", "purple": "#CC79A7",
}
COLOURS = {
    "black": "#000000",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#B4508C",      # darker than Okabe-Ito #CC79A7 so a thick line and its label read well
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "grey_points": "#5A5A5A", # data marks that step back; never text
}
# Yellow is left out of the cycle: it is too light for a line or text on white. Use it only as a fill
# with a black outline and a hatch pattern.
CYCLE = [COLOURS[k] for k in ("black", "blue", "vermilion", "green", "purple", "orange", "sky")]

FONT_CHOICES = ["TeX Gyre Heros", "Helvetica", "Arial"]


@functools.lru_cache(maxsize=None)
def _tex_gyre_heros_files():
    """TeX Gyre Heros from the TeX installation: kpsewhich first, then the usual TeX Live folders.
    Looked up once per process: a figure would otherwise start a kpsewhich process each time."""
    names = [f"texgyreheros-{s}.otf" for s in ("regular", "bold", "italic", "bolditalic")]
    try:
        found = subprocess.run(["kpsewhich", *names], capture_output=True, text=True, timeout=30).stdout
        paths = [p for p in found.splitlines() if p.strip()]
    except (OSError, subprocess.SubprocessError):
        paths = []
    if not paths:
        tail = "texmf-dist/fonts/opentype/public/tex-gyre/texgyreheros-*.otf"
        for root in ("/usr/local/texlive/*", "/usr/share/texlive", "/opt/texlive/*"):   # TeX Live, Debian
            paths += glob.glob(f"{root}/{tail}")
        paths += glob.glob("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-*.otf")  # Debian fonts-texgyre
    return tuple(paths)


_REGISTERED = set()


def register_fonts():
    """Add TeX Gyre Heros if TeX is installed. Return the first face of FONT_CHOICES found."""
    for path in _tex_gyre_heros_files():
        if path not in _REGISTERED:
            font_manager.fontManager.addfont(path)
            _REGISTERED.add(path)
    known = {f.name for f in font_manager.fontManager.ttflist}
    for name in FONT_CHOICES:
        if name in known:
            return name
    return "DejaVu Sans"


def use_research_style():
    """Set the rcParams. Returns the typeface in use."""
    face = register_fonts()
    mpl.rcParams.update({
        # surface and ink
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "text.color": "black", "axes.labelcolor": "black", "axes.edgecolor": "black",
        "xtick.color": "black", "ytick.color": "black", "xtick.labelcolor": "black", "ytick.labelcolor": "black",
        # type: one face for text and math
        "font.family": "sans-serif", "font.sans-serif": [face, *FONT_CHOICES, "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": f"{face}:regular", "mathtext.it": f"{face}:italic",
        "mathtext.bf": f"{face}:bold",  # math letters stay italic: $n$ = 10,535
        "font.size": TICK_PT, "axes.labelsize": LABEL_PT, "axes.titlesize": LABEL_PT, "axes.titleweight": "bold",
        "xtick.labelsize": TICK_PT, "ytick.labelsize": TICK_PT,
        "legend.fontsize": ANNOT_PT, "legend.frameon": False, "legend.handlelength": 2.4,
        # frame and ticks: black, thick, inside, on all four sides
        "axes.linewidth": FRAME_PT, "axes.grid": False,
        "axes.spines.top": True, "axes.spines.right": True,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.major.width": FRAME_PT, "ytick.major.width": FRAME_PT,
        "xtick.minor.width": MINOR_PT, "ytick.minor.width": MINOR_PT,
        "xtick.major.size": 9, "ytick.major.size": 9, "xtick.minor.size": 5, "ytick.minor.size": 5,
        "xtick.major.pad": 7, "ytick.major.pad": 7,
        "axes.formatter.use_mathtext": True,
        # data
        "axes.prop_cycle": mpl.cycler(color=CYCLE),
        "lines.linewidth": CURVE_PT, "lines.markersize": 8, "lines.markeredgewidth": 1.5,
        "lines.solid_capstyle": "round", "lines.dash_capstyle": "round",
        "patch.linewidth": 1.2, "patch.edgecolor": "black", "hatch.linewidth": 1.2, "hatch.color": "black",
        "errorbar.capsize": 4, "scatter.edgecolors": "none",
        # layout keeps the figure at the size set in figsize, so the text prints at its stated size
        "figure.constrained_layout.use": True,
        # output: vector PDF with the font embedded and text kept as text, 600 dpi raster
        "figure.dpi": 150, "savefig.dpi": 600, "savefig.bbox": None,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })
    return face


def save(fig, stem, formats=("pdf", "png")):
    """Write stem.pdf and stem.png at 600 dpi on white. Returns the paths."""
    stem = pathlib.Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in formats:
        path = stem.with_suffix(f".{ext}")
        fig.savefig(path, dpi=600, facecolor="white")
        paths.append(path)
    return paths


def _is_grey(colour):
    r, g, b = to_rgb(colour)
    _, lightness, saturation = colorsys.rgb_to_hls(r, g, b)
    return saturation < 0.12 and lightness > 0.15


def _not_white(colour):
    return to_rgb(colour) != (1.0, 1.0, 1.0)


def _undrawn_tick_labels(fig):
    """Tick labels of ticks outside the view. matplotlib keeps them but does not draw them."""
    hidden = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            tol = 1e-9 * max(abs(lo), abs(hi), 1.0)
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                loc = tick.get_loc()
                if loc is None or not lo - tol <= loc <= hi + tol:
                    hidden.update({id(tick.label1), id(tick.label2)})
    return hidden


def check_figure(fig, min_text_pt=MIN_TEXT_PT):
    """List the places where a figure breaks the specification. An empty list means none found.

    It checks what a script can measure: text size, grey text, typeface, text that runs off the
    figure, background, frame, data line widths, grid lines and legends. It cannot judge clutter,
    overlaps or colour consistency across figures; look at the rendered PNG for those.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_box = fig.bbox
    problems = []
    if _not_white(fig.get_facecolor()):
        problems.append("figure background is not white")

    text_faults = {}  # one line per kind of fault, with examples, so tick labels do not flood the list
    undrawn = _undrawn_tick_labels(fig)
    for text in fig.findobj(Text):
        s = text.get_text().strip()
        if not s or not text.get_visible() or id(text) in undrawn:
            continue
        label = re.sub(r"\$\\mathdefault\{(.*?)\}\$", r"\1", s).replace("\n", " ")
        label = label if len(label) <= 30 else label[:27] + "..."
        size, colour, face = text.get_fontsize(), text.get_color(), text.get_fontname()
        if size < min_text_pt:
            text_faults.setdefault(f"text below {min_text_pt} pt", []).append(f"{label!r} {size:g} pt")
        if _is_grey(colour):
            text_faults.setdefault("grey text; make it black", []).append(f"{label!r} {colour}")
        if face not in FONT_CHOICES:
            text_faults.setdefault(f"text not in {FONT_CHOICES[0]}", []).append(f"{label!r} {face}")
        box = text.get_window_extent(renderer)
        if box.x0 < fig_box.x0 - 1 or box.x1 > fig_box.x1 + 1 or box.y0 < fig_box.y0 - 1 or box.y1 > fig_box.y1 + 1:
            text_faults.setdefault("text runs off the figure edge", []).append(repr(label))
    for fault, examples in text_faults.items():
        more = f" and {len(examples) - 3} more" if len(examples) > 3 else ""
        problems.append(f"{fault}: {', '.join(examples[:3])}{more}")

    for ax in fig.axes:
        name = ax.get_label() or f"axes {fig.axes.index(ax)}"
        if _not_white(ax.get_facecolor()):
            problems.append(f"{name}: background is not white")
        for side, spine in ax.spines.items():
            if spine.get_visible() and (to_rgb(spine.get_edgecolor()) != (0, 0, 0) or spine.get_linewidth() < FRAME_PT):
                problems.append(f"{name}: {side} spine is not black at {FRAME_PT} pt")
        for line in ax.get_lines():
            if line.get_visible() and line.get_linestyle() not in ("None", "", " ") and line.get_linewidth() < FRAME_PT:
                problems.append(f"{name}: line {line.get_label()!r} is {line.get_linewidth():g} pt, thinner than the "
                                f"{FRAME_PT} pt frame")
        if any(g.get_visible() for g in ax.get_xgridlines() + ax.get_ygridlines()):
            problems.append(f"{name}: grid lines are on (the approved figure has none)")
        if ax.get_legend() is not None:
            problems.append(f"{name}: has a legend; use direct labels next to the data if they fit")
    return problems


# --------------------------------------------------------------------------------------------------
# The figure every package plot starts from
# --------------------------------------------------------------------------------------------------

FIGSIZE = (180 * MM, 128 * MM)


FALLBACK_FACE = "Nimbus Sans"          # URW's Helvetica design; TeX Gyre Heros is built from it


_FACE = None


def use_style():
    """The research style, once per process. Where neither TeX Gyre Heros, Helvetica nor Arial is
    installed (a cluster without TeX), the same design from URW, Nimbus Sans, instead of DejaVu Sans."""
    global _FACE
    if _FACE is not None:
        use_research_style()
        if _FACE == FALLBACK_FACE:
            _fallback_rc(_FACE)
        return _FACE
    face = use_research_style()
    if face == "DejaVu Sans":
        for root in ("/usr/share/fonts", "/usr/local/share/fonts"):
            for dirpath, _dirs, files in os.walk(root):
                for f in files:
                    if f.startswith("NimbusSans-") and f.endswith(".otf"):
                        font_manager.fontManager.addfont(os.path.join(dirpath, f))
        if FALLBACK_FACE in {f.name for f in font_manager.fontManager.ttflist}:
            face = FALLBACK_FACE
            _fallback_rc(face)
    _FACE = face
    return face


def _fallback_rc(face):
    mpl.rcParams.update({"font.sans-serif": [face, "DejaVu Sans"], "mathtext.rm": f"{face}:regular",
                         "mathtext.it": f"{face}:italic", "mathtext.bf": f"{face}:bold"})


def new_figure():
    """A 180 x 128 mm figure and its axes, in the house style."""
    import matplotlib.pyplot as plt
    use_style()
    return plt.subplots(figsize=FIGSIZE)


def current_face():
    """The typeface ``use_style`` settled on in this process, or None before the first call."""
    return _FACE


# --------------------------------------------------------------------------------------------------
# Plotly (the interactive parallel-coordinates pages)
# --------------------------------------------------------------------------------------------------
# The same face, black text, white background and colours as the matplotlib figures. Plotly sizes
# text in CSS pixels, not points: the template uses the same numbers (17 for numbers on an axis, 20
# for axis names), which on a screen reads about as large as the printed figure does on paper.

#: The font stack of a plotly page: the house face first, then what a browser is likely to have.
PLOTLY_FONT = ", ".join(FONT_CHOICES + [FALLBACK_FACE, "sans-serif"])
#: A continuous colour on lines over white: light blue to blue to black (no white end, which would
#: hide the lines with the lowest values). Heatmaps are blue; this is their counterpart for lines.
PLOTLY_SEQUENTIAL = [[0.0, COLOURS["sky"]], [0.5, COLOURS["blue"]], [1.0, COLOURS["black"]]]


def plotly_font(size=TICK_PT):
    """A plotly font dict in the house face, black."""
    return dict(family=PLOTLY_FONT, size=size, color=COLOURS["black"])


def plotly_template():
    """A plotly layout template in the house style: the house face in black at TICK_PT (titles
    LABEL_PT), a white page, no grid, the Okabe-Ito cycle. Pass it as ``template=`` to
    ``fig.update_layout``; set a trace's own fonts with ``plotly_font``, since a trace's fonts are
    not part of the layout."""
    import plotly.graph_objects as go
    axis = dict(showgrid=False, zeroline=False, linecolor=COLOURS["black"], linewidth=FRAME_PT,
                ticks="inside", tickcolor=COLOURS["black"], tickfont=plotly_font(), mirror=True,
                title=dict(font=plotly_font(LABEL_PT)))
    return go.layout.Template(layout=dict(
        font=plotly_font(), title=dict(font=plotly_font(LABEL_PT)), paper_bgcolor="white",
        plot_bgcolor="white", colorway=CYCLE, xaxis=axis, yaxis=axis,
        coloraxis=dict(colorbar=dict(tickfont=plotly_font(), title=dict(font=plotly_font()))),
        legend=dict(font=plotly_font(ANNOT_PT))))


# --------------------------------------------------------------------------------------------------
# Diagrams (schematics, not data plots)
# --------------------------------------------------------------------------------------------------
# A diagram is drawn like a plot: 180 mm wide at final size, in the same face, black text, black
# outlines at FRAME_PT, no text below MIN_TEXT_PT. A crowded diagram gets more height or fewer words,
# never smaller type. A region is filled with what it is made of (DIAGRAM_FILLS); hydrogen is blue and
# other gases orange; a level or a controlling process keeps its colour from plotting.colours. The
# documentation draws its diagrams with these (docs/figures/diagram.py).

DIAGRAM_PT = 17               # labels in a diagram: the size of tick labels
DIAGRAM_SMALL_PT = 15         # secondary text: a sub-label, a legend entry
DIAGRAM_HEAD_PT = 20          # a heading inside a diagram: the size of axis titles
DIAGRAM_RIM_PT = 0.9          # the black rim of a drawn atom or molecule
DIAGRAM_ARROW = 22            # arrow-head size (matplotlib's mutation_scale) of a FRAME_PT arrow


def tint(colour, strength):
    """``colour`` laid over white at ``strength`` (0 to 1): a fill light enough to write black text on."""
    return "#{:02X}{:02X}{:02X}".format(*(round(255 * (1 - strength * (1 - c))) for c in to_rgb(colour)))


#: What a region of the wall is made of. The oxide takes the hue of oxide diffusion.
DIAGRAM_FILLS = {
    "gas": tint(COLOURS["sky"], 0.25),
    "oxide": tint(COLOURS["vermilion"], 0.40),
    "metal": tint(COLOURS["black"], 0.23),
}
HYDROGEN = COLOURS["blue"]    # hydrogen atoms and molecules
IMPURITY = COLOURS["orange"]  # other gases (CO, H2O, ...)
