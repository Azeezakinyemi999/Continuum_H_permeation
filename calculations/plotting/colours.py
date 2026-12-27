"""What each series looks like and what it is called, in every figure of the package.

Colours keep one meaning across all figures (confirmed by the user on 2026-11-24)::

  controlling    oxide diffusion vermilion, metal diffusion blue, metal surface purple, oxide surface
  process        green, mixed control and undefined grey (marks only; their labels are black); marker
                 shape and open/filled come from ``wall_labels.describe``
  model level    L1 black, L2a orange, L2b blue, L3 green; a +L6 level keeps its level's hue, dashed
                 with squares
  SA regime      oxide vermilion, metal blue, surface green, defect orange

The maps reuse hues (blue is metal diffusion and L2b, green oxide surface and L3), so one figure never
uses both. Fits, theory lines, limits and thresholds are grey dashed lines that step back
(``REF_LINE``); conditions (temperatures, defect types) are black, told apart by marker and line style.
A heatmap shades from white through sky to blue (``HEATMAP``).
"""
from matplotlib.colors import LinearSegmentedColormap

from calculations.plotting.style import COLOURS, CURVE_PT
from calculations.wall_labels import MIXED_CONTROL, NO_DOMINANT_PATH, describe, fitted, parse


#: Metal key in a study_config.py -> the alloy's name on a figure.
ALLOY_NAMES = {
    "316L_Guo_2025": "316L",
}


#: Model level -> what the wall is, for captions.
LEVEL_WALLS = {
    "L1": "a perfect metal (lattice diffusion)",
    "L2a": "a perfect oxide alone (molecular H$_2$)",
    "L2b": "a perfect oxide on a perfect metal",
    "L3": "a defective oxide on a perfect metal",
}


def level_wall(level):
    """Caption words for a level key such as 'L3' or 'L3L6'."""
    base, surface = (level[:-2], True) if level.endswith("L6") else (level, False)
    return LEVEL_WALLS[base] + (", with surface kinetics" if surface else "")


#: Controlling process -> colour. Used where colour means the process that controls the wall's rate
#: (regime figures); the same colours as ``wall_labels.STEP_STYLE``.
STEP_COLOURS = {
    "oxide diffusion": COLOURS["vermilion"],
    "metal diffusion": COLOURS["blue"],
    "metal surface": COLOURS["purple"],
    "oxide surface": COLOURS["green"],
    MIXED_CONTROL: COLOURS["grey_points"],    # not fitted: the marks step back
    "undefined": COLOURS["grey_points"],
}


#: The one colour ramp of a heatmap or a map of a number: white, then sky, then blue.
HEATMAP = LinearSegmentedColormap.from_list("house_blue", ["white", COLOURS["sky"], COLOURS["blue"]])


#: Model level -> line and marker style. Used where colour means the level (level figures).
#: One hue per level; a +L6 (surface kinetics) variant keeps its level's hue and is dashed with
#: square markers.
LEVEL_STYLE = {
    "L1": dict(color=COLOURS["black"], ls="-", marker="o"),
    "L2a": dict(color=COLOURS["orange"], ls="-", marker="o"),
    "L2b": dict(color=COLOURS["blue"], ls="-", marker="o"),
    "L3": dict(color=COLOURS["green"], ls="-", marker="o"),
}


#: Sensitivity-analysis regime (the cluster a sample falls in) -> (colour, marker, name). The colours
#: follow STEP_COLOURS: oxide-limited is vermilion, metal-limited blue, surface-limited green;
#: defect-dominated (L3 only) takes orange, which no limiting step uses.
SA_REGIME_STYLE = {
    "oxide": (COLOURS["vermilion"], "s", "Oxide-limited"),
    "metal": (COLOURS["blue"], "o", "Metal-limited"),
    "surface": (COLOURS["green"], "P", "Surface-limited"),
    "defect": (COLOURS["orange"], "D", "Defect-dominated"),
    # two-sided wall (calculations/two_sided.py): each face has its own oxide and surface
    "oxide_up": (COLOURS["vermilion"], "s", "Upstream-oxide-limited"),
    "oxide_dn": (COLOURS["purple"], "v", "Downstream-oxide-limited"),
    "surface_up": (COLOURS["green"], "P", "Upstream-surface-limited"),
    "surface_dn": (COLOURS["sky"], "X", "Downstream-surface-limited"),
}


def level_style(level):
    """Line and marker style for a level key; '+L6' variants are dashed with squares."""
    if level.endswith("L6") and level[:-2] in LEVEL_STYLE:
        return {**LEVEL_STYLE[level[:-2]], "ls": "--", "marker": "s"}
    return dict(LEVEL_STYLE[level])


_PATH_WORDS = {"intact": "Intact oxide", "pinholes": "Pinholes", "cracks": "Cracks", "oxide GBs": "Oxide GBs",
               NO_DOMINANT_PATH: "No dominant path"}


_STEP_WORDS = {
    "oxide diffusion": "oxide-diffusion controlled", "metal diffusion": "metal-diffusion controlled",
    "oxide surface": "oxide-surface controlled", "metal surface": "metal-surface controlled",
    MIXED_CONTROL: "mixed control", "undefined": "solve failed",
}


MARKER_WORDS = {"o": "circles", "s": "squares", "X": "crosses", "x": "crosses", "P": "plus signs",
                "D": "diamonds", "^": "triangles", "v": "triangles"}


def regime_mark(label):
    """(colour, marker, hollow) for a regime label from wall_labels."""
    _, _, marker, fill = describe(label)
    step = parse(label)[1]
    return STEP_COLOURS.get(step, COLOURS["grey_points"]), marker, fill == "hollow"


def regime_short(label):
    """A short label for the figure: 'Pinholes\\nmetal-surface controlled', 'Oxide-diffusion controlled'."""
    path, step = parse(label)
    if step == MIXED_CONTROL:      # no controlling process, whichever path dominates: one group
        return "Mixed control"
    words = _STEP_WORDS.get(step, step)
    if path:
        return f"{_PATH_WORDS.get(path, path)}\n{words}"
    return words[0].upper() + words[1:]


def regime_long(label):
    """The full regime name, for captions (wall_labels.describe's words)."""
    return describe(label)[0]


is_fitted = fitted


GREY = COLOURS["grey_points"]


#: Fits, theory lines, limits and thresholds: grey dashed, stepping back behind the data.
REF_LINE = dict(color=GREY, lw=2.4, ls=(0, (5, 3)))


def line_kw(level, lw=CURVE_PT, ms=9, markers=True):
    """Keyword arguments for ax.plot of one model level."""
    s = level_style(level)
    kw = dict(color=s["color"], ls=s["ls"], lw=lw, zorder=3 if s["ls"] == "-" else 4)
    if markers:
        kw.update(marker=s["marker"], ms=ms, mfc=s["color"], mec=s["color"], mew=1.2)
    return kw
