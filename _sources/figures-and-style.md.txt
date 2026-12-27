# Figures and style

Every figure the package draws has one look, set in one place: `calculations/plotting/`.
A notebook computes its data and hands it to a plot function. The function returns its
panels, and `save_panels` writes each one. No notebook, study file or script sets a font size,
an rcParams value or a colour of its own. Two tests hold this:

- `tests/test_plot_style.py` reads every `.py` file and notebook outside `calculations/plotting/`
  and `tests/` (and `reports/`, which is pinned to its tag). It fails on rcParams, a style sheet,
  a title in the plot, a hard-coded text size, matplotlib's default colours, or a colour written
  out: a hex code, a named colour other than black, white or none, a colour in a format string
  (`"r--"`), or a colour map by name (`"viridis"`). It reads the code as text, so a colour that
  code builds for itself in a variable is beyond it; that is left to review;
- `tests/test_figure_functions.py` draws every public figure function on small data. Each figure
  must be 180 mm wide and `plotting.output.figure_problems` must find nothing: that is
  `plotting.style.check_figure`, plus every data point inside the axes (a key below the plot is
  allowed where labels did not fit). The test also finds, from the code, every module of
  `calculations` that draws, so a new one cannot go unchecked.

The rules come from the figure the user approved on 2026-11-06 and from the choices made while
redrawing every figure in November 2026. This page is where the repository keeps them.

## The numbers

| Item | Value | Name in `plotting.style` |
| --- | --- | --- |
| Width | 180 mm (a double-column figure), drawn at final size; panels are 180 × 128 mm | `FIGSIZE`, `MM` |
| Typeface | TeX Gyre Heros, else Helvetica, else Arial; Nimbus Sans where none is installed; math in the same face | `FONT_CHOICES`, `FALLBACK_FACE` |
| Tick labels | 17 pt | `TICK_PT` |
| Axis titles | 20 pt | `LABEL_PT` |
| Labels inside the plot | 16 pt, bold | `ANNOT_PT` |
| Smallest text allowed | 14 pt | `MIN_TEXT_PT` |
| Frame and major ticks | 2.2 pt black, ticks inside on all four sides | `FRAME_PT` |
| Curves | 3 pt; 4 pt for outlines and for three curves or fewer | `CURVE_PT`, `OUTLINE_PT` |
| Text | black, all of it | |
| Background, grid | white; no grid | |
| Output | vector PDF with the font embedded (text stays text), and a 600 dpi PNG | |

A narrower figure keeps these sizes and uses fewer ticks, shorter labels or fewer panels.
A multi-panel figure is drawn as one figure per panel.

## What each colour means

Colours are the Okabe-Ito hues at full strength, which colour-blind readers can tell apart.
Each keeps one meaning in every figure. Colour is never the only difference: a line style,
marker or hatch tells the same series apart in greyscale.

**The controlling process** (`plotting.colours.STEP_COLOURS`), in regime figures:

| Process | Colour |
| --- | --- |
| Oxide diffusion | vermilion `#D55E00` |
| Metal diffusion | blue `#0072B2` |
| Metal surface (dissociation on the bare metal) | purple `#B4508C` |
| Oxide surface (dissociation on the oxide) | green `#009E73` |
| Mixed control, or a failed solve | grey `#5A5A5A`, marks only; the label is black |

Marker shape is the process too, and a hollow marker means a defect path carries most of the
flux (`wall_labels.describe`).

**The model level** (`plotting.colours.LEVEL_STYLE`), in level figures:

| Level | Colour |
| --- | --- |
| L1, a perfect metal | black |
| L2a, a perfect oxide | orange |
| L2b, a perfect oxide on a perfect metal | blue |
| L3, a defective oxide on a perfect metal | green |
| any level +L6 (surface kinetics) | its level's colour, dashed, square markers |

**The sensitivity-analysis regime** (`plotting.colours.SA_REGIME_STYLE`) follows the processes:
oxide-limited vermilion, metal-limited blue, surface-limited green, and defect-dominated
orange, which no process uses. On the two-sided wall the downstream oxide is purple and the
downstream surface sky blue.

The process and level maps share hues (blue is metal diffusion and L2b), so one figure never
uses both. Fits, theory lines, limits and thresholds are grey dashed lines that step back
(`plotting.colours.REF_LINE`). Conditions (temperatures, defect types) are black, told apart
by marker and line style.

## Labels and axes

- Each series is labelled next to its data, in its colour, in bold. Where labels find no free
  space, a frameless key goes below the plot (`plotting.axes.labels_or_key`). Labels for groups
  that share a colour carry a marker sample.
- Fitted values (activation energies and pre-factors, exponents, slopes, R², crossovers) sit on
  the second line of each label.
- No titles inside a figure: the caption carries the title.
- Units go in parentheses: "Upstream pressure (Pa)". A log axis shows plain numbers when every
  label lies between 0.001 and 10,000 and the axis spans six decades or fewer; otherwise powers of
  ten. One under two decades ticks at 1, 2 and 5 times a power of ten. An area fraction's ticks
  stop at 1.
- A Celsius axis on top of a 1000/T axis never lets two labels touch.
- Every point that matters is inside the axes; `save_panels` reports any that are not.
- A parameter that is a reference value in the code (`D_ref`, `K_s_ref`, `D_ox_ref`, `K_ox_ref`,
  `k_diss_ref`, `K_eq_ref`, ...) is written with a "ref" subscript, never "0".
- Points with no single controlling process form one "Mixed" group.

## Choices for particular figures

- Pressure figures of the flux carry grey slope-1 and slope-½ guides, labelled, through the
  middle point of the middle curve.
- `Proposal` and `Surface_proposal` panels show the notebook's own check on the figure, as short
  lines in a clear corner: slope or energy against the expected value, R², limit-check errors. A
  failed check is stated as failed.
- Heatmaps and maps of a number shade from white through sky to blue (`plotting.colours.HEATMAP`,
  the one ramp). In a sensitivity heatmap the large number in a cell is δ over the column's
  maximum, and the corner number the raw δ.
- No noise floor is drawn on a figure of results: no hatching, no floor line, no floor in a
  caption. The documentation's diagrams of how the sensitivity analysis works (figures 18 to 20)
  are the exception: they draw the floor to explain it, with no numbers on them.
- Sample counts go in the box-plot captions, not in a figure of their own.
- Curves that are conditions (upstream pressures, which faces carry oxide) are named at whichever
  end they are further apart; where they crowd at both ends, they get a key below the plot
  instead (`two_sided_figures`).

## Interactive pages

The parallel-coordinates pages (`sensitivity.parallel_coordinates_samples` and
`parallel_coordinates_sensitivity`) are plotly, not matplotlib. They take the same face, black
text, white page and regime colours from `plotting.style.plotly_template` and
`plotting.style.plotly_font`. Plotly sizes text in CSS pixels; the pages use the same numbers
(17 for numbers on an axis, 20 for axis names). A continuous colour on their lines runs from sky
blue through blue to black (`plotting.style.PLOTLY_SEQUENTIAL`), with no white end that would hide
a line. A page keeps a title at the top, because it has no caption.

## Diagrams

Schematics (the wall, the two models, the sensitivity pipeline) are drawn like plots: 180 mm wide
at final size, the same face, black text and outlines, no text under 14 pt. Their sizes, fills and
arrow heads are the last section of `plotting/style.py` (`DIAGRAM_PT`, `DIAGRAM_FILLS`, `tint`);
`docs/figures/diagram.py` draws with them. A region is filled with what it is made of: gas light
blue, oxide light vermilion, metal grey. In a diagram, blue marks hydrogen atoms and molecules and
orange other gases; a line for a process keeps its colour from the data figures (green where H₂
splits on the oxide, purple where it splits on the metal). A documentation figure may stack two
panels in one SVG, since a page embeds it as one image.

## Captions

Each panel is written with `<figure>-<panel>_caption.tex`, a LaTeX figure environment headed
"Do not edit the numbers by hand". Every number in it is formatted by code from the run
(`plotting.captions`).
