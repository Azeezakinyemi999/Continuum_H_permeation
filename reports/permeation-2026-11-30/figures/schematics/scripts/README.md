# Schematics (report Figs 1a, 1b, 2 and 3)

The four schematics of the report are drawn by `draw_schematics.py` in matplotlib, in the house style of the
continuum-model and microkinetic-model figures: `calculations/research_style.py` from the Continuum_H_permeation
repository, TeX Gyre Heros, black text, 2.2 pt black outlines, Okabe-Ito colours, 180 mm wide, a vector PDF
and a 600 dpi PNG. They are schematics: no data and no numbers.

| File | Report figure | Size (mm) |
| --- | --- | --- |
| `Fig1a-Wall-cross-section` | Fig. 1a, the wall and the part each model describes | 180 x 143 |
| `Fig1b-Model-data-flow` | Fig. 1b, what each model passes to the continuum model | 180 x 108 |
| `Fig2-Types-of-continuum-model` | Fig. 2, the Type 1 and Type 2 models | 180 x 164 |
| `Fig3-Defective-oxide-and-metal` | Fig. 3, the defective oxide and the defective metal | 180 x 128 |

Rebuild (a few seconds; needs the model repository at tag `report-2026-11-30` and a Python with its dependencies):

```bash
REPO=/path/to/Continuum_H_permeation-report-2026-11-30   # tag report-2026-11-30 (see the top README)
PY=python
cd figures/schematics/scripts
$PY draw_schematics.py $REPO ..        # writes the four PDFs and PNGs into figures/schematics/
```

The script prints `check_figure clean` for each figure when the style check finds nothing.

## Colours (one meaning each)

- Hydrogen is blue (H2 molecule: two atoms; H atom: one small atom); impurities (CO, H2O, ...) are orange.
  Atoms and molecules have a black rim, as the host atoms do in Figs 4 to 9.
- Gas is a sky-blue tint, oxide a vermilion tint (oxide is vermilion in the regime maps), metal mid grey.
- The models keep the colours of the PowerPoint Fig 1b: microkinetic green `#1D9E75`, atomistic purple
  `#7F77DD`, continuum red `#C00000`.
- The red line in Fig 2 (where H2 dissociates) is `#C00000`, 4 pt.

## What changed from the PowerPoint versions

The PowerPoint versions are kept: `figures/Fig1a-Wall-cross-section.pdf`, `Fig1b-Model-data-flow.pdf`,
`Fig2-Types-of-continuum-model.pdf`, `Fig3-Defective-oxide-and-metal.pdf`, drawn in
a local PowerPoint file, `schematics_editable.pptx` (slides 1, 2, 5 and 6), which is not published.

- Fig 1a: the brackets and model names are in the model colours; the legend shows "H2 molecule" and
  "H atom"; the pinhole label is "Pinhole"; the metal's lines are a "Grain boundary" legend entry.
- Fig 1b: same words; 108 mm tall instead of about 162 mm, so that Figs 1a and 1b fit on one page with the
  caption (with the PowerPoint versions LaTeX warned that Figure 1 was too large for the page by 49.8 pt).
- Fig 2: the red dissociation line is drawn (it had no colour); the oxide constants are
  K_ox^H (Henry's law) and K_ox^S (Sieverts-like law), as in the equations.
- Fig 3: the sub-panels are (i) to (iv) and (i) to (iii), so they don't repeat the (a) and (b) of the two
  main panels; the Traps subtitle is "Hold hydrogen", to fit at the 14 pt minimum.

## Using them in the report

As of 2026-11-29 the report still uses the PowerPoint versions. To switch, point the four
`\includegraphics` lines at `figures/schematics/...` and, for Fig 3, change the labels of the two lists that
describe the sub-panels to (i)-(iv) and (i)-(iii).
