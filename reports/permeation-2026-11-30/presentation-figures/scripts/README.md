# Presentation figures (slides 19–21 of the November 2026 talk)

The figures are drawn at slide size: 260 × 140 mm, for the body of a 16:9 slide. Text is 15–21 pt.
Each writes a PDF and a 600 dpi PNG into `..`. Slides 19 and 21 also write `_notes.txt`, speaker notes with every number, computed by the script.

| Slide | Script | What it shows |
|---|---|---|
| 19 | `slide19_surface_kinetics.py` | Arrhenius plot of the dissociation rate constant k_diss used by the continuum model, with the Incoloy 800 measurements (Esteban et al. 2002). The model values are computed by the continuum code. The borrowed law (Grant et al. 1988, 316 steel) is 1,847 times 316L's own (Guo et al. 2025) at 873 K. |
| 20 | `slide20_handoff.py` | Schematic, no data: which model output feeds which continuum input. Inputs are coloured by the limiting step they control. Solid arrows: calculated, not yet passed. Dashed arrows: next steps, numbered as in the report. |
| 21 | `slide21_barrier.py` | Reduction of the flux by the wall against the pinhole area fraction. Incoloy 802 with 1 µm Cr2O3, 873 K, 10⁻⁷ Pa, both types. The perfect oxide gives 7,534×, and 1% pinholes give 99× in Type 1. |

Rebuild (needs the model repository at tag `report-2026-11-30` and a Python with its dependencies):

```bash
REPO=/path/to/Continuum_H_permeation-report-2026-11-30   # tag report-2026-11-30 (see the top README)
PY=python
LIT=/path/to/Molecular_Dynamics/Ni_hydrogen/models/plots/literature_dissociation.json   # Azeezakinyemi999/Molecular_Dynamics
$PY slide19_surface_kinetics.py $REPO $LIT ../slide19_surface_kinetics
$PY slide20_handoff.py $REPO ../slide20_handoff
PERMEATION_STUDY=$REPO/incoloy802_cr2o3/study_config.py $PY slide21_barrier.py $REPO ../slide21_barrier
```

Notes:
- **Slide 19.**
  - The script asserts that the borrowed metal-surface law is the same for Incoloy 802 and Hastelloy N.
  - It asserts that the oxide-surface law is the same for all three metals.
  - It asserts that the model values equal the Grant and Guo laws in the curated file.
  - The oxide-surface line is dashed throughout, because its measured range is not recorded in the config.
- **Slide 21.** The bare metal of the same model type is the reference for the reduction factor. For Type 2 that is the bare metal with its own surface kinetics.

## Not published here

The rest of the slide pipeline stays with the report, because it carries the talk's own text: `collect_slide_figures.py` (it lists every slide's title), `prepare_deck_assets.py`, `split_speaker_notes.py` and `build_deck.js`, which builds the PowerPoint deck.
