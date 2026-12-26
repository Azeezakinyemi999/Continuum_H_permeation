# Figure scripts of the November 2026 permeation report

These scripts drew the data figures and schematics of the report of 30 November 2026 on hydrogen
permeation through oxide-protected alloys, of the five posters made from it in December 2026, and of
slides 19 to 21 of its talk. They are kept here as a record of how each figure was made. They are not
part of the model package, and release archives leave them out (see `.gitattributes`).

The report, the text of the posters and the talk, and some of the figures' inputs are not public. The
section *Inputs that are not in this repository* lists them.

## Layout

The folders are laid out as in the report's own folder, so a script finds another script, or its
output folder, by the same relative path. Each folder's `README.md` says what its scripts draw and how
to run them. The scripts write their figures next to the scripts' folder, where `.gitignore` keeps
them out of git.

| Folder | Scripts | What they draw |
| --- | --- | --- |
| `figures/continuum-model/regime-maps/scripts/` | `regime_grid.py`, `fig_regime_map.py` | the regime maps; `fig_regime_map.py` also drew the maps in the report's `recommended-inputs/` |
| `figures/continuum-model/permeability-check/scripts/` | `fig_metal_permeability.py`, with `literature_extra.json` | each metal's permeability input against published laws |
| `figures/continuum-model/pinhole-literature/scripts/` | `fig_pinhole_pressure.py` | flux against pressure with pinholes, the model panels |
| `figures/continuum-model/rohrig-check/scripts/` | `digitise_rohrig1975.py`, `fig_rohrig_check.py` | the model against Röhrig et al. (1975) |
| `figures/schematics/scripts/` | `draw_schematics.py` | the four schematics, Figs 1a, 1b, 2 and 3 |
| `presentation-figures/scripts/` | `slide19_surface_kinetics.py`, `slide20_handoff.py`, `slide21_barrier.py` | slides 19 to 21 |
| `poster/figures/scripts/` | `fig_sa_ranking.py`, `fig_sketch_slopes.py` | Poster 2: C10a to C10d, C13 |
| | `fig_hub_type2_strip.py`, `crop_hub_flux.py`, `fig_hub_sa.py`, `fig_hub_slowdown.py` | Poster 5: H2, H3, H7, H9 |
| | `fig_microkinetic_poster.py` | Poster 4: M6, M7, M8 |
| `poster/build/` | `collect_poster_assets.py`, `locate_operating_point.py`, `render_with_powerpoint.sh` | gathers the posters' figures at print size; finds a point on a map; renders a poster to PDF with PowerPoint (macOS) |

## The model code they ran on

Every continuum script ran on tag `report-2026-11-30` (commit `99da1ef`) of this repository. Later
commits changed the numbers, and the study folders they read were archived after tag
`studies-2026-final`, so check that tag out beside your clone and pass its folder as the repository
argument:

```bash
git clone https://github.com/Azeezakinyemi999/Continuum_H_permeation.git
cd Continuum_H_permeation
git worktree add ../Continuum_H_permeation-report-2026-11-30 report-2026-11-30
```

The scripts need numpy, scipy, matplotlib, pandas and Pillow. `crop_hub_flux.py` and the
`poster/build/` scripts also need `pdfinfo`, `pdftoppm` (poppler) and `pdfcrop` (TeX Live).

## Checked on 2026-12-26

Every figure below was redrawn from tag `report-2026-11-30` and compared with the copy in the report.
The PNGs matched pixel for pixel, and the captions and tables matched byte for byte.

- **Regime maps:** Incoloy 802, Type 2 with defects (`L3L6`).
- **Report figures:** the permeability check (three metals and its table), the pinhole panels (Type 1
  and Type 2), the Röhrig check (four figures and its table), and the four schematics.
- **Slides:** 19, 20 and 21, and the notes that 19 and 21 write.
- **Posters:** C10a to C10d, C13, H2, H7, H9, and M6 to M8.

The software was Python 3.10, matplotlib 3.10.3, numpy 1.26.4, scipy 1.15.2 and pandas 2.3.1. For
`fig_hub_slowdown.py` and `fig_microkinetic_poster.py` it was Python 3.11, matplotlib 3.10.9 and
pandas 3.0.3.

`crop_hub_flux.py` and the `poster/build/` scripts were not rerun: they read the report's own figure
files.

## Inputs that are not in this repository

- **Sensitivity tables:** `fig_sa_ranking.py` and `fig_hub_sa.py` read two tables, both named
  `compare_delta_flux_T1073.csv`. They come from `incoloy802_cr2o3/sa_results_L5/` (Type 1) and
  `incoloy802_cr2o3/sa_results/` (Type 2), from the scan of 2026-10-06. Git never held them. They are
  in `incoloy802_cr2o3-studies-2026-final.zip`, the archive of the 2026 study folders.
- **Microkinetic code and run:** `fig_hub_slowdown.py` and `fig_microkinetic_poster.py` need two
  folders from
  [Hydrogen-Surface-kinetics](https://github.com/Azeezakinyemi999/Hydrogen-Surface-kinetics):
  `paper_figures/` (`paper_style.py`, `fig_arrhenius.py`, `research_style.py`) and the run
  `runs/Ni_library_1/`. Neither is committed there yet.
- **Literature files:** `fig_metal_permeability.py` and `slide19_surface_kinetics.py` read
  `Ni_hydrogen/models/plots/literature_permeability.json` and `literature_dissociation.json`. They are
  in [Molecular_Dynamics](https://github.com/Azeezakinyemi999/Molecular_Dynamics), at commit `56c5912`
  (branch `plots/research-style`). Those committed copies give the same figures.
- **Röhrig et al. (1975):**
  - `digitise_rohrig1975.py` reads the paper's PDF, which is not included.
  - `fig_rohrig_check.py` reads the digitised points the first script writes.
- **The report's figure files:** `crop_hub_flux.py` and `collect_poster_assets.py` read them, so they
  run only with this tree laid over the report folder.
- **Kept with the report:** the builders that place the figures on the posters and slides together
  with their text (`build_posters.js`, `build_deck.js`, `collect_slide_figures.py` and the speaker-note
  tools).
