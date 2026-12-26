# Pinholes and pressure: the continuum model against the literature

`fig_pinhole_pressure.py` draws the model panels (c, d) of the report figure `fig:pin-lit`: the hydrogen
flux against upstream pressure through a 1 µm Cr2O3 oxide with pinholes on 1 mm of Incoloy 802 at
873 K, for the pinhole fractions in `CONDITIONS['defect_fractions_compare']` (0, 0.1, 1, 10 %), with
the bare metal for reference. Model 1 is Type 1 (Henry/Sieverts, surfaces at equilibrium), model 2
is Type 2 (finite-rate dissociation). Three labels name the limiting step the code itself gives the
point they point to (`calculations/wall_labels.py`) and the local log-log slope there. The script
also writes `<out>_caption.tex` and prints the pressure below which the pinholes carry most of the
flux for each fraction; the numbers in the report paragraph "Comparison with the literature" come
from that output.

Rebuild (a few seconds; needs the model repository at tag `report-2026-11-30` and a Python with its dependencies):

```bash
REPO=/path/to/Continuum_H_permeation-report-2026-11-30   # tag report-2026-11-30 (see the top README)
PY=python
export PERMEATION_STUDY=$REPO/incoloy802_cr2o3/study_config.py
for t in 1 2; do
  $PY fig_pinhole_pressure.py $REPO $t ../model/incoloy802_L3_pinholes_pressure_type$t
done
```

Panels (a, b) are copies, with plain file names, of the crops in the folder above:

| copy in `../literature/` | crop | source |
|---|---|---|
| `strehlow1974_fig2_annotated.pdf` | `strehlow&Savage.pdf` (coloured lines added by the user) | Strehlow & Savage (1974), Nucl. Technol. 22, 127, Fig. 2 (calculated, not measured) |
| `zarchy1979_fig7.pdf` | `Zarchy & Axtmann-1979 .pdf` | Zarchy & Axtmann (1979), J. Nucl. Mater. 79, 110, Fig. 7 (schematic, adapted from Strehlow & Savage) |

Both are reproduced from published papers: fine in an internal report with the citation, but a
publication needs the publishers' permission or a redrawn version.
