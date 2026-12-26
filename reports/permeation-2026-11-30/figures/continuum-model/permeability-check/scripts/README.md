# Metal permeabilities: model inputs against published laws

`fig_metal_permeability.py` draws one figure per metal (Hastelloy N, 316L, Incoloy 802) of the
permeability the continuum model uses, Φ = D·K_s, computed by the continuum code itself for each
study's `study_config.py`, against published permeability laws. It also writes
`permeability_check_table.tex`, holding the ratio input/published for each law
at the middle (in 1/T) of that law's own temperature range. The report has these rows written out in its table (Appendix B), so after rerunning
the script copy any new numbers into that table by hand.

- The input is drawn solid over the measured range of the law it was taken from, and dashed where the
  model extrapolates it. That range comes from the source law, not from the metal's
  `temperature_range` in `study_config.py`, because `Fuerst_et_al_2024/study_config.py` carries
  Incoloy 802's [1023, 1223] K there.
- Published laws come from `Ni_hydrogen/models/plots/literature_permeability.json` (the curated file)
  and `literature_extra.json` (this folder). Each is drawn only over its own range and is not corrected
  for isotope. An "(INL 2020)" copy of a study that is also listed from Fuerst et al. 2024 Table 3 is
  drawn once.
- `literature_extra.json` holds the laws not in the curated file:
  - Schmidt et al. 1985, Table 2, Incoloy 802, the source of the model's input.
  - The Incoloy 800 laws behind the JAERI-Tech 2002-090 figure: Röhrig et al. 1975 and Strehlow & Savage 1974 as given in Röhrig's own Table 1 (checked in the original; JAERI's Table 2.1 values are 2% lower); Masui et al. 1979 from JAERI's Table 2.1; and Mori & Nakada 1974, which is kept but not drawn because JAERI suspect an oxide film.

  Each entry records its printed value and the unit conversion. They can be merged into the curated file.

What the check found (2026-11-27):

| Metal | Input taken from | Input against its source | Input against the other laws |
|---|---|---|---|
| Hastelloy N | Fuerst et al. 2024, H2 | 1.03× | 1.00–2.27× |
| 316L | Guo et al. 2025, D2, no isotope correction | 1.00× | 0.03–0.43×: the lowest published law |
| Incoloy 802 | Schmidt et al. 1985, T2, × √3 | 1.73× | 2.18× Schmidt's Incoloy 800 tritium law; 0.19× and 0.27× the Incoloy 800 hydrogen laws (Masui, Röhrig) |

Rebuild (a few seconds; needs the model repository at tag `report-2026-11-30` and a Python with its dependencies):

```bash
REPO=/path/to/Continuum_H_permeation-report-2026-11-30   # tag report-2026-11-30 (see the top README)
LIT=/path/to/Molecular_Dynamics/Ni_hydrogen/models/plots/literature_permeability.json   # Azeezakinyemi999/Molecular_Dynamics
python fig_metal_permeability.py $REPO $LIT literature_extra.json ..
```
