# Regime maps (continuum model)

Each map colours every (temperature, upstream pressure) point by the step that limits the hydrogen
flux, using the label the continuum code itself gives that point (`calculations/wall_labels.py` in
the Continuum_H_permeation repository). Hatching marks points where a defect path (pinholes) carries more
than half the flux; black lines are flux contours, one every three decades.

Rebuild (about 30 s per alloy; needs the model repository at tag `report-2026-11-30` and a Python with its dependencies):

```bash
REPO=/path/to/Continuum_H_permeation-report-2026-11-30   # tag report-2026-11-30 (see the top README)
PY=python
for pair in incoloy802_cr2o3:incoloy802 Fuerst_et_al_2024:hastelloyN Guo_etal_2025:ss316L; do
  export PERMEATION_STUDY=$REPO/${pair%%:*}/study_config.py; M=${pair##*:}
  for L in L1 L1L6 L2b L2bL6 L3 L3L6; do
    $PY regime_grid.py $REPO $L 141 141 grid_${M}_$L.csv        # the grid: flux and label at each point
    $PY fig_regime_map.py $REPO grid_${M}_$L.csv $L ../$M/${L}_regime_map   # PDF, 600 dpi PNG, caption
  done
done
```

`regime_grid.py` calls the solvers exactly as `solve()` and `solve_m2()` in
`incoloy802_cr2o3/effect-of-temperature.ipynb` do. Points where a solver fails are recorded as
"not converged" and drawn as a black cross on a white cell.
