# `report_figures` — the report's figure types

The five kinds of figure in the November 2026 permeation report (`reports/permeation-2026-11-30/`),
as package functions in the house style ({doc}`plotting`). Each figure function takes results,
not file paths, and returns a list of `Panel`s for `plotting.output.save_panels`. Literature laws and
measured data come from the caller; the package bundles none.

| Figure | Functions | Ported from (`reports/permeation-2026-11-30/`) |
| --- | --- | --- |
| Regime map: the controlling process over temperature and upstream pressure | `regime_grid`, `regime_map_panels` | `figures/continuum-model/regime-maps/scripts/` (`regime_grid.py`, `fig_regime_map.py`) |
| Sensitivity ranking: Borgonovo δ per regime, two models side by side | `sa_ranking_panels` | `poster/figures/scripts/fig_sa_ranking.py` |
| Metal permeability against published laws | `select_laws`, `arrhenius_fit`, `law_ratios`, `permeability_panels` | `figures/continuum-model/permeability-check/scripts/fig_metal_permeability.py` |
| Flux against pressure for several defect fractions | `regime_marks`, `local_slope`, `defect_pressure_panels` | `figures/continuum-model/pinhole-literature/scripts/fig_pinhole_pressure.py` |
| A measured flux–pressure data set against the model (Röhrig-type check) | `power_law_fit`, `isotherm_fits`, `experiment_check_panels` | `figures/continuum-model/rohrig-check/scripts/fig_rohrig_check.py` |

The regime grid is the one computation the module owns: at each (T, P) it solves the level with the
package's own solver and labels the result with {doc}`wall_labels`, so a map shows exactly what the
solver and the labels give. Every level is on a perfect metal: the report's metal-microstructure
levels became their L3 and L3+L6 equivalents when that layer was removed.

```python
import numpy as np
from calculations.config.model_config import build_simulation_config
from calculations.plotting.output import results_dir, save_panels
from calculations.report_figures import regime_grid, regime_map_panels

SIM = build_simulation_config()
T = np.linspace(*SIM["T_range"], 61)
P = np.logspace(*np.log10(SIM["P_range"]), 61)
save_panels(regime_map_panels(regime_grid(SIM, "L3L6", T, P)), "regime_map_L3L6", results_dir("Report"))
```

```{eval-rst}
.. automodule:: calculations.report_figures
   :members:
   :member-order: bysource
```
