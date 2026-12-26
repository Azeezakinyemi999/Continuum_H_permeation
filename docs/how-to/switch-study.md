# How to switch material study

All material data, operating conditions, microstructure and defect parameters
resolve through a single switch, so exactly one study is active at a time.

## The switch

Edit one line in `calculations/config/model_config.py`:

```python
ACTIVE_STUDY = 'Guo_etal_2025_316L'
```

| Value | System |
|---|---|
| `Guo_etal_2025_316L` | 316L stainless / Cr₂O₃ |
| `fuerst_etal_2024_model_config` | Hastelloy N / Cr₂O₃ |
| `incoloy802_cr2o3` | Incoloy 802 (X40 NiCrAlTi 31/19) / Cr₂O₃ |

Nothing else changes. Every module in `calculations/` imports its data from
`model_config`, which re-exports whichever study is named.

```{important}
**Restart the kernel.** The binding happens at import time — `model_config`
imports the study module and copies its public names into its own namespace, so
`importlib.reload` on a notebook module is not enough. A running kernel will keep
serving the old study's data.
```

## Then validate

Preset yields and sweep ranges were tuned for a specific material and are not
automatically valid for another one. Run:

```python
from calculations.sensitivity import check_against_config
check_against_config()
```

It verifies that every swept parameter has a default, that defaults are finite
and scalar, that each default lies inside its own sweep range, and that the L5
and L5L6 parameter sets agree where they overlap.

## Do not hardcode material keys

The `METALS` keys are deliberately different in each study:

```text
316L_Guo_2025
Hastelloy_N_fuerst_2024
metal_X40_NiCrAlTi_31_19_Incoloy802_Schmidt1985
```

So a notebook containing `METALS['316L_Guo_2025']` breaks the moment you switch.
Resolve the active names instead:

```python
from calculations.config.model_config import build_simulation_config
SIM = build_simulation_config()
SIM['metal_name'], SIM['oxide_name']
```

`OXIDES` is uniform — all three studies hold only `Cr2O3_sample4` — so oxide
lookups are safe either way, but resolving through `build_simulation_config` is
still the supported route.

## Reading a non-active study without switching

The property getters take an explicit registry, so you can read another study's
data without touching `ACTIVE_STUDY`:

```python
import importlib
from calculations.oxide_permeation import get_metal_properties_at_T

other = importlib.import_module(
    'calculations.config.studies.fuerst_etal_2024_model_config')
props = get_metal_properties_at_T('Hastelloy_N_fuerst_2024', 900.0,
                                  metals=other.METALS)
```

This is the supported way to compare studies side by side. Note that it reads
material properties only — the solvers still take their defaults from whichever
study is active.

## When to switch

The active 316L study is oxide-limited at its default operating point at Level 5: the
1 µm Cr₂O₃ layer carries `frac_oxide = 0.59` of the rate control, the defect bypass
`frac_defect = 0.41`, and `PRF ≈ 35`. That rests on Model 1's equivalent Henry constant
for the oxide, matched to the Sieverts-form data at $P_{cal} = 10^5$ Pa, and on the oxide's
160 kJ/mol activation energy (see {doc}`../caveats`).

To make the intact oxide matter more, lower the temperature toward the validated
[473, 773] K window where the oxide is less permeable, or lower `P_upstream`, where a
Henry oxide falls behind a Sieverts metal. A thicker oxide makes the intact path a
better barrier but hands more of the flux to the defects: at the configured 2% defect
area, `frac_defect` already rivals `frac_oxide`. To make it matter less, do the
opposite, or switch to a study whose oxide is not a barrier. See {doc}`../theory/equilibrium-models`
for why the oxide's permeability depends so strongly on which level you are
running.
