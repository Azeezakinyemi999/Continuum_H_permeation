# How to choose a study, or add one

A study is a folder at the repository root that holds its notebooks and its input file,
`study_config.py`. That file holds the material data, operating conditions,
oxide defects, sweep ranges and presets. Exactly one study is loaded per process.

The repository holds one study: `Guo_etal_2025/`, 316L stainless / Cr₂O₃, with
`STUDY_NAME = 'Guo_etal_2025_316L'`. The Hastelloy N (`Fuerst_et_al_2024/`) and
Incoloy 802 (`incoloy802_cr2o3/`) studies are at tag `studies-2026-final`.

## How the study is chosen

`calculations/config/model_config.py` takes the first of these that is set:

1. `$PERMEATION_STUDY`, a path to a `study_config.py`. A relative path resolves from the
   repository root, not from the working directory. A path that names no file is an error;
   it does not fall back to the folder.
2. A `study_config.py` in the working directory or one of its parents, up to the
   repository root. Outside the repository this step finds nothing.

There is no default. A run from the repository root that names no study raises, and lists
the studies it can see. The choice is printed on stderr at import;
`PERMEATION_STUDY_QUIET=1` silences that line.

```bash
cd Guo_etal_2025 && jupyter lab                                   # the folder's own study
PERMEATION_STUDY=Guo_etal_2025/study_config.py python your_script.py
```

Each notebook calls `assert_study_is_local()` in its first cell. It fails unless the study
came from the `study_config.py` of the working directory itself, not from a parent folder
or `$PERMEATION_STUDY`, so a kernel started in the wrong directory stops instead of
computing another study. Start the kernel in the notebook's own folder.

```{important}
**Restart the kernel after changing study.** The study is bound at import time:
`model_config` loads the file and copies its names into its own namespace, so
`importlib.reload` on a notebook module is not enough. A running kernel keeps serving the
old study's data.
```

## Add a study

The full recipe is in the docstring of `calculations/config/__init__.py`. In short:

1. Copy `Guo_etal_2025/` to a new folder at the repository root, notebooks included.
2. Edit its `study_config.py`: `METALS`, `OXIDES`, `CONDITIONS`, `OXIDE_DEFECTS`,
   and the sensitivity ranges and presets if they should differ.
3. Set `STUDY_NAME` to a name of its own. It labels figures and CSVs and selects the
   reference set in `container/model_smoke_test.py`.
4. Validate it (next section), and add a reference set for it to the gate.

## Then validate

Preset yields and sweep ranges were tuned for a specific material and are not
automatically valid for another one. Run:

```python
from calculations.sensitivity import check_against_config
check_against_config()
```

It verifies that every swept parameter has a default, that defaults are finite
and scalar, that each default lies inside its own sweep range, and that the L3
and L3L6 parameter sets agree where they overlap.

## Do not hardcode material keys

Each study names its own `METALS` keys; the 316L study's is `316L_Guo_2025`. A notebook
containing `METALS['316L_Guo_2025']` breaks in any other study. Resolve the active names
instead:

```python
from calculations.config.model_config import build_simulation_config
SIM = build_simulation_config()
SIM['metal_name'], SIM['oxide_name']
```

The 316L study holds one oxide, `Cr2O3_sample4`, but a new study need not, so resolve the
oxide through `build_simulation_config` too.

## Reading another study without making it active

`load_study` reads a study file without changing the active one, and the property getters
take an explicit registry:

```python
from calculations.config.model_config import load_study
from calculations.oxide_permeation import get_metal_properties_at_T

other = load_study('my_study/study_config.py')
props = get_metal_properties_at_T(sorted(other.METALS)[0], 900.0,
                                  metals=other.METALS)
```

This reads material properties only. The solvers still take their defaults from the
active study.

## When another study helps

The active 316L study is oxide-limited at its default operating point at Level 3: the
1 µm Cr₂O₃ layer carries `frac_oxide = 0.59` of the rate control, the defect bypass
`frac_defect = 0.41`, and `PRF ≈ 35`. That rests on Model 1's equivalent Henry constant
for the oxide, matched to the Sieverts-form data at $P_{cal} = 10^5$ Pa, and on the oxide's
160 kJ/mol activation energy (see {doc}`../caveats`).

To make the intact oxide a better barrier, lower the temperature toward the validated
[473, 773] K window where the oxide is less permeable, lower `P_upstream`, where a
Henry oxide falls behind a Sieverts metal, or thicken the oxide. Each of these hands
more of the flux to the defects: at the configured 2% defect area `frac_defect` already
rivals `frac_oxide`, and at 773 K, or at 10³ Pa upstream, Level 3 labels the wall
`defect` (`frac_defect` = 0.78 and 0.86). To make it matter less, do the
opposite, or make a study whose oxide is not a barrier. See {doc}`../theory/equilibrium-models`
for why the oxide's permeability depends so strongly on which level you are
running.
