# Getting started

## What the model computes

Given a wall — a structural alloy with an oxide layer on its upstream face — and
an operating point (temperature, upstream and downstream hydrogen pressure), the
model returns the steady-state hydrogen flux through that wall, together with a
breakdown of **where the resistance to that flux actually sits**.

That breakdown is the point. A flux on its own is hard to act on; knowing that,
say, 94% of the resistance is in the metal and 0.04% in the oxide tells you that
improving the coating is wasted effort at that operating point.

## Install

```bash
conda activate mace_env          # or any Python >= 3.9 environment
pip install -e .                 # from the repository root
```

The editable install is what makes `from calculations... import ...` resolve from
any working directory. Dependency bounds are deliberately ranges rather than
pins, so this resolves to a no-op in an environment that already has numpy,
scipy, pandas, matplotlib and SALib. Exact pins for the reproducible container
live in `container/requirements.lock.txt`.

## The model hierarchy

Each level adds one physical effect to the one before it. The levels are
cumulative, not alternatives. The metal is a perfect lattice at every level: hydrogen
crosses it by lattice diffusion alone.

| Level | Adds | Chapter |
|---|---|---|
| 1 | Bulk metal: Fickian diffusion with Sieverts' law boundaries | Level 1 |
| 2a | A perfect oxide layer, treated as molecular (Henry's law) transport | Level 2 |
| 2b | Oxide and metal in series, coupled through an interface pressure | Level 2 |
| 3 | Defects short-circuiting the oxide — pinholes, cracks, oxide grain boundaries | Level 3 |
| 6 | Finite-rate surface dissociation, with Langmuir coverage | Level 6 |

Level 6 composes with the others rather than sitting on top of them, so you will
see combinations written `L1L6`, `L2aL6`, `L2bL6` and `L3L6`. Level 3 — a defective
oxide on a perfect metal — is the highest level, and `L3L6`, the same wall with surface
kinetics, is the most complete configuration. Levels 1, 2a, 2b and 3 make up Model 1;
their four L6 counterparts make up Model 2 ({doc}`theory/two-models`).

## First run

The one-call entry point is the Level 3 wrapper, which assembles the whole wall
from the active study's configuration:

```python
import warnings
warnings.simplefilter("ignore")

from calculations.config.model_config import ACTIVE_STUDY, DEFAULT_PARAMS_LEVEL3
from calculations.sensitivity import level3_model_wrapper

print(ACTIVE_STUDY)
r = level3_model_wrapper(DEFAULT_PARAMS_LEVEL3)
for k in ("flux", "regime", "PRF", "frac_oxide", "frac_metal", "frac_defect"):
    print(f"{k:<12} {r[k]}")
```

For the active study this prints:

```text
Guo_etal_2025_316L
flux         1.243200...e-07
regime       oxide
PRF          34.81014...
frac_oxide   0.592730...
frac_metal   0.000358...
frac_defect  0.406911...
```

Read that as: 0.12 µmol/m²/s of hydrogen crosses the wall; the oxide carries 59%
of the rate control and the defect bypass 41%, leaving the metal almost none; and the
coating reduces the flux by a factor of 35. L3L6,
which dissociates at the gas/oxide surface and sends atomic H through the oxide, is
oxide-limited at the same operating point too. The agreement is partly built in:
Level 3's oxide constant is an *equivalent* Henry constant, matched to the
Sieverts-form data at $P_{cal} = 10^5$ Pa, the pressure the data were taken at (see {doc}`caveats`). See
{doc}`theory/equilibrium-models`.

## Read these caveats before trusting a number

Three behaviours will mislead you if you meet them without warning. None is a bug;
all are consequences of how the model is defined, and each is written up in
{doc}`caveats`:

- **Level 3 and L3L6 are different models, even where they agree.** Level 3
  sends intact H₂ through the oxide under Henry's law; the Level 6 family dissociates
  at the surface and sends atomic H under Sieverts. Both are oxide-limited at the
  default point, but only because Level 3's oxide constant is matched to the Sieverts
  data at 1 bar; at other pressures they part. Do not carry a conclusion from one
  model to the other.
- **Both materials are extrapolated at the default operating point**, and the
  sensitivity analysis extrapolates much further — with the canonical wrappers
  silent about it.
- **`PRF` is `nan` from the L3L6 wrapper**, though it is finite from Level 3.

```{note}
An earlier version of this page carried a fourth warning: that `permeability` was
a harmonic mean of the two bulk permeabilities, disagreeing with `flux` by
construction, to be treated as a bulk material property only. That was an accurate
description of the old metric — a material-constant formula applied to a composite
wall. It no longer describes what is computed; see {doc}`theory/permeability`.
```

## Which material system is active

A study is a folder with its own `study_config.py`, and exactly one is active per
process: the one in the folder you run from, or the one `$PERMEATION_STUDY` names.

| Study | System |
|---|---|
| `Guo_etal_2025_316L` | 316L stainless / Cr₂O₃ |

The Hastelloy N and Incoloy 802 studies are at tag `studies-2026-final`. To choose a study,
add one and validate it, see {doc}`how-to/switch-study`.

## Where to go next

{doc}`theory/foundations` starts the physics from chemical potential and builds
to the driving force the code actually uses. If you would rather see the wall
assembled first and the thermodynamics second, the level chapters stand on their
own.
