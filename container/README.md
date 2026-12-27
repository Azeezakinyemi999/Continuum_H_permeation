# Hydrogen Permeation Model — Offline Analysis Environment

A self-contained JupyterLab environment for the hydrogen-permeation model.
Everything needed to run the analysis is inside the container image. **No Python
packages are installed, and no internet access is required, at any point.**

Verified to run with networking fully disabled.

---

## What you received

```
Hydrogen_Model_Environment_2.0.0/
├── image/
│   ├── hydrogen-model-2.0.0.tar      the container image
│   └── hydrogen-model-2.0.0.sha256   checksum for the above
├── scripts/
│   ├── verify.sh                     run the two acceptance gates
│   └── start.sh                      launch JupyterLab
├── workspace/                         your working files (see below)
├── requirements.in                    what we deliberately depend on
├── requirements.lock.txt              the exact 106 packages the image installs
├── installed-packages.txt             pip freeze taken from inside the built
│                                      image; identical to the lock apart from
│                                      the lock's two header comment lines, which
│                                      is the evidence the build honoured it
├── docker-image-inspect.json          the built image's metadata (id, layers, user)
├── SHA256SUMS.txt                     a checksum for every other file in the package
├── LICENSE                            MIT
├── Dockerfile                         how the image was built
└── README.md
```

Besides the Python packages, the image holds one system package: Debian's `fonts-texgyre`,
for TeX Gyre Heros, the typeface of every figure the model draws.

## Requirements

- A Docker-compatible container runtime (Docker Engine, Docker Desktop, or
  Podman in Docker-compatible mode) able to run **Linux `amd64`** containers.
- ~3 GB free disk for the loaded image.
- Permission to bind-mount a local directory and to bind a port on `127.0.0.1`.

The container runs as a **non-root** user and needs no elevated privileges.

## First-time setup

**1. Check the archive is intact.** From the package root:

```bash
shasum -a 256 -c image/hydrogen-model-2.0.0.sha256
```
Expect `image/hydrogen-model-2.0.0.tar: OK`. On Linux without `shasum`, use
`sha256sum -c`. If this fails, the transfer was corrupted — do not proceed.

To check every file in the package rather than just the image, run
`shasum -a 256 -c SHA256SUMS.txt` from the package root.

**2. Load the image.**

```bash
docker load -i image/hydrogen-model-2.0.0.tar
docker images hydrogen-model
```

**3. Verify it.**

```bash
./scripts/verify.sh
```
This runs with `--network none` and must end with:

```
VERIFICATION PASSED — hydrogen-model:2.0.0 is the validated environment.
```

It checks two separate things: that all 106 pinned packages are exactly the
validated versions, and that the model still reproduces known reference values
through its real solvers. If either fails, do not use the image for analysis.

## Daily use

```bash
./scripts/start.sh
```

Then **copy the full URL printed in the terminal, including the `?token=...`
part**, into your browser. Without the token the page will not load. The token
is new each time the server starts.

Press `Ctrl-C` in the terminal to stop.

## The workspace

```
workspace/
├── calculations/          the model. Python package; do not rename.
└── Guo_etal_2025/         316L / Cr2O3 (Guo et al. 2025)
```

The 1.4.0 package's `workspace/` also held `Fuerst_et_al_2024/` (Hastelloy N),
`incoloy802_cr2o3/` (Incoloy 802) and `Comparisons/`. Those were archived at tag
`studies-2026-final` of the source repository and do not ship from 2.0.0 on.

The study folder is self-contained and holds twelve notebooks plus its own input file:

```
Guo_etal_2025/
├── study_config.py                     THE INPUT FILE — every number this study runs on
├── Proposal.ipynb                      levels 1, 2a, 2b and 3, self-contained
├── Surface_proposal.ipynb              the same levels with surface kinetics (level 6), self-contained
├── effect-of-pressure.ipynb            flux and apparent permeability vs upstream pressure
├── effect-of-temperature.ipynb         the same vs temperature
├── effect-of-thickness.ipynb           the same vs metal and oxide thickness
├── effect-of-pinholes.ipynb            the same vs oxide pinhole area fraction
├── effect-of-downstream-oxide.ipynb    an oxide on the downstream face too, and the gas on each side
├── sensitivity_regime_L3.ipynb         regime sensitivity analysis, level 3
├── sensitivity_regime_L3L6.ipynb       regime sensitivity incl. surface, level 3L6
├── sensitivity_regime_two_sided.ipynb  regime sensitivity of the two-sided wall
├── regime_parallel_coords_L3.ipynb     visualises sensitivity_regime_L3 output
└── regime_parallel_coords_L3L6.ipynb   visualises sensitivity_regime_L3L6 output
```

A notebook picks up the `study_config.py` in its own folder by virtue of running
there — there is no switch to set. Edit that file and you change that study alone.
To add a study, copy the folder. A script run from anywhere else names its study in
`$PERMEATION_STUDY`.

Anything you put in `workspace/` is visible inside JupyterLab, and anything the
notebooks write appears on your own filesystem. Each notebook writes into a folder
of its own beside it — `Proposal.ipynb` writes `Proposal-results/` — not into a
central output directory. The sensitivity notebooks write their scans into
`sa_results_L3/`, `sa_results/` (level 3L6) and `sa_results_two_sided/`.

### Figures

Every figure is drawn by the package, not by the notebook, and each panel is its own
figure. For every panel a notebook writes `<figure>-<panel>.pdf` (vector), a 600 dpi
`<figure>-<panel>.png`, and a LaTeX caption whose numbers come from that run. Re-running
a notebook removes what the previous run left for the same figure.

### Run order matters

`Proposal.ipynb`, `Surface_proposal.ipynb` and the five `effect-of-*` notebooks are
self-contained — run them in any order. The `effect-of-*` notebooks and
`sensitivity_regime_two_sided.ipynb` ship **without saved outputs**: they open blank
and fill in when run.

Measured inside this image for `Guo_etal_2025` on an 8-core 2019 Intel laptop:
`Surface_proposal` and `Proposal` about 1 minute each, `effect-of-pinholes` 1,
`effect-of-downstream-oxide` 1.5, `effect-of-pressure` 3, `effect-of-temperature` 3, and
`effect-of-thickness` about 10.

The four regime notebooks are a pipeline. The two `regime_parallel_coords*` notebooks
only *plot* results; they read CSVs produced by the sensitivity notebooks and cannot
regenerate them. **No precomputed scan results are shipped** (the two sensitivity
notebooks carry the outputs of their last run in the source repository, for reading,
but not its CSVs), so run the producer first:

```
sensitivity_regime_L3.ipynb    ──>  regime_parallel_coords_L3.ipynb
sensitivity_regime_L3L6.ipynb  ──>  regime_parallel_coords_L3L6.ipynb
```

Running a `parallel_coords` notebook first fails with
`FileNotFoundError: sa_results_L3/master_clusters.csv`. That is expected, not a
fault — run its producer. `sensitivity_regime_two_sided.ipynb` draws its own figures
and needs no second notebook.

The sensitivity notebooks run a large parameter scan and take a while. Once they
have run, their CSVs are cached in `sa_results*/scans/`, and re-running the plots
is fast.

### The study report needs TeX, which the image does not have

`calculations/report.py` gathers a study's notebook outputs into one PDF
(`python -m calculations.report <study>`, run from `workspace/`). It typesets with
`latexmk`, and the image carries no TeX installation, so **inside this container it
stops at the LaTeX source**: it writes `<study>/report/<study>_report.tex`, says
`LaTeX (latexmk) not found`, and prints the `latexmk` command to typeset it on a
machine that has TeX. It also lists each pointer into `docs/` as not found, because
the documentation is not part of this package; those pointers resolve against a full
checkout of the source repository.

## Adding a Python package

Don't `pip install` inside a running container — the change is lost when the
container stops, and it silently breaks the guarantee that `verify.sh` checks.

Instead, tell us what you need. We add it to `requirements.in`, regenerate the
lock, rebuild, re-run both gates, and issue a new version. That is the whole
point of the pinned lock: the environment that produced a result can be
reconstructed exactly.

## Reporting a problem

Please include:

- the output of `./scripts/verify.sh` in full
- `docker --version` and your OS
- `docker image inspect hydrogen-model:2.0.0 --format '{{.Id}} {{.Architecture}}'`
- which notebook and which cell, with the error text

## Version

`hydrogen-model:2.0.0` — Python 3.12, linux/amd64. Cite this tag alongside any
results, so they can be tied back to a known environment.

### Changes since 1.4.0

The Python environment is the same specification: the same 106-package lock as 1.4.0,
and `pip freeze` inside the image returns a file byte-identical to 1.4.0's. The
`Dockerfile` adds one system package, `fonts-texgyre` (see "What you received"). The base
image, `python:3.12-slim`, is the tag's current build: Python 3.12.16 on Debian 13.8,
where 1.4.0 has Python 3.12.14 on Debian 13.6. The lock pins the Python packages, not
the base, which is why each release ships its image rather than only its `Dockerfile`.
The major version changes because the model itself changed: two levels and every
trapping input are gone, so **code and study files written for 1.4.0 fail here**, and
some numbers moved.

**Hydrogen trapping is removed.** Every release up to 1.4.0 computed the metal flux as
D_eff ΔC_L / L, with D_eff the Oriani trap-reduced diffusivity and C_L the lattice
(Sieverts) concentration. That pairing counts trapping twice. At steady state the traps
exchange no net hydrogen, so the flux is D ΔC_L / L whatever their density, binding
energy or saturation; trapping sets the time lag and the inventory, which a
steady-state model does not predict. Gone with it: the trap inputs (`trap_list`),
`lattice_density`, `D_eff_method`, the `enable_trapping` and `enable_gb_as_trap`
switches, the `mode` argument, and 1.4.0's hydrogen-inventory output.

**Levels 4 and 5 are removed.** The metal is a perfect lattice at every level, and the
highest level is a defective oxide on a perfect metal: Level 3, with or without surface
kinetics (L3L6). Grain boundaries in the *oxide* stay, as a Level 3 defect path.
`calculations/defective_metal.py`, `MICROSTRUCTURE`, `enable_gb_enhancement` and every
Level 4 and 5 solver are gone. The regime analysis moves to Level 3:

| 1.4.0 | 2.0.0 |
|---|---|
| `sensitivity_regime_L5.ipynb`, `sa_results_L5/` | `sensitivity_regime_L3.ipynb`, `sa_results_L3/` |
| `sensitivity_regime_L5L6.ipynb` | `sensitivity_regime_L3L6.ipynb` |
| `regime_parallel_coords_L5.ipynb` | `regime_parallel_coords_L3.ipynb` |
| `regime_parallel_coords.ipynb` | `regime_parallel_coords_L3L6.ipynb` |
| `level5_model_wrapper`, `level5L6_model_wrapper` | `level3_model_wrapper`, `level3L6_model_wrapper` |

The renamed wrappers reproduce 1.4.0's Level 5 wrappers run with the grain-boundary
enhancement off, to 1e-12; at the default microstructure that enhancement was about
1.00001×. The last release with Levels 4 and 5 is 1.4.0.

**The Cr2O3 data changed, and the Level 2b numbers moved.** Three corrections to the
oxide entry `Cr2O3_sample4`, all in the direction of a less permeable oxide:

- *Henry and Sieverts forms are separate.* `K_ox_ref` was fitted in Sieverts form
  (mol m⁻³ Pa⁻½), but Model 1 read it as a Henry constant (mol m⁻³ Pa⁻¹), so Model 1's
  oxide was √P too permeable: 316× at 1 bar. Model 1 now reads its own pair,
  `K_ox_henry_ref` and `H_sol_ox_henry`; Model 2 still reads `K_ox_ref` and
  `H_sol_ox`. No measured molecular H₂ solubility in Cr2O3 was found, so the Henry
  constant is an equivalent one, `K_ox_ref / √P_cal` with `P_cal` = 1e5 Pa, marked
  provisional. A study file without the Henry pair raises at import.
- *One sample throughout.* `D_ox_ref` is now Nemanič 2023 Sample 4's diffusivity,
  9.6e-19 m² s⁻¹, as the rest of the entry is, not Sample 3's 7.8e-19.
- *A lower activation energy.* The oxide's permeation activation energy is 160 kJ mol⁻¹,
  from a two-point fit through Nemanič 2023 and Tanaka 2011, not the 234 kJ mol⁻¹ taken
  from Stover 1986. At 873 K the oxide is about 20× less permeable.

Model 2's oxide surface also changed: the dissociation rate on the oxide comes from
Serra and Perujo 1997 (D₂ on 25–30 nm Cr2O3), not from Grant 1988's oxidised 316, which
was 10²–10⁴× faster than surfaces measured on chromium oxides.

Together these move the gate's Level 2b values for Guo at 700 K: the flux falls from
1.302e-7 to 3.240e-10 mol m⁻² s⁻¹, the interface pressure from 6,069 Pa to 0.038 Pa, and
the resistance ratio rises from 7.7 to 1.33e6. Its Level 1 and Level 1L6 values are
unchanged from 1.4.0.

**Regime labels changed.** A label loses its third part (`traps` or `lattice`). Its
second part, the process that controls the rate, is now the one holding more than half
of the *whole wall's* degree of rate control, X_k = ∂ln J / ∂ln k, by one rule in both
models. In 1.4.0 it was the dominant path's own limiting step, which Model 1 found with
the cut-offs R_ox/R_m > 10 and < 0.5. A label quoted from 1.4.0 may not match one from
2.0.0.

**New: a two-sided wall.** `calculations/two_sided.py` solves
gas | face | metal | face | gas, with each face set on its own (an oxide or none, its
thickness, its defects, its surface kinetics) and each side's gas set by its H₂
pressure, in both models. With defects on both faces it reports two bounds: separate
columns (no sideways diffusion in the metal, the lower bound) and a mixed metal (the
upper bound). The new notebooks are `effect-of-downstream-oxide.ipynb` and
`sensitivity_regime_two_sided.ipynb`. The study keys it reads
(`CONDITIONS['L_oxide_downstream']`, `OXIDE_DOWNSTREAM`, `OXIDE_DEFECTS_DOWNSTREAM` and
others) are optional, with defaults that leave the downstream face bare.

**The sensitivity analysis was redesigned.**

- Every positive scale input is sampled log-uniformly; energies and temperature stay
  linear. A linear draw over a pinhole fraction from 1e-5 to 0.1 put 99.9 % of the
  samples above 1e-4.
- Regime fractions are degrees of rate control, X_i = ∂ln J / ∂ln k_i: unit-free, and
  summing to 1.
- PAWN has its own noise floor, from 20 dummy inputs, as δ has. Clusters aim at 5,000
  rows. The indices are regional: they hold for the preset and output selection they
  were computed on.
- θ is analysed as its logit, log10(θ/(1−θ)).
- Scans run in parallel worker processes, with bit-identical results. The scan cache
  carries a version and refuses a scan written by older code, so 1.4.0 CSVs are
  recomputed rather than reused.

**One solver fix.** The interface solver's absolute tolerance (1e-12 Pa) could exceed
the root at very low pressure, and its fallback assumed an oxide-dominated wall. Both
now use the exact quadratic root; in a 6,000-draw scan, 15 rows had been wrong by up to
11.8 decades.

**One plotting style.** `calculations/plotting/` (`style`, `colours`, `axes`,
`captions`, `output`) replaces `house_style.py`, `figures.py` and `research_style.py`.
Code that imports those modules fails with `ModuleNotFoundError`; import each name from
the `calculations.plotting` module that owns it.

**One study ships** (see "The workspace").

**The gate pins Guo only**: eight model values plus the metal and oxide names, against
13 per study for three studies in 1.4.0. Its Level 4 and regime-classification checks
went with Levels 4 and 5 and with trapping.

### Changes since 1.3.0

The environment is the same specification: identical 106-package lock, and `pip
freeze` inside the image returns a file byte-identical to 1.3.0's. The `Dockerfile`
differs only in its opening comment. Every reference value the gate pins, 13 per
study for all three studies, is unchanged from 1.3.0. What changed is the names the
model uses, one solver fix, new studies, and how every figure is drawn.

**Code written for 1.3.0 needs updating.** Four kinds of name changed:

- **The study variable is now `$PERMEATION_STUDY`**, not `$MHI_STUDY`. Notebooks are
  unaffected, since they find their study by running in its folder. A script that
  sets `MHI_STUDY` is not told the name is unknown: the variable is simply not read,
  and the study is looked for in the working directory instead. Run from inside one
  study folder with `MHI_STUDY` pointing at another, it gets the folder's study.
- **Model switches and keys.**

  | 1.3.0 | 1.4.0 |
  |---|---|
  | `include_gb_enhancement` | `enable_gb_enhancement` |
  | `include_gb_trapping` | `enable_gb_as_trap` |
  | `include_trapping` | `enable_trapping` |
  | `METALS[...]['pressure_range']` | `METALS[...]['data_pressure_range']` |

  A study file written for 1.3.0 fails at import with
  `KeyError: 'enable_gb_enhancement'`, so it cannot run on the old names by accident.
  Anywhere else the old names are **silently ignored, not rejected**, because the
  model reads them with a default: `include_trapping=False` passed in a parameter
  dict leaves trapping on and the flux unchanged, and an `include_gb_trapping` key
  left in `MICROSTRUCTURE` is not read, so grain-boundary trapping falls back to its
  default, which is *on*. Rename them in any study file or script you have written.
- **Function arguments.** `thickness=` is now `metal_thickness=` or
  `oxide_thickness=` (or `layer_thickness=` in `fick_flux`), naming the layer it
  means. The wall-discretisation count `n_points=` is now `n_profile_points=`. In
  `permeability.py`, `gamma`, `beta` and `f_gb` are now `crack_thickness_ratio`,
  `gb_diffusivity_ratio` and `f_gb_defect`. An old argument name raises a
  `TypeError`. The dict key `metal_props['thickness']` and `CONDITIONS['n_points']`
  (sweep samples) are unchanged.
- **Plot styling moved into the package.** `PLOT_STYLE`, `COLORS`, `CURVE_STYLES`
  and `apply_style` are gone from `model_config`, and `TEXT_STYLE` from
  `calculations.figures`. The house style lives in `calculations/house_style.py`.

A new check catches the most dangerous half of a rename: a `REGIME_PRESETS` key that
names no parameter in `DEFAULT_PARAMS` now raises a `ValueError`, rather than being
stored and never read — a preset that silently pins nothing.

**One fix that moves numbers, only where 1.3.0 had none.** The surface-coverage
solve searched for a root between 1e-10 and 1 − 1e-10. When dissociation cannot keep
up with transport — very low upstream pressure, high temperature, weak adsorption —
the true coverage lies below 1e-10 (9e-11 at 923 K and 1e-7 Pa on the Fuerst wall),
the search found no root, and Level 6 returned NaN for that point. The search now
reaches 1e-300, so those points solve, and very small coverages are resolved to full
precision rather than to an absolute 2e-12.

**New studies.**

- **Four parameter-sweep notebooks per study** — pressure, temperature, thickness,
  and oxide pinholes — plus `Comparisons/study-comparison.ipynb`, which overlays the
  three studies. The pinhole sweep checks its own result: the paths are uncoupled,
  so the wall passes exactly `J = (1-f) J_i + f J_p`, and the notebook asserts it.
- **Every point is labelled the same way at every level, in both models**: by its
  dominant path (the one carrying more than half the flux) and that path's own
  limiting step, e.g. `pinholes/metal surface`, `intact/oxide diffusion`,
  `metal diffusion/traps`. No flux changes, but labels do: 1.3.0's Model 1 reported
  the intact oxide's limiting step even where pinholes carried the flux. A regime
  label quoted from 1.3.0 may not match one from 1.4.0.

**Removed.** The six Model 2 "Extended Analysis" cells in `Surface_proposal.ipynb`,
one per level, and their seven figures. Each level keeps its core validation figure.

**Figures.** All of them are now drawn in one house style by the package (see
"Figures" above): one figure per panel instead of multi-panel figures, 600 dpi PNG
instead of 450, a LaTeX caption beside each, and curve labels placed next to the
data, with a key below the plot only where a label finds no room.

**Licence.** The package now carries the source repository's MIT `LICENSE`.

### Changes since 1.2.0

The environment is byte-for-byte the same specification -- identical Dockerfile,
identical 106-package lock, and `pip freeze` inside the image returns a file
identical to 1.2.0's. Any result computed under 1.2.0 reproduces here. What changed
is the model and the figures.

- **Grain-boundary enhancement now comes from the metal.** It was interpolated from a
  hardcoded five-point table of austenitic-steel data applied to whatever metal was
  loaded. It is now computed from the active metal's own activation energy,
  `alpha = A exp[(1 - Q_gb/Q_bulk) E_D / RT]` -- the formula the docstring always
  described but nothing implemented. The old table was interpolated with a function
  that CLAMPS outside its range rather than extrapolating, so alpha was constant below
  873.15 K, which is the whole range these studies run in.

  **This moves numbers.** The pinned `micro_D_eff` and `micro_overall_factor` are
  re-measured for all three studies. Flux conclusions are unaffected -- the boundary
  volume fraction is 1.5e-5 at a 100 um grain, so the enhancement is under 0.08%
  either way -- but a result quoted from 1.2.0 is not identical to one quoted here.
  Cite the image tag with any result computed from it.

  `vacancy_concentration()` is removed: it carried its own materials database whose
  lattice site count contradicted the study configuration by 21%, and nothing called
  it.

- **Figures are sharper and the palette is checked.** Saved images go from 300 to 450
  dpi and a vector PDF is written beside every PNG. The inline preview in Jupyter now
  renders at twice the pixel density -- that was the genuinely soft part, since the
  saved files were always 300 dpi. Text is bold throughout, and panel titles are no
  longer set smaller than the axis labels beneath them.

  The curve colours were chosen against a validator rather than by eye, and checked
  per panel, because what has to be separable is what is drawn together. Three of the
  old choices were defects: `cyan` is nearly invisible on white; `crimson` and `red`
  sat on two curves of the same panel that the reader is asked to compare; and the
  trapping and grain-boundary curves, also one panel, were indistinguishable to a
  protanopic reader.

- **A Level 4 figure that could not be saved.** With the weaker enhancement the
  grain-size panel moves the flux by about 0.01%, its logarithmic axis collapsed, and
  three rotated labels forced the saved figure to a canvas over seven thousand inches
  tall. The panel now widens its axis when the data are nearly flat, and the labels
  are anchored to the axes rather than to the data.

- **Hydrogen inventory.** The trapping result now reports the total hydrogen held in
  traps and the wall's total, alongside the per-trap figures it always carried.

1.3.0 deliberately did not include the parameter renames that followed it in the
source repository; 1.4.0 does (see "Changes since 1.3.0").

### Changes since 1.1.0

The environment is unchanged again — same Dockerfile, same 106-package lock — so a
result computed under 1.1.0 runs in the same interpreter here. What changed is the
model, and two of the changes move numbers:

- **There is no `ACTIVE_STUDY` switch any more, and no `calculations/config/studies/`.**
  Each study folder holds its own `study_config.py` — the real input file — and it is
  selected by running in that folder, or by naming one in `$MHI_STUDY` (now
  `$PERMEATION_STUDY`). Running from the workspace root, which belongs to no study, is
  an error rather than a silent default.
- **1.1.0 results will not reproduce under 1.2.0 or later.** Two changes are
  responsible. The operating point in `CONDITIONS` is now the authority for the wall
  being simulated, so the oxide layer is its 1 µm `L_oxide` rather than the 48 nm
  coupon thickness recorded on the material — which drops the Level 5L6 flux about
  threefold and flips that level from metal-limited to oxide-limited. And
  `permeability` is now an *apparent* permeability derived from the flux each level
  actually solved, rather than a harmonic mean of two bulk material constants: a
  factor of 775 at the default operating point, and it no longer reports the same
  value for two levels whose fluxes differ.
- **Figures are written into a folder per notebook**, `<notebook>-results/`, rather
  than beside the notebook.
- **A fourth study shipped** in 1.2.0, `Application/`. It was withdrawn in the 1.2.0
  respin and has not shipped since; it was a delivery copy of `Guo_etal_2025/`.
- **The derived parameter block lives in one place.** It used to be duplicated
  verbatim in every study file; it is now in `calculations/config/model_config.py`,
  so a study file holds only its own data.

Cite the image tag with any result computed from it, which is what makes this
distinction recoverable later.

### Changes since 1.0.1

The environment is byte-for-byte the same specification — identical Dockerfile,
identical 106-package lock, so any result computed under 1.0.1 reproduces here.
What changed is the model and the workspace:

- **Multiple studies, one switch.** `calculations/config/studies/` now holds three
  studies — Incoloy 802 / Cr2O3, Hastelloy N (Fuerst 2024), and 316L (Guo 2025).
  `ACTIVE_STUDY` in `calculations/config/model_config.py` selects one, and every
  module and notebook follows it. Nothing else needs editing.
  *(True of the 1.1.0 image. Superseded in 1.2.0 — see "Changes since 1.1.0" above.)*
- **A study contract.** Selecting a study that is missing a required export now
  fails immediately, naming the study and the missing names, instead of raising
  deep inside an import.
- **Sensitivity draw counts are measured, not cached.** The analysis probes each
  regime preset and sizes the run from the yield it observes, so it stays correct
  when ranges, presets, material or temperature change.
- **`scripts/verify.sh` gate 2 is study-aware.** It holds reference values per
  study and checks the active one. A study with no measured reference set fails
  rather than passing silently.

### Changes since 1.0.0

1.0.0 required `--user "$(id -u):0"`; running it as `--user "$(id -u):$(id -g)"`
— the more natural form — failed with
`PermissionError: [Errno 13] Permission denied: '/home/appuser/.ipython'`.
1.0.1 redirects every per-user state directory (IPython, matplotlib, XDG) to
`/tmp`, so any `uid:gid` works and your files are written with your own group
rather than group 0. `scripts/start.sh` uses the natural form. Nothing about the
scientific environment changed — the 106 locked package versions and every
reference value are identical.
