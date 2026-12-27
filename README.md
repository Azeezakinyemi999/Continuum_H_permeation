# Hierarchical Hydrogen Permeation Model

Analytical model for hydrogen permeation through oxide-coated structural alloys, built as a hierarchy of increasing physical complexity: Levels 1–3, each with or without Level 6 surface kinetics. Every level is steady-state and closed-form — there is no time axis; see [STEADY_STATE.md](STEADY_STATE.md) for why that is sufficient and what would break the argument.

One material system is configured: 316L with a Cr₂O₃ scale, in `Guo_etal_2025/`. A study is a folder, and exactly one is loaded per process, decided by which folder you run in — see [Configuration](#configuration). The Hastelloy N and Incoloy 802 studies were archived — see [Archived studies](#archived-studies).

Development happens at [comocheng/Continuum_H_permeation](https://github.com/comocheng/Continuum_H_permeation); open pull requests there. [Azeezakinyemi999/Continuum_H_permeation](https://github.com/Azeezakinyemi999/Continuum_H_permeation) carries the tagged releases and their Zenodo archive, and the scripts that draw the report and poster figures. It takes in comocheng's `main` by merge, so its own `main` also holds commits that are not here.

---

## Model Hierarchy

```text
Model 1 — H2 dissociates instantly where it reaches the metal (at the oxide/metal interface
          when there is an oxide); the oxide carries intact H2 (Henry's law)
  Level 1  — Perfect metal: atomic H dissolves (Sieverts) and diffuses through the lattice
  Level 2a — Perfect oxide alone: H2 dissolves (Henry) and diffuses through the oxide
  Level 2b — Perfect oxide on a perfect metal, in series
  Level 3  — Defective oxide on a perfect metal: pinholes, cracks and oxide grain
             boundaries in parallel with the intact oxide

Model 2 — the same walls with Level 6 surface kinetics: H2 dissociates on the gas-facing
          surface at a finite rate (Langmuir coverage), and the oxide carries atomic H
          (Sieverts' law)
  L1L6, L2aL6, L2bL6, L3L6
```

The metal is a perfect lattice at every level. In this repository's model Levels 4 and 5
(grain-boundary fast paths in the metal, and their combination with a defective oxide) are
removed, so the highest level is a defective oxide on a perfect metal (L3, L3L6). The last
release with Levels 4 and 5 is [v1.4.0](https://github.com/Azeezakinyemi999/Continuum_H_permeation/releases/tag/v1.4.0).

---

## Quick Start

```bash
conda activate mace_env          # or any Python >= 3.9 environment
pip install -e .                 # makes `import calculations` work from anywhere
```

The editable install is what lets the notebooks and scripts resolve
`from calculations.config.model_config import ...` without a `sys.path` hack.
Dependency bounds are in [pyproject.toml](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/pyproject.toml); exact pins for the
reproducible container live in `container/requirements.lock.txt`.

Entry points are the six notebooks each study folder carries; `Guo_etal_2025/` is the 316L / Cr2O3 study used by the tests, the docs build and the container's smoke-test gate:

| Notebook | What it does |
|---|---|
| `Proposal.ipynb` | Main walkthrough — Levels 1, 2a, 2b and 3 (bulk metal, oxide, defective oxide) |
| `Surface_proposal.ipynb` | The same levels with Level 6 surface kinetics: L1L6, L2aL6, L2bL6, L3L6 (dissociation, Langmuir coverage) |
| `sensitivity_regime_L3L6.ipynb` | Regime-stratified SA, Level 3L6 — regimes surface / oxide / metal |
| `sensitivity_regime_L3.ipynb` | Regime-stratified SA, Level 3 — regimes oxide / metal / defect |
| `regime_parallel_coords_L3L6.ipynb` | Parallel-coordinates views of the L3L6 regime clusters |
| `regime_parallel_coords_L3.ipynb` | Same, for the Level 3 clusters |

`Guo_etal_2025/` holds these six notebooks as run against its study, with outputs
committed, and the `study_config.py` they run on.

The study folder also carries four **parameter sweeps**, which run every level
of both models over one parameter and fit the result per regime:

| Notebook | What it does |
|---|---|
| `effect-of-temperature.ipynb` | $T$ over `T_range`: Arrhenius $E_a$ per regime; the single fit over every temperature in the table only |
| `effect-of-pressure.ipynb` | $P_{up}$ over `P_range`: $J \propto P^n$ per regime, and the **net $n$** of the whole range, $\Delta\ln J/\Delta\ln P$ between its ends (the average local exponent, not a fitted line), in the table only |
| `effect-of-thickness.ipynb` | oxide, metal and whole-wall thickness, one figure per swept layer: $J \propto L^m$ per regime |
| `effect-of-pinholes.ipynb` | pinhole area fraction: $J \propto f^n$ per regime, the PRF and the fraction $f_{1/2}$ at which pinholes carry half the flux |

How to read them, and how a regime $n$ differs from the net $n$:
[`docs/how-to/parameter-sweeps.md`](docs/how-to/parameter-sweeps.md).

Every notebook writes its figures into one folder beside it, named after it —
`Proposal.ipynb` → `Proposal-results/`, and so on — created by
`calculations.plotting.output.results_dir()` relative to the working directory. Both the
figures and the folders are gitignored; re-running the notebook regenerates them.

The sensitivity notebooks additionally write scan CSVs into `sa_results*/` (`sa_results_L3/`
for Level 3, `sa_results/` for Level 3L6), which is also gitignored — the parallel-coordinates notebooks read those files and cannot
regenerate them, so run the SA notebooks first.

### The study report

One PDF per study, built from those folders — no notebook is run to make it:

```bash
python -m calculations.report Guo_etal_2025                  # -> Guo_etal_2025/report/Guo_etal_2025_report.pdf
python -m calculations.report Guo_etal_2025 --tex-only       # no LaTeX on this machine: keep the .tex
python -m calculations.report Guo_etal_2025 --run-notebooks  # run every notebook first, in dependency order
```

It opens with a run summary: the operating point, every level evaluated there
(`calculations.report_data`, run first in its own process because the model binds
one study per process), what `check_against_config()` and the model warned about,
and which results folders are older than `study_config.py` or the last commit to
`calculations/`. Then one section per notebook in the order of the hierarchy — goal,
**where in `docs/` to read more**, key numbers, tables, figures and how to read them —
and appendices with the results folders, the study's `study_config.py`, and a map of
the documentation pages used. `--run-notebooks` writes the executed copies to
`report/executed/`, so the committed notebooks are not rewritten. The wording is in
`calculations/report_text.py`; a renamed docs page or heading fails
`tests/test_report.py`. Needs LaTeX (`latexmk`, `pdflatex`).

### Figures

Every figure the notebooks write is drawn by the package in one house style
(`calculations/plotting/`): each panel is its own figure, 180 mm wide at final size, with a
thick black frame, 17/20 pt black text (TeX Gyre Heros, or Nimbus Sans where TeX is missing), no
titles or grids, each series labelled next to its data in its colour (a key below the plot only
where the labels find no free space) and fitted values (E_a and pre-factors, exponents, slopes,
R²) on the second line of each label. Colours keep one meaning in every figure: a model level
its level hue (L1 black, L2a orange, L2b blue, L3 green; a +L6 level keeps its hue, dashed with
squares), a limiting step its step hue (oxide diffusion vermillion,
metal diffusion blue, metal surface purple, oxide surface green, mixed grey); fits, limits and
thresholds are grey dashed lines.

A notebook computes its data and hands it to a plot function, which returns the panels;
`calculations.plotting.output.save_panels` writes each one into the notebook's results folder as
`<figure>-<panel>.pdf`, a 600 dpi `.png` and `<figure>-<panel>_caption.tex`, a LaTeX caption
whose numbers come from the run, and removes what an earlier run left for that figure.

| Module | Draws |
| --- | --- |
| `calculations/level_figures.py` | `Proposal`: Levels 1, 2a, 2b and 3 |
| `calculations/surface_figures.py` | `Surface_proposal`: the surface-kinetics (+L6) levels |
| `calculations/sweep_figures.py` | the four single-wall `effect-of-*` notebooks |
| `calculations/two_sided_figures.py` | `effect-of-downstream-oxide`: the two-sided wall |
| `calculations/report_figures.py` | the report's figure types: regime map, SA ranking, metal permeability and defect-path pressure figures against literature, an experiment check |
| `calculations/sensitivity.py` | `sensitivity_regime_L3` and `sensitivity_regime_L3L6`, and the parallel-coordinates pages |

A new study folder gets the same figures by copying the notebooks; nothing about the style lives
in a notebook or a study file. The interactive parallel-coordinates pages
(`regime_parallel_coords*-results/*.html`) are plotly; they take the same face, black text and
colours from `calculations.plotting.style.plotly_template`.
`calculations/plotting/style.py` started as a copy of the research-plots style module and is now
the package's own: change the style there, by pull request.

### Once per clone: commit notebooks without their outputs

The `effect-of-*.ipynb` sweep notebooks and `sensitivity_regime_two_sided.ipynb` in each
study folder are committed **without outputs**. With outputs they
run 4–25 MB each, and every re-run would add that to the history again. Your working
copies keep their outputs; only the committed copy is stripped, by a git clean filter
(`tools/strip_notebook_outputs.py`, standard library only). `.gitattributes` names the
notebooks and `.gitconfig` defines the filter, but git never runs a command from a
repository's own files, so each clone has to opt in once, from the repository root:

```bash
git config --local include.path ../.gitconfig
```

Without this, `git add` commits the outputs, and `tests/test_committed_notebooks.py`
fails until you enable the filter and re-add the notebook. To strip a notebook that was
added before you enabled the filter, run `git add --renormalize <notebook>`.

---

## Repository Structure

```text
calculations/           Physics modules
  permeation_calc.py      Sieverts/diffusion core (Levels 1–2)
  oxide_permeation.py     Oxide molecular transport (Levels 2–3)
  parallel_oxide_defect_paths.py  Parallel-path assembly (Level 3)
  interface_solver.py     Oxide–metal interface pressure solve
  surface_kinetics.py     Dissociation kinetics (Level 6)
  classify_regime.py      Hierarchical regime labels (Levels 2–3)
  sensitivity.py          Regime-stratified given-data SA (PAWN + Borgonovo delta)
  report.py               The study report: its sections and the build
  report_text.py            its wording and documentation pointers
  report_latex.py           its LaTeX building blocks
  report_data.py            the model at the operating point, level by level
  config/
    model_config.py       Loads the one active study — see Configuration below
    __init__.py           Where studies live, and the add-a-study recipe

Guo_etal_2025/          One folder per study: its notebooks AND its input file
  <Notebook>-results/     Figures from that notebook, one folder each

container/              Offline Docker deliverable + its acceptance gates
docs/                   Sphinx documentation source
latex/                  Model_Equations.tex — full equation catalogue with code locations
```

---

## Configuration

All material data and operating conditions resolve through
[`calculations/config/model_config.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/config/model_config.py),
which loads exactly one study. **A study is a folder**, and its
`study_config.py` is the input file — material properties, operating conditions,
sweep ranges and presets all live there. Running a notebook in that folder uses
that folder's study. There is no switch to edit.

| Study folder | Input file | System |
|---|---|---|
| `Guo_etal_2025/` | `study_config.py` | 316L / Cr₂O₃ |

Resolution order is `$PERMEATION_STUDY` (a path, relative to the repo root), then a
`study_config.py` in the working directory or a parent. **There is no default** —
anything run from the repository root must name a study or it raises, listing the
folders it could have meant. The choice is printed on stderr at import, and the
notebooks call `assert_study_is_local()` in their first cell so a kernel started in
the wrong directory fails instead of quietly computing another study.

```bash
PERMEATION_STUDY=Guo_etal_2025/study_config.py python your_script.py
```

In VS Code this needs `"jupyter.notebookFileRoot": "${fileDirname}"`, which
`.vscode/settings.json` sets — otherwise kernels start at the workspace root.
Restart any running kernel after changing study, since the binding happens at
import time.

**After switching, run:**

```python
from calculations.sensitivity import check_against_config
check_against_config()
```

The sweep ranges and regime presets were tuned for a specific material and are
not automatically valid for another one. Adding a study — make a folder, put the
notebooks and a `study_config.py` in it — is documented in
[`calculations/config/__init__.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/config/__init__.py).

---

## Archived studies

Two more studies and the comparison across all three were removed after tag
[`studies-2026-final`](https://github.com/comocheng/Continuum_H_permeation/tree/studies-2026-final),
the last commit with all of them. Check that tag out to run them:

| Folder at the tag | System |
|---|---|
| `Fuerst_et_al_2024/` | Hastelloy N / Cr₂O₃, after Fuerst et al. 2024 |
| `incoloy802_cr2o3/` | Incoloy 802 (X40 NiCrAlTi 31/19) / Cr₂O₃, after Schmidt et al. 1985 and Esteban et al. 2002 |
| `Comparisons/` | `study-comparison.ipynb`: the three studies side by side |

Their results, which git never held, are archived as one zip per folder, each with a
manifest of the code that made its files. They are not public yet; ask the repository
owner for them.

---

## Documentation

| Document | Contents |
|---|---|
| [PARAMETERS.md](PARAMETERS.md) | Every model input, by physical category, with units and provenance |
| [OUTPUTS.md](OUTPUTS.md) | Every returned quantity, function by function |
| [STEADY_STATE.md](STEADY_STATE.md) | Why the model needs no time axis, and what would invalidate that |
| [PACKAGING_1.0.0.md](PACKAGING_1.0.0.md) | Scope and acceptance record for the container release |
| `latex/Model_Equations.tex` | Every equation transcribed, with its `file → function` location |

A browsable HTML version, combining the above with an API reference generated
from the docstrings:

```bash
pip install -e ".[docs]"
cd docs && make html      # then open _build/html/index.html
```

The build runs with warnings-as-errors, so a malformed docstring or a
repo-relative link to a source file will fail it.

---

## Tests

```bash
pip install -e ".[test]"
pytest
```

`tests/test_study_resolution.py` covers how a study is selected: that each folder
resolves its own `study_config.py`, that the repository root raises instead of
guessing, that `$PERMEATION_STUDY` overrides and resolves relative paths from the repo root,
that `assert_study_is_local()` rejects an inherited or env-selected study, and that
every study satisfies `REQUIRED_EXPORTS` and has a reference set in
`container/model_smoke_test.py`. Study folders are discovered, not listed, so a new
study is covered automatically.

---

## Offline container

`container/` builds `hydrogen-model:1.1.0`, a self-contained JupyterLab image
for running the model where packages cannot be installed. See
[container/README.md](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/container/README.md) for end-user instructions and
[PACKAGING_1.0.0.md](PACKAGING_1.0.0.md) for what is pinned and why. The image
bind-mounts the code rather than installing it, so `pyproject.toml` does not
affect the release.

`container/model_smoke_test.py` is the numerical regression gate: it asserts
pinned reference values through the real solvers and is study-aware.

---

## Key References

| Source | Used for |
|---|---|
| Guo et al. 2025 | 316L diffusivity, solubility and permeability (active study) |
| Nemanic et al. 2023 | Cr₂O₃ transport properties |
| Stover 1986 | Cr₂O₃ activation energies |
| Grant et al. 1988 | Oxidised 316: the top of the oxide-surface sensitivity range |
| Serra & Perujo 1997 | Oxide surface rate constants |
| Oriani 1970 | Local-equilibrium trapping; why it leaves steady flux unchanged ([STEADY_STATE.md](STEADY_STATE.md)) |
| Strehlow & Savage 1974 | Parallel-path transport through defective coatings |

Full bibliography in `latex/references.bib` (32 entries).
