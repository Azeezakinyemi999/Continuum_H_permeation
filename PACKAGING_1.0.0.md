# Packaging decisions — `hydrogen-model:1.0.0` offline container

Scope record for the offline Docker deliverable. Captures decisions that are not
recoverable from the code, so a later reader does not have to re-derive them.

Status: **`hydrogen-model:1.0.1` released 2026-08-24**, superseding 1.0.0.
Built, both gates passing offline as non-root, notebooks executed, exported,
checksummed, and verified by deleting the image and restoring it from the
archive alone — including a real Linux filesystem ownership test.

## Target environment

| Decision | Value | Why |
|---|---|---|
| Python | **3.12** (`3.12.14`) | 3.9 reached end of life in Oct 2025 and the company is expected to vulnerability-scan the image. The numpy<2 ceiling that forced 3.9 in `mace_env` comes from **torch**, which this project never imports, so the constraint does not apply here. Requires a numerical revalidation gate (below). |
| Platform | `linux/amd64` | Set at build time (`docker build --platform linux/amd64`), not in `FROM`, so the image definition stays reusable. Dev host is already x86_64/amd64. |
| Base image | `python:3.12-slim` | |
| Release tag | `hydrogen-model:1.0.0` | Promoted from `1.0.0-rc*` only after every acceptance gate passes. Never `latest`. |
| Container user | non-root, arbitrary-UID tolerant | See "Bind-mount ownership". |

### Numerical revalidation gate — PASSED 2026-08-24

Moving 3.9 -> 3.12 changes the interpreter under the solvers, so reference values
were re-measured rather than assumed. `container/revalidate_reference.py` was run
under both interpreters and the output diffed.

| | |
|---|---|
| reference | Python 3.9.23, macOS, x86_64 (`mace_env`) |
| candidate | Python 3.12.14, linux/amd64, from `container/requirements.lock.txt` |
| result | **bit-identical on every model output** |

Covered: `arrhenius`; L1 `calculate_simple_metal_flux`; L2b
`calculate_oxide_metal_system` (brentq); L1L6 `solve_steady_state_flux_L1L6`
(brentq on a different equation); `combined_microstructure_model` (4 trap types);
seeded SALib Latin-hypercube -> PAWN + Borgonovo delta; pandas CSV round-trip;
and `top_drivers` / `parallel_coordinates_*` against the real
`Application/sa_results/` CSVs.

Reference values, identical under both:

| quantity | value |
|---|---|
| `arrhenius(1e-11, 50000, 800, 700)` | `2.926830409475082e-11` |
| L1 flux | `1.955109516956673e-07` |
| L2b flux | `1.888003770552079e-07` |
| L2b `P_interface` | `93462.901558976` |
| L2b `resistance_ratio` | `0.036154225782795736` |
| L1L6 `J_ss` | `7.10792976386876e-07` |
| L1L6 `theta` | `0.7597385771009892` |
| L1L6 `P_int` | `99990.85191948501` |
| micro `D_eff` | `5.084388686889583e-11` |
| micro `overall_factor` | `0.7388612272380938` |
| micro `theta_total` | `0.026370841516212183` |
| SALib `pawn_median` | `[0.17518028846153846, 0.14708533653846154, 0.6875]` |
| SALib `delta` | `[0.10706087473576083, 0.06905348258240432, 0.6947500046510651]` |
| `classify_regime_level14(0.2)` | `metal_limited/traps_defect_limited` |
| `classify_regime_level14(0.9)` | `metal_limited/lattice_limited` |

`top_drivers` rankings are identical for all three regimes on both.

**The one difference found**, and why it does not block: the plotly figure from
`parallel_coordinates_samples` differs in 23 of 1495 values of its `line.color`
channel, by a maximum **relative** difference of `2.1e-16` — one ULP of a
float64 (worst case `-4.914129070710655` vs `-4.914129070710656`). That channel
is `log10(flux)` computed for colour mapping only; the parcoords dimension values
are bit-identical. This is macOS libm vs glibc rounding in `np.log10`, has no
scientific content, and is ~7 orders of magnitude inside the `rtol=1e-9`
tolerance the smoke test should use. Do not compare figure HTML byte-for-byte:
it also differs by 13-23 bytes purely from the embedded plotly version string.

Two API details for whoever writes `model_smoke_test.py`:
`get_metal_properties_at_T` returns `D_metal` / `K_s_metal` (not `D` / `K_s`),
and `calculate_oxide_metal_system` needs a `thickness` key injected into **both**
props dicts — the T-evaluated getters do not supply it for the metal.
`solve_steady_state_flux_L1L6` returns `J_ss` / `P_int` / `theta` / `beta` /
`rate_limiting` — there is no `flux` key.

## Dependencies

`container/requirements.in` is human-maintained intent; `container/requirements.lock.txt`
(106 packages) is what the build installs. Regenerate with `container/lock.sh`,
which resolves *inside* `python:3.12-slim` on `linux/amd64` — resolving on the
macOS dev host would bake in the wrong platform wheels.

Pinned in `requirements.in` because results depend on them: `numpy==1.26.4`,
`scipy==1.13.1`, `pandas==2.3.3`, `SALib==1.5.0`. SALib must stay at 1.5.0
because 1.5.1+ calls `np.trapezoid`, which needs numpy>=2.

Left floating, then frozen by the lock, because they are presentation-only. These
had been pinned to the last Python 3.9-compatible releases, so on 3.12 the old
pins were arbitrary:

| package | was (3.9) | now (3.12 lock) |
|---|---|---|
| matplotlib | 3.9.4 | 3.11.1 |
| plotly | 6.3.1 | 6.9.0 |
| ipython | 8.18.1 | 9.16.1 |
| jupyterlab | 4.4.9 | 4.6.3 |

All four verified on 3.12: headless Agg `savefig` with `Rectangle` patches,
`go.Parcoords().to_html()`, and `from IPython.display import display, HTML`.
IPython 8 -> 9 is a major bump but the only IPython API used is
`IPython.display.display`, which is unchanged. Scanned the delivery notebooks for
matplotlib APIs removed in 3.10/3.11 (`cm.get_cmap`, `register_cmap`, `normed=`)
— none present.

## What ships

```
workspace/
├── calculations/     # whole package: 14 files incl. config/ and config/studies/
└── Application/
    ├── the six delivery notebooks
    └── sa_results/   # RUNTIME INPUT, not output — see below
```

`Application/sa_results/*.csv` are **inputs**, not disposable artifacts. Both
`regime_parallel_coords*.ipynb` only read them (`master_clusters.csv`,
`routeB_givendata.csv`, `compare_delta_flux.csv`) and cannot regenerate them —
regeneration requires the expensive scans in `sensitivity_regime_L5*.ipynb`. They
must travel with the workspace. This is why scanning `import` statements is not
sufficient to establish an offline package: file dependencies matter too.

> **Superseded 2026-09-28 — this section records what 1.0.0 shipped.** `Application/`
> is withdrawn from 1.2.0 onwards (a delivery copy of `Guo_etal_2025/`: identical
> `study_config.py` bar the docstring, same `STUDY_NAME`). The workspace now ships
> three study folders — `Guo_etal_2025/`, `Fuerst_et_al_2024/`, `incoloy802_cr2o3/`.
> The `sa_results/*.csv` argument above still holds for whichever study is shipped
> with them, but as of 1.2.0 **no SA CSVs ship at all**: every `sa_results/` in the
> release carries only `.gitkeep`, and the smoke test's SA block is expected to SKIP.

Preserve `calculations/config/` **without** an `__init__.py`. It is a working
implicit namespace package; adding one during packaging would be a gratuitous
change to a validated tree.

## What does not ship: `data/`

`data/` is excluded from the deliverable. It is legacy: commits `de9f695`
("Read material data from model_config, not the data/ shims") and `a6f1bb9`
("Centralise sensitivity parameters in model_config.py") moved the codebase off
it. Verified by grep over the live tree — the only importers are notebooks that
are **not** in the delivery set (`plot&docs/analysis.ipynb`, `docs/old_ipynb/*`,
`Application/metal_Al2O3/Surface_chemistry copy.ipynb`). No module in
`calculations/` imports it (only two commented-out lines in `interface_solver.py`),
and nothing reads `data/sensitivity_parameters.csv` or
`data/literature_permeation_data.csv`.

Excluding it also frees the name `inputs/` if company-supplied files are ever
needed, since `data/` here is a Python package rather than a data directory.

## Output paths: unchanged on purpose

`RESULTS_DIR` is a bare relative name (`"sa_results"`, `"sa_results_L5"`) and
`Proposal.ipynb` calls `savefig('Level1_Perfect_Metal.png')` with no directory, so
outputs land in each notebook's own folder. For 1.0.0 this behaviour is preserved
and documented rather than refactored — an env-var-configurable `RESULTS_DIR`
would be a code change requiring its own revalidation, and centralising outputs
is not a stated company requirement. No empty `outputs/` directory is shipped,
because nothing would write to it.

## Bind-mount ownership

A baked-in fixed-UID user is **worse** than root for bind mounts: container UID
1000 writing to a host directory owned by UID 1001 gets permission denied, so
notebooks cannot save at all, whereas root always writes (files are merely
root-owned). But `--user "$(id -u):$(id -g)"` alone also fails — verified:

```
$ docker run --rm --user 4242:4242 python:3.9-slim sh -c 'echo HOME=$HOME; touch $HOME/x'
whoami: cannot find name for user ID 4242
HOME=/
touch: cannot touch '//x': Permission denied
```

Jupyter needs a writable HOME for its runtime/config/data dirs. The image must
therefore be arbitrary-UID tolerant: create the user with `--gid 0`, `chmod -R g=u`
its home, point `JUPYTER_*_DIR` at `/tmp`, and run `USER 1000:0`. `start.sh` then
passes `--user "$(id -u):0"` on Linux. `--allow-root` is dropped, since root is.

Note this cannot be tested on the macOS dev host at all: Docker Desktop's
virtiofs layer rewrites ownership so a bind-mount permission test always appears
to pass. Arbitrary-UID tolerance removes the need to test it per host.

## Phase A changes (done)

1. Removed `from turtle import mode` from `calculations/defective_metal.py`.
   Confirmed dead — every `mode` reference in that file resolves to the local
   parameter `mode='both'` of `combined_microstructure_model`.
2. Removed the shadowing second import in `data/material_data.py` and
   `data/oxide_properties.py`. Each had
   `from ...model_config import METALS` on line 1 immediately overwritten by
   `from ...fuerst_etal_2024_model_config import METALS` on line 2, so
   `MATERIALS` resolved to Fuerst `Hastelloy_N` instead of the active study's
   `metal_X40_NiCrAlTi_31_19_Incoloy802_Schmidt1985`.

   **This never affected results.** Nothing in the delivery path imported the
   shims, so `Application/sa_results/*.csv` is not contaminated. It was a latent
   trap for the next caller, not an active defect.
3. Added `.ruff.toml` as a lint gate — see below.

All three changes verified behaviour-neutral: the ten `calculations` modules
still import, and every value in the baseline table above is bit-identical
before and after.

## Lint gate

`ruff check calculations data Application/*.ipynb` (ruff 0.16.4).

Deliberately narrow — only bug classes that can silently change which parameters
the model resolves. Style rules are excluded so they cannot bury that signal.

- `F811` redefinition — the exact shim-shadowing bug. Regression-tested: the gate
  exits 1 on a reintroduced duplicate `METALS` import.
- `TID251` banned imports (`turtle`, `tkinter`) — GUI modules absent from
  `python:*-slim`, so an accidental autocomplete import becomes an ImportError
  only *inside* the container, after handover. Regression-tested.
- `F821` undefined name, `F402` import shadowed by loop var, `F406` star-import
  outside module level, `F632` `is` against a literal. All currently clean.

`F401` (unused import) is **not** selected: 27 findings, nearly all notebook
re-imports and the intentional `noqa`'d star re-export in `model_config.py`.
`TID251` covers the one case that mattered without the noise.

`*.ipynb` is exempted from `F811` only. The delivery notebooks are written so
each cell runs standalone, so most cells re-import `np` / `plt` / `brentq` /
`apply_style`; ruff parses a notebook as a single module and reports all 19 as
redefinitions. That pattern is intentional.

Not gated, for later cleanup if wanted: `F841` unused local variable, 7 findings.

## Repo gotcha found while writing this

`.gitignore:19` ignores `docs/`, so this record lives at the repo root instead —
anything placed under `docs/` is untracked and would be lost on a fresh clone.
`data/` is likewise gitignored, though its files predate the rule and remain
tracked, which is why the Phase A shim fixes commit normally. `plot&docs/` is
also ignored.


## Gates (Phase D/E) — both passing on 1.0.0-rc1

`container/verify_environment.py` (gate 1) and `container/model_smoke_test.py`
(gate 2), both baked into `/opt` of the image.

Gate 1 checks the **whole** locked environment, not a hand-maintained subset: it
reads the same `requirements.lock.txt` the image was built from and compares all
106 pins against `importlib.metadata.version`, so the gate cannot drift out of
step with the build. It also asserts Python 3.12.x, runs functional checks
(brentq, SALib imports, headless Agg savefig with Rectangle patches, plotly
`Parcoords.to_html`, `IPython.display`, exact pandas CSV round-trip), and asserts
`turtle` and `tkinter` are **absent** — the runtime mirror of the ruff TID251 rule.
Confirmed: they are absent, so the old `from turtle import mode` would indeed have
failed only inside the container.

Gate 2 asserts the reference-value table above through the real solvers at
`rtol=1e-9`, plus `top_drivers` rankings against the shipped
`Application/sa_results/` CSVs. It does not assert plotly HTML byte counts, only
that figures build — the counts move with the embedded plotly version string.

Verified on rc1, all with `--network none` and `--user "$(id -u):0"`:

| check | result |
|---|---|
| gate 1 offline | PASSED, 106/106 versions matched |
| gate 2 offline against assembled workspace | PASSED |
| HOME and JUPYTER_RUNTIME_DIR writable as unknown UID | yes |
| write PNG + CSV into the bind mount | yes, files owned by the host user |
| JupyterLab starts offline, prints tokenised URL | yes |
| authenticated `api/status` and `api/contents` | HTTP 200, all six notebooks served |

### The sys.path trap, third occurrence

`python /opt/model_smoke_test.py -w /workspace` failed with
`ModuleNotFoundError: No module named 'calculations'`, because running a script
puts the **script's** directory on `sys.path[0]`, not the cwd. This is the same
defect as the original exercise's `python calculations/sensitivity.py`, and it has
now bitten three times. Fixed systemically with `ENV PYTHONPATH=/workspace` in the
Dockerfile, plus a defensive `sys.path` bootstrap in the smoke test. The notebooks
are unaffected — they do their own `sys.path.insert`.

### Workspace contents — decided: code and notebooks only

All generated artefacts are stripped from the shipped workspace. Decided
2026-08-24: drop every `.html`, `.csv` and `.png`, keeping the directory
skeleton (with `.gitkeep`) because the notebooks glob `FIG_DIR` and write into
`RESULTS_DIR`.

| | before | after |
|---|---|---|
| workspace total | 121 MB | **13 MB** |
| `.html` figures | 15 files, 71.8 MB | 0 |
| `.csv` results + scans | 43 files, 36.9 MB | 0 |
| `.py` (calculations) | 14 files, 0.5 MB | unchanged |
| `.ipynb` | 6 files, 12.3 MB | unchanged |

There were no `.png` files in the workspace to begin with — the figures are
plotly HTML.

**Consequence, accepted deliberately.** `regime_parallel_coords.ipynb` and
`regime_parallel_coords_L5.ipynb` read `master_clusters.csv`,
`routeB_givendata.csv` and `compare_delta_*.csv`, and cannot regenerate them.
They are therefore not runnable out of the box; the company must run
`sensitivity_regime_L5.ipynb` / `sensitivity_regime_L5L6.ipynb` first to produce
the scans and cluster tables. That ordering must be stated in the README. The
upside is that no possibly-stale results ship, and the deliverable is code plus
notebooks only.

Gate 2's "shipped SA artefacts" section detects the absent CSVs and reports
SKIP rather than failing, so it passes against both the development tree (where
the CSVs exist and rankings are asserted) and the shipped workspace.

Note the remaining 13 MB is almost entirely embedded notebook output — the six
`.ipynb` files are 12.3 MB of base64 matplotlib PNGs. Stripping outputs would
take the workspace under 1 MB, but the outputs are useful as documentation of
expected results, so they are kept.

### Notebook execution — measured 2026-08-24

All six executed headless in rc1 via `jupyter nbconvert --execute`, offline
(`--network none`), non-root (`--user "$(id -u):0"`), against the stripped
workspace, with a 600 s per-cell limit.

| notebook | result |
|---|---|
| `Proposal.ipynb` | **passed**, 41 s — wrote all six `Level*.png` into the bind mount |
| `Surface_proposal.ipynb` | **passed**, 43 s |
| `regime_parallel_coords.ipynb` | failed, 10 s — `FileNotFoundError` on the stripped CSVs (expected) |
| `regime_parallel_coords_L5.ipynb` | failed, 10 s — same |
| `sensitivity_regime_L5.ipynb` | `CellTimeoutError` at 600 s, in the scan-regeneration cell |
| `sensitivity_regime_L5L6.ipynb` | `CellTimeoutError` at 600 s, in the `givendata_sensitivity_by_regime` cell |

Neither timeout is an environment fault — both are the 600 s per-cell limit
being unrealistic for these notebooks. But they fail in **different** cells, and
the distinction matters for the shipping decision:

- `sensitivity_regime_L5` timed out inside the cell that runs `cache_is_valid`
  and writes `master_clusters.csv`, i.e. **scan regeneration**. Shipping
  `sa_results_L5/scans/` (21 MB) would let its cache check short-circuit this.
- `sensitivity_regime_L5L6` got **past** scan regeneration — it successfully wrote
  `scans/scan_{metal,oxide,surface}.csv` and `master_clusters.csv` — and then timed
  out in the PAWN/delta analysis itself. Shipping cached scans would **not** help
  it; that cost is the sensitivity computation, not the scans.

So reinstating `scans/` would speed up one of the two, not both. Left stripped as
instructed; revisit only if first-run wall time becomes a company complaint.

Practical consequence: do not use a 600 s per-cell limit for any automated
notebook gate on the sensitivity notebooks. `Proposal` and `Surface_proposal`
are fast (~40 s) and are the sensible smoke-level notebook gate.

### Archive round-trip — PASSED 2026-08-24

The full company-side restore, performed after **deleting the image locally**.
Both tags (`1.0.0` and `1.0.0-rc1`) were removed, not just one — untagging a
single tag leaves the layers resident and makes `docker load` a no-op, so the
test would prove nothing. `docker rmi` reported `Deleted: sha256:f393ab...`,
confirming the layers were actually freed.

| step | result |
|---|---|
| `docker save` | 228 MB tar (image is 1.1 GB uncompressed) |
| `shasum -a 256 -c` | `image/hydrogen-model-1.0.0.tar: OK` |
| `docker rmi` both tags | image gone |
| `docker load -i` | `Loaded image: hydrogen-model:1.0.0` |
| image ID before vs after | `sha256:f393ab4bd5e6...` **identical** |
| `scripts/verify.sh` from inside the package | both gates PASSED, offline |
| `scripts/start.sh`, host port | 403 unauthenticated, 200 with token, all six notebooks served, bound `127.0.0.1:8888` only |
| `Proposal.ipynb` executed from the restored image | passed, 43 s, wrote six PNGs owned by the host user |

Image identity: `sha256:f393ab4bd5e6cf7af1516b3ae2371b6151651aa1d1a53d63c99c08fc1cfb93b6`,
`amd64/linux`, `User=1000:0`.

`installed-packages.txt` (pip freeze from inside the built image) is
byte-identical to `requirements.lock.txt`. That equality is the audit evidence
that the build installed exactly what was locked.

Note the `.sha256` file records the path `image/hydrogen-model-1.0.0.tar`
relative to the package root, so `shasum -c` must be run from there — which is
what the README instructs.

### Two script bugs found by testing, both fixed

1. `verify.sh` mounted a non-existent `workspace/`, and **Docker silently creates
   a missing bind-mount source as an empty directory**. A broken package layout
   therefore surfaced as a confusing gate-2 import failure. It now checks for
   `workspace/calculations` first and says the package is incomplete.
2. `start.sh` used `docker run -it` unconditionally and died with `the input
   device is not a TTY` whenever stdin/stdout were redirected
   (`./scripts/start.sh > jupyter.log`, CI, a GUI launcher). Now guarded by
   `[ -t 0 ] && [ -t 1 ]`. The first attempt at that fix used a bash array and
   broke on **macOS's bash 3.2**, where expanding an empty array under `set -u`
   aborts with `TTY_FLAGS[@]: unbound variable`; it uses a scalar instead.

## Linux ownership — TESTED 2026-08-24, and it forced 1.0.1

Testable after all. The obstacle was never Linux; it was that **macOS bind
mounts** go through virtiofs, which rewrites ownership so any such test
trivially "passes". A **Docker named volume** lives inside the Linux VM on a real
`ext4` filesystem with genuine UID semantics, so the test is meaningful there.

Method: stage the workspace into a named volume, `chown -R 1234:1234` it to
represent a company user, run the image against it, then act as a *normal* user
(uid 1234, gid 1234, **not** in group 0) and try to use the outputs.

Result for the documented invocation: read, modify, rename, delete, create,
rewrite a notebook in place, and write/delete inside `calculations/` — **all
succeed**, no `sudo`, no `chown`. `Proposal.ipynb` executes offline and its six
PNGs land owned by the invoking user.

### What this found

| invocation | 1.0.0 | 1.0.1 |
|---|---|---|
| `--user "$(id -u):0"` | works | works |
| `--user "$(id -u):$(id -g)"` | **fails** | works |
| no `--user` (image default 1000:0) | cannot write into a user-owned dir | same, and correct |

1.0.0 died under the natural form with
`PermissionError: [Errno 13] Permission denied: '/home/appuser/.ipython'` —
because `JUPYTER_*_DIR` covers Jupyter but IPython, matplotlib and the XDG dirs
still resolve under `$HOME`, which an off-group UID cannot write. 1.0.1 redirects
`IPYTHONDIR`, `MPLCONFIGDIR`, `XDG_CACHE_HOME` and `XDG_CONFIG_HOME` to `/tmp`,
so any `uid:gid` works and files carry the user's own group rather than group 0.
`scripts/start.sh` and `verify.sh` now use `--user "$(id -u):$(id -g)"`.

A UID that does *not* own the directory (`--user 4242:4242`) still cannot write.
That is correct Unix behaviour, not a defect.

Nothing about the scientific environment changed between 1.0.0 and 1.0.1: the
106 locked versions and every reference value are identical.

### 1.0.1 release record

| | |
|---|---|
| image id | `sha256:b4db77b638cb757a54b2944a5687c9a2eb26c499ab623f1a8d95769144c74bc3` |
| arch / user | `amd64/linux`, `User=1000:0` |
| archive | 228 MB tar, sha256 verified |
| round-trip | all three tags removed (`Deleted: sha256:b4db77...`), reloaded, **identical id** |
| gates from the package | both PASSED offline |
| Proposal.ipynb, restored image, uid 1234:1234 | rc=0, PNGs owned `1234:1234` |

### Still open
- **`gb_enhancement_factor` is a dead parameter.** `calculate_gb_enhanced_diffusivity`
  takes no such argument and derives alpha internally from a hardcoded
  austenitic-steel table, so the `'gb_enhancement_factor': 100` that
  `sensitivity.py` puts into `microstructure_params` is never read (verified:
  alpha of 1, 100 and 10000 give an identical `D_eff`). Harmless today — it is
  not among the 35 parameters the shipped SA actually varies — but if it is ever
  added to the SA ranges it will report delta ~ 0 and read as physics rather
  than as a wiring bug.
- **Deployment questions for the company**, none of which are Python questions:
  container runtime and version, whether Linux containers are permitted, whether
  bind mounts and localhost port binds are allowed, whether images are scanned
  before import, and whether containers must run as a specific UID.

## 1.2.0 release record — 2026-09-26

There is no 1.1.0 record in this file; it was released without one. This entry is
written to the shape of the 1.0.1 record above.

| | |
|---|---|
| image id | `sha256:9b613b26d005ef48da48d8bd96a57bb5e2ac1e64c805fc47036ca341ed8d01b0` |
| arch / user | `amd64/linux`, `User=1000:0` |
| archive | 228M tar, sha256 `8733641cd2c03c96…` |
| package manifest | 68 files, all verify with `shasum -a 256 -c SHA256SUMS.txt` |
| round-trip | image removed (`Deleted: sha256:9b613b26…`), reloaded from the tar, **identical id** |
| gates from the package | both PASSED offline, on the reloaded image |
| second study | `PERMEATION_STUDY=incoloy802_cr2o3/study_config.py` gated deliberately — PASSED |

### The environment did not change; the model did

`requirements.lock.txt`, the `Dockerfile` and both scripts are unchanged from
1.1.0 — the `Dockerfile` hash `d0c34b13…` is the same entry in both SHA256SUMS
files, the pip layer was a cache hit during the build, and `pip freeze` inside the
image returns the same 106 packages byte for byte.

The image still had to be rebuilt, because `model_smoke_test.py` is `COPY`d into
it and changed in five commits: the gate became study-aware, gained `--emit` for
regenerating its own reference values, and had its operating point and 13 pinned
values re-measured after `CONDITIONS` took over the oxide geometry.

### 1.2.0 respun in place — 2026-09-28

`Application/` was withdrawn from the deliverable (a delivery copy of
`Guo_etal_2025/`: identical `study_config.py` bar the docstring, same `STUDY_NAME`).
That broke gate 2 outright, because `model_smoke_test.py` `setdefault`s `$PERMEATION_STUDY`
to `GATE_STUDY`, which named `Application/study_config.py` — with the folder gone the
study loader raised `ValueError: study file '/workspace/Application/study_config.py'
does not exist` before a single check ran. `scripts/verify.sh` reported
`Gate 1/2 PASSED`, `Gate 2/2 FAILED`. `GATE_STUDY` is now
`Guo_etal_2025/study_config.py`, and the SA-artefacts block follows the active study
(`os.path.dirname(ACTIVE_STUDY_PATH)`) instead of naming a folder.

The 1.2.0 tag and its tar were **overwritten rather than superseded by a 1.2.1**, a
deliberate exception to the rule that a released archive is never replaced. What
makes it defensible here is that the environment is provably unchanged: the pip layer
was a cache hit, and the regenerated `installed-packages.txt` hashes to
`4e3a3d955b80…`, the same value the superseded `SHA256SUMS.txt` recorded for it.
Only the `COPY` layer moved.

| | |
|---|---|
| image id | `sha256:a826175534f4b31546ca25f1cfc4b592c34759c38d78bb455f83f4411aa4d6c1` (was `sha256:9b613b26d005…`) |
| arch / user | `amd64/linux`, `User=1000:0` — unchanged |
| archive | 228M tar, sha256 `f583dc97856f4f34…` (was `8733641cd2c03c96…`) |
| package manifest | **57** files (was 68; 11 `Application/` entries removed), all verify |
| environment | `pip freeze` identical, 106 packages, `installed-packages.txt` hash unchanged |
| gates from the package | both PASSED offline, `VERIFICATION PASSED` |
| pinned values | all 13 reproduce; PAWN and delta unchanged to the last digit |
| round-trip | **not re-run** — the tar is well-formed (20 members, 16 blobs) but `docker rmi` + `docker load` was not repeated for this respin |

Manifest entries that changed, and nothing else: `README.md`,
`docker-image-inspect.json`, the two `image/` files, `calculations/config/__init__.py`,
and the three `study_config.py` (comment-only — AST-identical to the 1.2.0 originals).
The `Dockerfile`, `requirements.lock.txt`, `requirements.in`, both scripts,
`installed-packages.txt` and all 18 notebooks are byte-identical.

### What ships that did not before

Four studies rather than three, each a self-contained folder holding its own
`study_config.py` — there is no `ACTIVE_STUDY` switch and no
`calculations/config/studies/` any more. `calculations/` gains `permeability.py`
and `figures.py`.

**1.1.0 results do not reproduce under 1.2.0**, and that is intended rather than a
regression. `CONDITIONS` is now the authority for the wall, so the oxide is its
1 µm `L_oxide` and not the 48 nm coupon thickness recorded on the material, which
drops Level 5L6 flux threefold and flips that level from metal- to oxide-limited;
and `permeability` is an apparent permeability derived from each level's own
solved flux rather than a harmonic mean of bulk constants, a factor of 775 at the
default point.

### Two things found while packaging

- **`image/*.sha256` must hold a package-root-relative path.** Generated from
  inside `image/` it records a bare filename, and the README's own first
  instruction — `shasum -a 256 -c image/hydrogen-model-1.2.0.sha256`, run from the
  package root — then fails to find the file. Caught before shipping; 1.1.0 has the
  correct form and was the reference.
- **`sa_results/` ships empty again.** The "What ships" section above says the scan
  CSVs must travel because `regime_parallel_coords*` cannot regenerate them, and
  1.1.0 already shipped only `.gitkeep`. The only scans on disk were
  `Application/sa_results_L5`, computed before the geometry re-baseline, so
  shipping them would have shipped wrong numbers. Empty is the lesser evil, and the
  README's "Run order matters" says to run the scans first.

## 1.3.0 release record — 2026-10-08

Built from `0d3a12e`, the merge of PR #7, which is the last commit before the parameter
renames began. That cut point was chosen deliberately: this release carries the
grain-boundary change and the figure work, and NOT the renames or the preset guard that
followed them in PRs #8 and #9.

| | |
|---|---|
| image id | `sha256:847e1d07565c6502794b6af55971cb20f1dbc2383d4979e4c74a1ec9e797cfd6` |
| arch / user | `amd64/linux`, `User=1000:0` |
| archive | 228M tar, sha256 `bdb177bb6e46fa64…` |
| package manifest | 56 files, all verify with `shasum -a 256 -c SHA256SUMS.txt` |
| environment | `pip freeze` **identical to 1.2.0's** — same 106 packages, pip layer a cache hit |
| gates from the package | both PASSED offline, `VERIFICATION PASSED` |
| studies shipped | `Guo_etal_2025`, `Fuerst_et_al_2024`, `incoloy802_cr2o3` — `Application/` stays withdrawn |

### The environment did not change; the model and the figures did

`requirements.lock.txt`, the `Dockerfile` and both scripts are unchanged from 1.2.0, and
the regenerated `installed-packages.txt` is byte-identical to 1.2.0's. That equality is
the evidence: only the `COPY` layer and the bind-mounted workspace moved.

The image still had to be rebuilt, because `model_smoke_test.py` is `COPY`d into it and
its pinned reference values were re-measured when the grain-boundary model changed.

### One file is not from the cut point

`container/model_smoke_test.py` is taken from `main` rather than from `0d3a12e`. At the
cut point it still read `GATE_STUDY = "Application/study_config.py"`, the defect fixed in
PR #9 — building it verbatim would have pointed the release at a study it does not ship,
and gate 2 would have died with a `ValueError` before running a check.

Two facts made the substitution safe, and both were checked rather than assumed: the
pinned reference values are byte-identical between `0d3a12e` and `main`, because the
renames moved no number; and `main`'s gate uses none of the renamed names. The newer
gate therefore runs correctly against the older workspace, which was confirmed before
the build and again by `scripts/verify.sh` after it.

### What this release deliberately omits

The parameter renames from PR #8 are **not** here. Inside this container the model
switches are `include_gb_enhancement` and `include_gb_trapping`, wall thicknesses are
passed as `thickness=`, and the profile count is `n_points=`. On `main` those are
`enable_gb_enhancement`, `enable_gb_as_trap`, `metal_thickness=` and
`n_profile_points=`.

**The container's API therefore differs from the repository's.** Code moved between the
two will raise `TypeError` on the keyword names. The preset-key guard is also absent, so
a stale key in `REGIME_PRESETS` is silently ignored here rather than reported.

### 1.2.0 is untouched

Its directory, its tar and its image tag are all left as they were. The grain-boundary
change moves `micro_D_eff` and `micro_overall_factor`, so results computed under 1.2.0
are not identical to results computed here, and 1.2.0 remains the artifact its own
results were produced in.

## 1.4.0 release record — 2026-12-01

The container was built from `99da1ef`, the tip of `plots/research-style`, before that
branch was merged. The branch was then merged into `main` as PR #15. The merge commit
`2265068` carries the tag `v1.4.0` and the GitHub release, so the release is part of
`main`'s history and later pull requests build on it.

**Why the tag is on the merge and not on `99da1ef`.** The repository's webhook sends every
published GitHub release to Zenodo, and the deposit is GitHub's source zip. Since `b03944f`,
`.gitattributes` export-ignore limits that zip to `calculations/` and `LICENSE`. `99da1ef` does
not contain that rule, so a release on it would have deposited the whole repository.

Under `calculations/`, the merge differs from `99da1ef` by one docstring line: `trap_occupancy`
documents the key `'theta'`, not `'theta_T'`. Every line of code that runs is therefore the
same in the tag and in the container. Outside `calculations/`, the merge adds `main`'s
reference docs rebuild (#12), the 1.3.0 record above and the export-ignore rules.

**The 1.3.0 record above names `0d3a12e`.** That commit is no longer on any branch, because
history was rewritten after 1.3.0. Its rewritten twin is `0dc4df3`: the same merge of PR #7,
with the same date and message. The two differ in 54 files, mostly in `MHI_STUDY` becoming
`PERMEATION_STUDY`, which is why the 1.3.0 image's gate script still reads `MHI_STUDY`.

| | |
|---|---|
| container source | `99da1ef` (`plots/research-style`, 2026-11-26), exported with `git archive` |
| tag and release | `v1.4.0` on `2265068`, the merge into `main`; released on GitHub 2026-12-01; Zenodo's webhook accepted it (202 on `created` and `released`, then 409 "already received" on `published`). The deposit holds `calculations/` and `LICENSE` only, 27 entries, which was checked with `git archive` before publishing |
| image id | `sha256:da313ce66a3bda65b892c1758e2d82fd3cda22298e2a91a9481e7d948917c55c` |
| arch / user | `amd64/linux`, `User=1000:0` (unchanged) |
| archive | 240M tar (20 members, 9 layers), sha256 `66178270f3b1774a…` |
| package manifest | **70** files, all verified with `shasum -a 256 -c SHA256SUMS.txt` |
| environment | lock identical to 1.3.0's; `pip freeze` byte-identical; `installed-packages.txt` hash `4e3a3d955b80…`, unchanged since 1.2.0 |
| gates from the package | both PASSED offline (`VERIFICATION PASSED`); gate 2 also passed with `PERMEATION_STUDY` set to Fuerst and to Incoloy |
| pinned values | the gate script differs from 1.3.0's only in the variable name, so all 39 values (13 per study x 3 studies) are 1.3.0's, and all reproduce |
| test suite | 598 passed on the clean export of `99da1ef`, including the slow notebook-execution test (mace_env, py3.9). On the merge `2265068`: 598 tests, 8 of them failing, all in `tests/test_report.py`. `main` failed the same 8 before the merge (see "Found while packaging") |
| round-trip | **not run as `docker rmi` + `docker load`**. Instead, the tar's `index.json` was checked to name digest `da313ce6…`, the built image. No image was removed. |

### Notebooks executed inside the image

Run offline, as the host uid, on an 8-core i9-9980HK: the `Guo_etal_2025` notebooks and the
comparison.

| notebook | result |
|---|---|
| `Proposal` | passed, 145 s, 72 files in `Proposal-results/` |
| `Surface_proposal` | passed, 84 s |
| `effect-of-pinholes` | passed, 232 s, including its own `J = (1-f) J_i + f J_p` assertion |
| `effect-of-pressure` | passed, 254 s |
| `effect-of-temperature` | passed, 303 s |
| `effect-of-thickness` | passed, 14,893 s wall clock. The host was asleep for 14,104 s of that (`Low Power Sleep` at 3% battery, 00:06:18 to 04:01:22 in `pmset -g log`), so about 13 minutes of compute. Timed separately, the L5 three-pressure sweep takes 35 s and its figures 27 s. |
| `Comparisons/study-comparison` | passed, 564 s, all three studies |

The sensitivity and parallel-coordinates notebooks were not executed. "Notebook execution —
measured 2026-08-24" explains why they are not a smoke-level gate.

### Two edits made in the package, not in the source

- **Kernelspec.** 15 of the 31 notebooks were saved under the local kernel `mace_env`, which
  does not exist in the image. `nbconvert --execute` then fails at once with
  `NoSuchKernel: No such kernel named mace_env`, and JupyterLab asks the user to pick a
  kernel. 1.3.0 shipped 11 such notebooks. In the package, their `kernelspec` names
  `python3`, and those two lines per notebook are the only difference from the commit. The
  source still names `mace_env` in those notebooks, so the next release needs the same fix
  unless it is made there.
- **Scripts.** In the package, `scripts/start.sh` and `scripts/verify.sh` default to
  `hydrogen-model:1.4.0`. The source copies in `container/scripts/` still default to `1.2.0`.

### Found while packaging

- **The study report's documentation pointers broke on `main`.** Seven pointers in
  `calculations/report_text.py` name `docs/` headings that the reference docs rebuild (#12)
  renamed. Examples are `docs/index.md` "Where to start" and `docs/theory/level1-metal.md`
  "Temperature dependence". The report lists them as unresolved, and 8 tests in
  `tests/test_report.py` fail. `main` already failed the same 8 before the merge: the report (#13)
  points at the headings as they were before the rebuild, and the repository has no CI to
  catch it.
  No number is affected. The container cannot show the problem either way, because `docs/`
  does not ship.
- **`git archive` fails on the strip-outputs filter.** `.gitattributes` sends the effect-of
  notebooks and the comparison through `filter=strip-outputs`, which is `required` and has
  no smudge, so `git archive` dies with `smudge filter strip-outputs failed`. Export with
  `git -c filter.strip-outputs.smudge=cat archive <commit>` instead; the result matches the
  committed blobs byte for byte.
- **The study variable is renamed for users.** 1.2.0 and 1.3.0 documented `$MHI_STUDY`, but
  the source and this image use `$PERMEATION_STUDY`. A script still setting `MHI_STUDY` gets
  no warning: the variable is ignored, and the study comes from the working directory. The
  README's "Changes since 1.3.0" calls this out first.
- **The study report cannot typeset in the image**, which has no TeX. It writes the `.tex`,
  reports `LaTeX (latexmk) not found` along with the command to run, and exits 0. It reports
  all its `docs/` pointers as missing, since `docs/` does not ship. Decided: ship it as it is
  and say so in the README, rather than add TeX Live to the image.
- **The 1.3.0 README listed `Application/` in its workspace tree.** That folder had been
  withdrawn in the 1.2.0 respin and did not ship. Corrected in 1.4.0's README.

## Since 1.4.0

Not a release, a warning for anyone comparing a 1.3.0 or 1.4.0 result against a current
checkout: **the numbers moved, because hydrogen trapping was removed from the model**
(`6c637f1`). Every release up to and including 1.4.0 computed the metal flux as
$D_{eff}\,\Delta C_L/L$ with an Oriani trap-reduced $D_{eff}$, which counts trapping
twice; at steady state the flux is $D\,\Delta C_L/L$ whatever the traps do. See
`STEADY_STATE.md`.

At the 316L default point the Level 5 flux rises from 3.183e-6 to 4.305e-6
mol m⁻² s⁻¹ and Level 5L6 from 9.089e-7 to 9.860e-7; the regimes are unchanged.
The container's API also differs again: the trap inputs, `lattice_density`,
`D_eff_method` and the `mode` argument exist in 1.3.0 and 1.4.0 and not on `main`, and so
do the trapping switches (`include_trapping` and `include_gb_trapping` in 1.3.0,
`enable_trapping` and `enable_gb_as_trap` in 1.4.0). The gate's `micro_*` and
`classify_regime_level14` checks above refer to functions that are gone. The records above
stay as they were: they are true of the images they describe.

Two of 1.4.0's "Found while packaging" problems are fixed on `main`. The study report's
documentation pointers resolve again, and the tracked `.gitconfig` gives the strip-outputs
filter `smudge = cat`, so `git archive` works without the `-c` override in any clone that
enables it.

## 2.0.0 release record — 2026-12-27

2.0.0 is cut from the owner's repository, `Azeezakinyemi999/Continuum_H_permeation`, and
not from `comocheng/Continuum_H_permeation`. Only the owner's `main` has the removal of
Levels 4 and 5 (#17) and the plotting package (#18). comocheng's `main` (`5fcb955`) is
already an ancestor of the owner's `main` (`fc91aa7`), so merging it brought in nothing.

The container and the package were built from `92f883e`, the first commit of the branch
`release/2.0.0` on top of `fc91aa7`. That commit sets the version strings and the
container README. The branch's second commit adds this record, plus the README's run
times and base-image note. Neither file enters the image or the package's `workspace/`.

The branch goes into `main` as a merge commit, and the tag `v2.0.0` goes on that merge.
The reason is the one given under 1.4.0: Zenodo deposits the GitHub release, and the
merge carries the export-ignore rules. The tag goes to the owner's repository only:
pushed to comocheng, it would carry `reports/` and the removal of Levels 4 and 5 there.

| | |
|---|---|
| container source | `92f883e` (`release/2.0.0`, 2026-12-27). Exported with `git checkout-index` and checked against the commit's blobs: 212 files, none differ (see "Found while packaging" for why not `git archive`) |
| image id | `sha256:e9f5e30942dedcfa0ce676f3632dd79c1e57fe0c53289498c98b4493ef9d78a1` |
| arch / user | `amd64/linux`, `User=1000:0` (unchanged) |
| base image | `python:3.12-slim` as it stood at the build: Python 3.12.16 on Debian 13.8. 1.4.0 has Python 3.12.14 on Debian 13.6 |
| build | Docker took every layer from its build cache, which the Phase 7 check build had filled (`hydrogen-model:phase7-check`, 2026-12-27 01:37 UTC) from the same Dockerfile, lock and gate scripts. The two images have identical layers |
| archive | 240M tar (21 members, 10 layers), sha256 `2f25fe1c6510eca8…` |
| package manifest | **53** files, all verified with `shasum -a 256 -c SHA256SUMS.txt` |
| environment | Lock and `requirements.in` identical to 1.4.0's. `pip freeze` is byte-identical to 1.4.0's `installed-packages.txt` (hash `4e3a3d955b80…`, unchanged since 1.2.0) |
| gates from the package | Both PASSED offline (`VERIFICATION PASSED`). Gate 2 pins 10 values for Guo: 8 model values and the metal and oxide names. Its SA-artefact block is skipped, as designed, because no scan CSVs ship |
| test suite | 1117 passed, 3 skipped, 1 xfailed on the clean export of `92f883e` (mace_env, py3.9), in 7 min 38 s. The skips are the staged-notebook test, which needs a git checkout, and two study-resolution tests, which need a `-results` folder |
| Zenodo deposit | `git archive` of `92f883e` holds `calculations/` (29 files) and `LICENSE`, 34 entries. Checked before the release |
| round-trip | **Not run as `docker rmi` + `docker load`.** The tar's `index.json` names digest `e9f5e309…`, the built image. No image was removed |

### Notebooks executed inside the image

Run offline, as the host uid, on an 8-core i9-9980HK, on a copy of the package's
`workspace/`. Every notebook ran without a cell error. The only warnings in their outputs
are the model's own notes that a temperature lies outside a data set's validated range,
plus one matplotlib note per notebook that the generic `cursive` family is missing. Of
the 216 PDFs, 214 embed only TeX Gyre Heros. The other two are `Proposal`'s
flux-vs-thickness panels, whose key reads "J ∝ 1/L" (or 1/δ). TeX Gyre Heros has no ∝, so
matplotlib's math text takes that one glyph from Computer Modern's symbol font, `Cmsy10`.

| notebook | result |
|---|---|
| `Surface_proposal` | passed, 60 s, 52 files in `Surface_proposal-results/` |
| `Proposal` | passed, 61 s, 52 files (1.4.0, with Levels 4 and 5: 145 s, 72 files) |
| `effect-of-pinholes` | passed, 68 s, including its own `J = (1-f) J_i + f J_p` assertion |
| `effect-of-pressure` | passed, 162 s |
| `effect-of-temperature` | passed, 195 s |
| `effect-of-downstream-oxide` | passed, 79 s (new in 2.0.0) |
| `effect-of-thickness` | passed, 595 s |

Together they wrote 216 panels, each as a PDF, a 600 dpi PNG and a caption. The study
report then ran from `workspace/`. It wrote `Guo_etal_2025/report/Guo_etal_2025_report.tex`,
reported `LaTeX (latexmk) not found` with the command to run, listed its `docs/` pointers
as missing, and exited 0, as the README says.

The five sensitivity and parallel-coordinates notebooks were not executed. "Notebook
execution — measured 2026-08-24" explains why they are not a smoke-level gate.

### Two edits made in the package, not in the source

- **Kernelspec.** Six of the twelve notebooks were saved under the local kernel `mace_env`:
  `Surface_proposal`, `effect-of-pressure`, `effect-of-temperature`, `effect-of-thickness`,
  `sensitivity_regime_L3L6` and `regime_parallel_coords_L3L6`. In the package their
  `kernelspec` names `python3`, and those two lines per notebook are the only difference
  from the commit. The source still names `mace_env`, so the next release needs the same
  fix.
- **README.** The package's README adds one paragraph, under "Version", naming the source
  commit and the kernelspec edit.

The scripts' default image tag is no longer a package edit: `container/scripts/` now
defaults to `hydrogen-model:2.0.0` in the source.

### Found while packaging

- **`git archive` no longer makes a build export.** Since `b03944f`, export-ignore limits
  `git archive` to `calculations/` and `LICENSE`. That is what the Zenodo deposit should
  hold, but it is not enough to build from. The export was made with
  `git checkout-index -a --prefix=<dir>/` instead, which writes every tracked file through
  the same filters as a checkout.
- **The base image moved under the same tag.** The lock pins the Python packages, and
  gate 1 checks Python 3.12.x, but neither pins `python:3.12-slim` itself. Rebuilding
  1.4.0's `Dockerfile` today gives Python 3.12.16, not 1.4.0's 3.12.14. This is why every
  release keeps its image tar.
- **The version strings had been stale since 1.1.0.** `pyproject.toml` said 1.1.0 through
  1.2.0–1.4.0, so the documentation site's title said 1.1.0. The source scripts defaulted to
  `hydrogen-model:1.2.0`. Both now say 2.0.0.
- **The source README lacked two releases of history.** "Changes since 1.2.0" and "since
  1.3.0" existed only in the shipped 1.3.0 and 1.4.0 READMEs. They are now in
  `container/README.md`, taken from the 1.4.0 package.
