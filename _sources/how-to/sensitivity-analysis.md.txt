# How to run a regime-stratified sensitivity analysis

## What this answers, and why it is stratified

A sensitivity analysis asks: if each input is wiggled, how much does the output
wiggle? Which parameters actually matter?

The twist here is that **the answer depends on which regime the system is in**.
Under `L3L6` the intact wall is three resistances in series:

```text
   gas ──[ R_surface ]──[ R_oxide ]──[ R_metal ]──> downstream
          dissociation     oxide        metal
                         diffusion    diffusion
```

Whichever is largest is the bottleneck, and that is the regime. Surface-kinetics
parameters matter in the surface regime; metal-transport parameters matter in the
metal regime. Level 3 has no surface step, but its oxide defects add a third way
through: hydrogen that bypasses the intact oxide through pinholes, cracks and oxide
grain boundaries. When that bypass carries the largest share, the regime is `defect`. A conventional SA averages over all regimes and reports a blend
that describes none of them. This pipeline computes sensitivity **separately
within each regime**.

| Model | Regimes |
|---|---|
| L3L6 | `surface`, `oxide`, `metal` |
| L3 (no surface kinetics) | `oxide`, `metal`, `defect` |

## The pipeline

```text
STAGE 1 — targeted sampling, once per regime preset
  ┌──────────────────────────────────────────────────────┐
  │  LHS draw from the preset's ranges                   │
  │        ↓                                             │
  │  run the model (level3L6_model_wrapper, or           │
  │                 level3_model_wrapper)                │
  │        ↓                                             │
  │  label the regime  (assign_regime, or                │
  │                     assign_regime_L3: argmax of      │
  │                     the resistance fractions)        │
  │        ↓                                             │
  │  keep the row only if label == target regime         │
  └──────────────────────────────────────────────────────┘
        ↓  three clusters: metal / surface / oxide  (L3: metal / oxide / defect)
STAGE 2 — given-data SA (PAWN + Borgonovo δ) on each cluster
        ↓
STAGE 3 — compare regimes side by side
```

```{important}
**Regime labelling is not a stage that runs first.** It is one line invoked once
per draw, immediately after that draw's model run, nested inside Stage 1's loop.
It cannot run earlier: labelling needs the resistance fractions, which exist only
after a model run, which exists only after a parameter draw.
```

### Why the sampling has to be aimed

An untargeted draw over the default ranges reaches every regime, but unevenly. In
1500 Latin-hypercube draws (seed 42, temperature drawn over 573–1273 K) `L3L6`
lands surface / oxide / metal at 47 / 28 / 25%, and Level 3 lands defect / oxide /
metal at 56 / 25 / 19%. The shares move with temperature, so a scan sized for one
regime over- or under-fills the others.

Each regime therefore gets a *preset*: a set of parameter ranges biased toward
producing that regime, with every draw still labelled and filtered on its actual
computed regime, so no row is assumed into its cluster. The surface, oxide and
defect presets do concentrate their draws: in 250-draw probes at 773, 1073 and
1273 K (seed 42) they land in their own regime 86–97% (`L3L6` surface and oxide),
29–54% (Level 3 oxide) and 91–100% (Level 3 defect) of the time. The metal preset
is the full default range in both models, so its yield is just the untargeted
share: 26–31% under `L3L6` and 14–33% under Level 3. Phase 1 prints these probe
yields on every run; read them there rather than from this page.

### Why not Morris or Sobol

Both need a *structured* sample — Morris needs intact trajectories, Sobol needs
paired Saltelli matrices — and filtering such a sample by regime destroys the
design that makes the estimator valid. A regime-conditioned Sobol would have to
resample a rectangular sub-box and accept leakage across a curved regime
boundary. Given-data estimators need no design at all, so they are strictly
better suited here. That path was removed; this pipeline is given-data only, and
consequently produces **no variance decomposition** — there are no S1/ST shares
and no pairwise interaction terms.

## The two estimators

| Method | Question it answers | Mechanism |
|---|---|---|
| **PAWN** | How much does the output *distribution shape* change when this input is pinned? | Kolmogorov–Smirnov distance between conditioned and unconditioned CDFs |
| **Borgonovo δ** | How much does the output *density* shift when this input is pinned? | Area between conditioned and unconditioned densities, δ ∈ [0,1] |

Both are moment-independent and valid on arbitrary scattered points, which is
exactly what a regime-filtered cluster is.

```{note}
**Flux is analysed as log₁₀(flux).** Flux spans many orders of magnitude (19
decades across 1500 untargeted `L3L6` draws, 18 under Level 3), and density-based estimators get hijacked by a few enormous values — δ came out
as 46 and −93389 in early runs, impossible for an index defined on [0,1]. Taking
the logarithm asks what controls the *order of magnitude* of flux, which is the
question worth answering anyway. `theta` is bounded but spans decades too, so it is
analysed as `log10(theta / (1 - theta))`. Controlled by `LOG_METRICS_DEFAULT`, currently
`('flux', 'permeability')`, and `LOGIT_METRICS_DEFAULT`, currently `('theta',)`. Level 3
has no `theta`; its metrics are `REGIME_SA_METRICS_L3` = `flux`, `permeability`, `PRF`,
all three taken as logarithms (`LOG_METRICS_L3`).
```

## Sizing the draws

Cluster size is chosen adaptively rather than fixed. `size_draws_for_target`
runs a short probe (`probe_n=250`) per preset to measure its yield — what
fraction of draws actually land in the target regime — then scales up to reach
`target_cluster=5000` rows (`TARGET_CLUSTER_SIZE`), with a `safety=1.15` margin and an `n_max=200000`
cap. `run_targeted_regime_scans(N_per_regime=None)` invokes this automatically
and enforces `min_cluster=300`.

```{note}
Earlier versions of this workflow referred to a `DEFAULT_N_PER_REGIME` constant.
It no longer exists — the adaptive sizing above replaced it.
```

## Reading the results honestly

This is the part to read before interpreting any table.

### The dummy parameter sets the significance threshold

Neither δ nor PAWN returns zero for an input that does nothing; both are
finite-sample estimates and their noise does not average to exactly zero. The
standard remedy, from the PAWN authors themselves, is to include a **dummy
parameter** the model never sees and treat its index as the noise floor. Inputs
scoring appreciably above the dummy are resolved as sensitive; the rest are not
resolved.

`givendata_sensitivity_by_regime(..., n_dummy=N)` implements this, reporting
`floor` / `delta_over_floor` for δ and `floor_pawn` / `pawn_over_floor` for PAWN.
Because each floor is the maximum over the dummies, it is an order statistic over
`n_dummy` samples and rises with `n_dummy`; the default and both notebooks use 20,
so floors compare between runs.

The two floors behave differently with cluster size. On a synthetic test δ's floor
went 0.13, 0.08, 0.08, 0.07 at n = 500, 1500, 3000, 6000 — its kernel-density bias
does not shrink — while PAWN's went 0.13, 0.075, 0.05, 0.036, roughly as $1/\sqrt{n}$.
So δ cannot resolve an effect much below 0.07 however large the cluster, and at the
5000-row clusters used here PAWN is the more discriminating of the two.

### Below the floor does not mean "no physical effect"

This is the caveat most easily got wrong. Puy, Lo Piano & Saltelli (2020) ran a
sensitivity analysis *of PAWN* and found that on the Morris test function, inputs
that are genuinely influential but act **purely through interactions** cannot be
distinguished from a dummy:

> the PAWN index might be incapable to differentiate between non-influential
> model inputs and influential model inputs whose effect in the model output is
> fully through interactions

So a below-floor score means *undetected by this estimator on this sample*, not
*no effect*.

**A worked example from this model.** A pinhole exposes bare metal, so hydrogen
enters there as though the oxide were absent — which is exactly how the defect path
is constructed. How much that bypass buys depends on how much resistance the oxide
was contributing, so the effect of `f_pinhole` is *interactive*. Sweep it over its
range (10⁻⁵ to 0.1) at Level 3 with everything else at the default. On the default
wall, whose 1 µm oxide is the bottleneck, the flux rises by a factor of 6.2 (0.79
decades) and the label turns from `oxide` to `defect`. Thin the same oxide to 10 nm,
which makes the wall metal-limited, and the same sweep moves the flux by 3% (0.014
decades): the oxide was never the bottleneck, so bypassing it gains almost nothing.

So `f_pinhole` can score at or below the floor in a metal cluster and still matter a
great deal elsewhere. Concluding from the metal cluster that pinholes do not matter
would be wrong; an interaction-driven input with a small marginal effect is precisely
the documented blind spot. The regime stratification is what keeps its large effect
in the oxide and defect regimes visible; a blended SA would have averaged it away.

### High dimensionality is a flagged risk

Puy et al. also report that PAWN "especially underperformed" on test functions
with 8 and 20 inputs, and raise this as a red flag for models with tens of
parameters. This pipeline varies **24** under `L3L6` and 16 under Level 3. Treat PAWN
rankings as corroborating evidence alongside δ, not as a standalone verdict.

## What is varied, and what is not

| | L3 | L3L6 |
|---|---|---|
| parameters with defaults | 20 | 30 |
| parameters with a range | 17 | 25 |
| parameters actually swept | 16 | **24** |

The difference between the last two rows is `temperature`. It has a range
(573–1273 K), but the notebooks pin it: each runs isothermally at 773, 1073 and
1273 K (`DEFAULT_SWEEP_TEMPERATURES`) and removes it from the sampled set with
`presets_without(..., 'temperature')`. The other parameters never swept are
`P_downstream` and the reference temperatures — `T_ref_metal`, `T_ref_oxide`, and
under `L3L6` also `T_ref_surface`, `T_ref_surface_metal` — which are held **fixed**
and appear in no range.

```{note}
This is deliberate, not an oversight. In
$X(T) = X_{\text{ref}}\exp[-E/R\,(1/T - 1/T_{\text{ref}})]$, the reference
temperature is *measurement metadata* — the temperature at which the reference
value was measured — and it is redundant with $X_{\text{ref}}$ through the
prefactor $A = X_{\text{ref}}\exp(E/RT_{\text{ref}})$. Varying it independently
injects an artificial prefactor sweep of three to four orders of magnitude.

Property uncertainty is captured through the `*_ref` values and the activation
energies instead.
```

## Validate the configuration first

```python
from calculations.sensitivity import check_against_config
check_against_config()
```

On the active study this reports **clean**, then lists two presets that sample
outside `CONDITIONS` on purpose: the `oxide` presets of `L3L6` and Level 3 draw
`metal_thickness` from 5×10⁻⁵ to 5×10⁻⁴ m, below the study's 10⁻⁴–5×10⁻³ m, to
make the metal fast enough for the oxide to limit. A problem it can report is a
default outside its own sweep range, which means the nominal case is never
evaluated; resolve any such problem before trusting a sensitivity result on that
parameter. See {doc}`switch-study`.

## Stage-to-code map

| Stage | Functions in `calculations.sensitivity` |
|---|---|
| label a draw | `assign_regime`, `assign_regime_L3`, `level3L6_model_wrapper(return_full_record=True)` |
| targeted scans | `REGIME_PRESETS`, `REGIME_PRESETS_L3`, `size_draws_for_target`, `run_global_lhs_scan`, `run_targeted_regime_scans`, `load_regime_scans`, `partition_by_regime`, `plot_regime_exploration` |
| given-data SA | `givendata_sensitivity_by_regime`, `summarize_givendata`, `plot_givendata_results` |
| geometry | `plot_regime_geometry` |
| compare regimes | `regime_comparison_matrix`, `plot_regime_comparison_heatmap` |
| parallel coordinates | `parallel_coordinates_samples`, `parallel_coordinates_sensitivity`, `top_drivers` |
| utilities | `presets_without`, `check_against_config` |

All verified to exist.

## Notebooks and outputs

The analysis runs in `sensitivity_regime_L3L6.ipynb` and its Level 3 counterpart
`sensitivity_regime_L3.ipynb`; the parallel-coordinates views live in
`regime_parallel_coords_L3L6.ipynb` and `regime_parallel_coords_L3.ipynb`.

Each writes its figures into its own folder beside it — `sensitivity_regime_L3L6.ipynb`
→ `sensitivity_regime_L3L6-results/`, and the others likewise —
via `calculations.plotting.output.results_dir()`, resolved against the working directory. The
scan CSVs are separate and stay in `sa_results/` (`L3L6`) and `sa_results_L3/` (Level 3),
because they are read by a *different* notebook than the one that writes them.

Scans are cached on disk so a re-run does not repeat the model evaluations —
`load_regime_scans` picks up an existing set. Given-data SA adds no model
evaluations at all: it runs on the rows Stage 1 already produced.
