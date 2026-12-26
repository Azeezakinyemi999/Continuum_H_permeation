# Warnings and caveats

Every warning in this documentation, collected in one place. Each section names
the page the warning belongs to and links back to it for the surrounding
argument. This page is the complete list: some warnings live only here, and the
pages that would otherwise repeat them summarise and link instead.

```{note}
These warnings were written to sit alongside the material they qualify. Read
them here for an overview of what can go wrong, but follow the link back
before acting on one — several are procedural and depend on where you are in
a workflow.
```

## Getting started

Source: {doc}`getting-started`

### Level 3 and L3L6 agree at 1 bar — and only there

```{warning}
**Level 3 and L3L6 agree at 1 bar, and only there.**
With the 1 µm Cr₂O₃ layer on 316L at 873 K and 1 bar, Level 3 gives `frac_oxide = 0.59`
(with the defect bypass at 0.41) and `PRF ≈ 35`, and the Level 6 family gives
`frac_oxide = 0.85`: both say the oxide controls the wall. That agreement is built in. Model 1's oxide constant is an *equivalent*
Henry constant, matched to the Sieverts data at $P_{cal} = 10^5$ Pa, the pressure the data were
taken at (see the `K_ox` section below), so the two oxide fluxes agree at 1 bar by construction.

Away from 1 bar they part company. The Henry oxide flux scales as $P$ and the Sieverts
one as $\sqrt{P}$, so Model 1's oxide is $\sqrt{P/P_{cal}}$ times as permeable as Model 2's:
1000× less at 0.1 Pa, 10× more at 100 bar. At 10³ Pa upstream, Level 3 already calls the
same wall defect-dominated (`frac_defect = 0.86`) while L3L6 still calls it oxide-limited.
Do not carry a conclusion from one model to the other; see
{doc}`theory/equilibrium-models` and {doc}`theory/two-models`.

Before this calibration, Model 1 read the Sieverts number as a Henry constant. That made
the oxide 316× too permeable at 1 bar; run that way today, Level 3 reports a
metal-limited wall with `PRF ≈ 1.09`. Results produced before the split, including
committed notebook outputs, carry that error.
```

### Both materials are extrapolated at the default operating point

```{warning}
**Both materials are extrapolated at the default operating point, and the
sensitivity analysis extrapolates much further — silently.** The Cr₂O₃ data carry
`temperature_range = [473, 773]` K and the 316L data `[468, 823]` K. The active
study runs at 873 K — past both ceilings — and the sensitivity sweeps run to
**1273 K**, 500 K past the oxide's.

Whether you are told depends on which entry point you use:

- `get_oxide_properties_at_T` and `get_metal_properties_at_T` check the range and
  print `Warning: Temperature 873K outside validated range [473, 773]K`. They use
  `print()`, not `warnings.warn`, so `simplefilter("ignore")` does **not**
  silence it. The metal's window was called `temp_range` and was read by nothing,
  so until recently only the oxide warned.
- `level3_model_wrapper` and `level3L6_model_wrapper` — the canonical entry
  points, and the ones the sensitivity analysis calls — compute $D_{ox}$ and
  $K_{ox}$ from raw parameters via `arrhenius` and never consult the range.
  They are **silent**.

So the workflow that extrapolates hardest is the one that warns least. Treat
oxide properties above 773 K as an Arrhenius extrapolation you have chosen, not
as validated data.
```

### `permeability` is apparent and needs its operating point

```{warning}
**`permeability` is an *apparent* permeability and must be quoted with its
operating point.** It is derived from the flux the level actually solved,

$$\Phi_{\text{app}} = \frac{J\,L_{\text{tot}}}{\sqrt{P_{\text{up}}} - \sqrt{P_{\text{down}}}}$$

so it carries the defect paths and the surface kinetics, and it can no longer
disagree with `flux`, `PRF` or `regime` — all of
them are now functions of the same flux.

What it is *not* is a material constant. It depends on the layer thicknesses, and
under Model 2 it depends on pressure as well. Report it with
$(T, P_{\text{up}}, P_{\text{down}})$ or not at all.

Do not try to reconstruct it from $D$ and $K$ products. In Model 1 there is no
stack permeability to reconstruct: the Henry oxide and the Sieverts metal are
dimensionally incommensurable, so no weighting combines them. See
{doc}`theory/permeability` for the four tiers of permeability this model
supports, and {doc}`theory/two-models` for why the two halves of the level ladder
differ.
```

### `PRF` is `nan` from the Level 3L6 wrapper

```{warning}
**`PRF` is `nan` from the L3L6 wrapper** at default parameters, though it is
finite from Level 3. The wrapper sets it to `nan` rather than computing a bare-metal
flux with surface kinetics. Use the Level 3 value when you need a
coating-effectiveness number.
```

## References

Source: {doc}`references`

### Quoted parameter values belong to the active study

```{warning}
Parameter values quoted in the theory chapters are the **active study's** real
configured values, regenerated from the running code. They are not illustrative
placeholders. But they are also specific to `Guo_etal_2025_316L` at its default
operating point — switching study changes them, and
`docs/_tools/worked_values.py` is what regenerates them. See
{doc}`how-to/switch-study`.
```

## Equilibrium models

Source: {doc}`theory/equilibrium-models`

### `K_ox` comes in two forms, and the Henry form is a calibration, not a measurement

```{warning}
A Henry constant and a Sieverts constant cannot share units, so the configuration
carries one of each:

| Form | Model | Config keys | Units of $K_{ox}$ |
|---|---|---|---|
| Henry, $C = K_{ox}P$ | 1 (L2a–L3, two-sided `model=1`) | `K_ox_henry_ref`, `H_sol_ox_henry` | mol m⁻³ Pa⁻¹ |
| Sieverts, $C = K_{ox}\sqrt{P}$ | 2 (L6 family, two-sided `model=2`) | `K_ox_ref`, `H_sol_ox` | mol m⁻³ Pa⁻⁰·⁵ |

**Only the Sieverts pair is a fit to data.** The Cr₂O₃ data are permeation measurements
reduced in Sieverts form: $D_{ox}$, $K_{ox}$ and $\Phi_{ox}$ at 673 K from Nemanič et al.
2023 (Table 3, Sample 4), and the activation energy $Q_p$ = 160 kJ/mol from a two-point fit
through that value and Tanaka et al. 2011 at 1273 K. (Stöver et al. 1986 report apparent
activation energies of 100–234 kJ/mol for oxidised Cr; the configuration used to take the
234 kJ/mol maximum, which overshoots Tanaka 500×.) Stöver et al. report that
"the transport mechanism seems to be of an atomic nature". Tanaka et al. (2011) measure a
½-power pressure dependence through dense Cr₂O₃. DFT (Chen et al. 2011; Connétable et al.
2025) finds interstitial atomic H, with molecular H₂ negligible. No measured solubility of
molecular H₂ in Cr₂O₃ was found. Where oxidised Cr or chromia-scaled alloys show flux
linear in $P$ (Nemanič et al. 2023, Fig. 5; Strehlow & Savage 1974; the INL Incoloy 800H data),
the authors attribute it to surface reactions or to defects, not to molecular dissolution.
In this model's terms that is Model 2 with a slow surface step.

So the Henry pair is an **equivalent** constant. It is chosen so that Model 1's intact oxide
passes the same flux as the Sieverts fit at a calibration pressure $P_{cal}$:

$$K^{H}_{ox,\mathrm{ref}} = \frac{K^{S}_{ox,\mathrm{ref}}}{\sqrt{P_{cal}}}, \qquad
\Delta H^{H}_{sol} = \Delta H^{S}_{sol}$$

$D_{ox}$ is shared, and only $D_{ox}K_{ox}$ enters a steady-state flux, so matching $K$
matches the permeability at every temperature.

**$P_{cal} = 10^5$ Pa is the pressure of the data.** Nemanič et al. measured at 25–1000 mbar,
but after oxidation only the ~1 bar point rose above background, and their oxide permeabilities
(Table 3) are that flux normalised by $\sqrt{p}$. This gives
$K^{H}_{ox,\mathrm{ref}} = 1.12\times10^{-3}$ mol m⁻³ Pa⁻¹ at 673 K. The Level 3 SA range for
`K_ox_henry_ref` still spans $P_{cal}$ from $10^3$ to $10^5$ Pa. That keeps room for a different
source and for the sample-to-sample scatter, which Nemanič et al. put at a factor of 5 in
oxide permeability (Samples 3 and 4).

The evidence favours atomic transport, so for Cr₂O₃ Model 2 is the physically preferred
description. Model 1 remains useful as a limiting case and for comparison with earlier
Model 1 results.
```

## Level 1 — the perfect metal

Source: {doc}`theory/level1-metal`

### The stored `Phi_ref` is not the permeability the model uses

```{warning}
**The stored `Phi_ref` is not the permeability the model uses.** The
configuration asserts the invariant in its own notes field — `Phi_ref = D_ref *
Ks_ref` — but the values do not satisfy it:

| | stored $\Phi_{\text{ref}}$ | $D_{\text{ref}}K_{\text{ref}}$ | disagreement |
|---|---|---|---|
| 316L metal | 1.0000e-12 | 1.0920e-12 | 9.2% |

The oxide used to disagree too (18.7%), because its diffusivity was taken from a
different sample (Nemanič 2023 Sample 3) than its permeability (Sample 4). It now uses
Sample 4 throughout, and $D_{\text{ref}}K_{\text{ref}} = \Phi_{\text{ref}}$ = 3.4e-19.

The activation energies, by contrast, satisfy their derived relations *exactly*:
$Q_p = E_D + \Delta H_s$ (61750 = 52102 + 9648) and
$Q_{p,ox} = E_{D,ox} + \Delta H_{sol,ox}$ (160000 = 70434 + 89566). The energies were obtained by
arithmetic; the pre-factors were taken from separately reported and independently
rounded measurements.

No computed result is affected, because `Phi_ref`, `Phi_ox_ref`, `Q_p` and
`Q_p_ox_J_per_mol` are **read by no solver** — the model always works from the
`*_ref` + activation-energy pair. But anyone quoting `Phi_ref` from the
configuration is reporting a permeability that differs from the model's by the
amounts above, so cite $D_{\text{ref}}K_{s,\text{ref}}$ instead.
```

## Level 2 — the oxide layer

Source: {doc}`theory/level2-oxide`

### Always check the `converged` flag

```{warning}
**Always check the `converged` flag.** `solve_interface_pressure` has three
fallback paths that return a plausible-looking result without solving anything:

- a degenerate early return setting $P_{\text{int}} = P_{\text{down}} + \epsilon$
- invalid bounds ($P_{\min} \geq P_{\max}$), which falls back to the geometric
  mean $\sqrt{P_{\text{up}}P_{\text{down}}}$
- $f$ having the same sign at both ends, which sets $P_{\text{int}} = P_{\min}$

Each returns `'converged': False`, and the returned `flux` is computed from that
unsolved interface pressure. Nothing raises. A caller that ignores the flag can
silently use a fabricated answer, so treat `converged` as part of the result, not
as diagnostics.
```

## Level 6 — surface kinetics

Source: {doc}`theory/level6-surface-kinetics`

### `fraction_surface` is local: it measures what speeding the surface up would gain

```{warning}
**`fraction_surface` and `rate_limiting` are local measures.** Every resistance
fraction is a degree of rate control, $X_i = \partial\ln J/\partial\ln k_i$,
evaluated at the *solved* operating point: it answers "if this step alone were made
a little faster, how much would the flux rise?" It does not answer "how much flux was
lost relative to an infinitely fast surface?", which is a global comparison.

The two can differ. The surface acts by **depressing the effective upstream
pressure**, and on the 316L bare metal at 873 K it costs a factor of 9.2 in flux
while carrying 46% of the rate control, a hair less than the metal's 54%, so
`rate_limiting` reads `metal`. Both statements are true: the surface and the metal
are similarly slow, and removing the surface step altogether would help a lot.

If you want the global cost of surface kinetics, compare fluxes with and without
them, or inspect $\theta$ against $\theta_{eq}$, or read `eta_surf`.
`permeability` is derived from the same flux, so it moves with the surface only as
the flux moves, and it remains an apparent value that means nothing without its
operating point ({doc}`theory/permeability`).
```

## Two models of four levels each

Source: {doc}`theory/two-models`

### L3-vs-L3L6 differences mix surface kinetics with a change of oxide law

```{warning}
The 30% lower flux of L3L6 against Level 3 at the default point (a factor of 1.44),
and the rise in `frac_oxide` from 0.59 to 0.85 between them, are **not** measurements
of what surface kinetics cost. They are a change of surface model *and* a change of
oxide sorption law, reported together. {doc}`theory/level6-surface-kinetics` works
through both, and shows that most of the flux gap is the bare-metal surface under the
pinholes. The two oxides agree at 1 bar only because of the `K_ox` calibration recorded
in {doc}`theory/equilibrium-models`.

If you want the cost of finite dissociation on its own, compare L1 against L1L6.
```

## How-to: sensitivity analysis

Source: {doc}`how-to/sensitivity-analysis`

### Presets suppress the very parameters they pin

```{warning}
**Presets suppress the very parameters they pin.** A preset narrows or fixes
parameter ranges to steer the sampling. A parameter that has been narrowed cannot
show sensitivity, because it barely varies — so a low score for a
preset-suppressed parameter carries no information at all.

Always check a parameter's range in the preset before concluding it does not
matter. `presets_without(presets, 'name')` removes a parameter from the sampled
set so it can be pinned through `fixed_params` instead, which is the supported
way to take something out of competition deliberately.
```

### The default `n_dummy=3` is too small and inflates every margin

```{warning}
**The default `n_dummy=3` is too small, and it inflates every margin.** With
only three dummies the maximum underestimates the true noise ceiling.

Measured on the defect-regime clusters of the v1.4.0 analysis, before Levels 4 and 5
were removed, raising `n_dummy` from 3 to 20 lifted the floor by 9–34% and cut the
number of parameters scoring above 1.0× the floor **from 21 to 8**. Two thirds of the
apparently significant parameters were noise. It has not been re-measured on the
Level 3 clusters; the mechanism — too few dummies underestimate the noise ceiling —
does not depend on the level.

Pass `n_dummy >= 20` for anything that will be published. The shipped default is
convenient for exploration, not defensible for a result.
```

### The sweep range extrapolates past the oxide's validated window

```{warning}
That operating range extrapolates well past the oxide's validated window of
[473, 773] K, and the wrappers used by this pipeline do not warn about it — see
{doc}`getting-started`.
```

### Run the SA notebooks before the parallel-coordinates ones

```{warning}
**Run the SA notebooks before the parallel-coordinates ones.** The SA notebooks
write scan CSVs into `sa_results*/`, which is gitignored; the
parallel-coordinates notebooks only *read* those files and cannot regenerate
them. On a fresh clone the visualisation notebooks will fail until the scans have
been produced.
```

## How-to: switch study

Source: {doc}`how-to/switch-study`

### What the verifier reports on the active study

```{warning}
On the 316L study (`Guo_etal_2025/`) `check_against_config()` currently reports
**clean**. It also lists two presets that sample on purpose outside `CONDITIONS`: the
L3 and L3L6 `oxide` presets draw `metal_thickness` from [5e-05, 5e-04] m, which extends
below `CONDITIONS['L_metal_range']` = (1e-04, 5e-03) m. That is deliberate regime
targeting, listed so it is seen.

A default outside its sweep range would mean the sensitivity analysis never evaluates
the nominal case, so either the default or the range is wrong. If a new study reports
one, resolve it before trusting a sensitivity result on that parameter.
```

## The study configuration file

Source: {doc}`config-file`

### Never hardcode a number into `DEFAULT_PARAMS_*`

```{warning}
**Never hardcode a number into `DEFAULT_PARAMS_*`.** Those dicts exist to be
derived; a literal there is a second copy of a value that already lives in
`METALS`/`OXIDES`/`CONDITIONS`, and the two will diverge. They already did once:
when the defaults were hand-copied, the defect area fractions, the operating
temperature and both surface equilibrium constants disagreed with the material
blocks above them by up to six orders of magnitude, silently. Change the source
dict instead.
```

### `sample_thickness` is provenance, not the wall being simulated

```{warning}
**`sample_thickness` records the specimen the measurements came from, and is not
the wall thickness.** Both materials carry one: `METALS[...]['sample_thickness']`
is a *list* of specimen thicknesses, e.g. `[5e-3]`, and
`OXIDES[...]['sample_thickness']` is the scalar the oxide data were taken on, e.g.
`4.8e-08`. Neither is what the model builds.

The wall comes from `CONDITIONS` — `L_metal` and `L_oxide` — which is the authority
for the operating point, and `build_simulation_config` injects `L_oxide` into the
oxide dict as `thickness`. Wiring a `sample_thickness` into a model call passes a
list where a float is expected and poisons every result; `check_against_config`
exists partly to catch that class of mistake.

Quoting a barrier thickness from the material block therefore describes somebody
else's coupon, not the wall you simulated. Earlier revisions of this file kept an
independent `OXIDES[...]['thickness']` alongside `CONDITIONS['L_oxide']`, and in the
shipped studies the two differed by more than an order of magnitude — 48 nm against
1 µm. That second copy has been removed; the provenance value survives under its own
name precisely so it can no longer be mistaken for the simulated layer.
```

### The first entry wins, so add new materials at the bottom

```{warning}
**The first entry wins, so add new materials at the bottom.** Dicts preserve
insertion order, so `ACTIVE_METAL` is the first literal in the `METALS` block.
Inserting a second alloy *above* the current one silently re-points every
derived default, every sweep range and every model call at the new entry while
the rest of the file looks unchanged.
```
