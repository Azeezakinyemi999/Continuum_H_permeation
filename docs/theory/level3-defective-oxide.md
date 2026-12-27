# Level 3 — the defective oxide

```{note}
**Model 1.** Dissociation sits at the oxide/metal interface, so the oxide carries
intact H₂ under Henry's law. The Level 6 family makes a different choice — see
{doc}`two-models` before comparing results across the two.
```

## Purpose

Real oxide layers are not continuous. They contain pinholes where the coating never
formed or spalled off, cracks from thermal cycling and growth stress, and grain
boundaries that conduct faster than the oxide lattice. Level 3 adds those paths. It is
the highest level of Model 1: a defective oxide on a perfect metal.

The standard claim about coating defects is that a tiny area fraction dominates
transport. That claim is **conditional**, and the condition is the subject of this
chapter.

**What it cannot tell you.** The metal beneath every path is a perfect lattice, with a
diffusivity that is a pure material constant; no level of the model changes that. For
the active study the metal carries only about 0.06% of the rate control on the intact
path (the oxide carries the rest), but it is the only layer under the pinholes, which
pass 35% of the flux, so its lattice diffusivity still matters. Dissociation is still
infinitely fast, which {doc}`level6-surface-kinetics` addresses.

## At a glance

| | |
|---|---|
| **Inputs** | Level 2b inputs, plus `area_fraction`, defect `type`, and per-type modifiers |
| **Outputs** | `flux_total`, `flux_*_contribution`, `flux_*_per_area`, `defect_enhancement_factor`, `dominant_path`, `PRF`, `PRF_perfect`; from the wrapper also `frac_oxide`, `frac_metal`, `frac_defect`, `regime` |
| **Code** | [`parallel_oxide_defect_paths`](../api/parallel_oxide_defect_paths); `level3_model_wrapper` in [`sensitivity`](../api/sensitivity), the canonical entry point |
| **Solver** | One Level 2b solve per path; no new solver |

## Concepts

### The parallel-path model

Divide the wall's area into intact and defective regions,
$f_{\text{intact}} + f_{\text{defect}} = 1$. Each region passes its own flux per unit
area, and the total flux per unit wall area is the area-weighted sum:

$$\boxed{\;J_{\text{total}} = j_{\text{intact}}f_{\text{intact}} + j_{\text{defect}}f_{\text{defect}}\;}$$

```{important}
This is an **additive** combination, not a reciprocal one. Parallel electrical resistors
combine as $1/R = \sum 1/R_i$; parallel permeation paths combine as $J = \sum j_i f_i$.
The difference is that flux is extensive — two paths side by side carry the sum of what
each carries — whereas resistance is intensive.

Getting this backwards is a natural mistake for anyone carrying the resistance analogy
over from Level 2, where the layers really are in series. Figure 3 in {doc}`../overview`
draws the distinction.
```

Rearranging for a single defect type makes the leverage explicit:

$$J_{\text{total}} = j_{\text{intact}} + \left(j_{\text{defect}} - j_{\text{intact}}\right)f_{\text{defect}}$$

$$\eta \equiv \frac{J_{\text{total}}}{j_{\text{intact}}}
= 1 + \left(\frac{j_{\text{defect}}}{j_{\text{intact}}} - 1\right)f_{\text{defect}}$$

So the enhancement depends on the *contrast* $j_{\text{defect}}/j_{\text{intact}}$
multiplied by the area fraction. A small fraction matters only when the contrast is
large.

### The three defect types

Each is modelled by re-running the Level 2 series solve with one property modified,
rather than by a separate physical model:

```{figure} ../figures/schematic-defect-paths.svg
:alt: Four small cross-sections of gas, oxide and metal, showing an intact oxide, a crack, an oxide grain boundary and a pinhole.
:width: 100%

**Schematic 4.** The paths through a defective oxide, each on the same perfect metal.
Each is a separate path, and the total flux adds them up, weighted by area: (i) the
intact oxide at full thickness, (ii) a crack, where the oxide is thinner, (iii) an
oxide grain boundary, a faster path through the oxide, and (iv) a pinhole, where there
is no oxide at all and the gas meets the metal.
```

| Type | Physical picture | Implementation | Configured |
|---|---|---|---|
| Pinhole | oxide absent; gas meets bare metal | Level 1 metal-only flux | $f = 0.01$ |
| Crack | oxide locally thinner | Level 2b with $L_{\text{crack}} = \phi L_{ox}$ | $f = 0.005$, $\phi = 0.1$ |
| Oxide grain boundary | faster diffusion path through the oxide | Level 2b with $D_{gb} = \psi D_{ox}$ | $f = 0.005$, $\psi = 10$ |

The three fractions sum to the declared total, `area_fraction = 0.02` — verified to hold
exactly for the active study. They are independent populations, so a wall can carry all
three at once, and `calculate_mixed_defect_flux_L6` exists for that case at Level 6.

### When do defects actually matter?

```{figure} ../figures/fig-11-level3-threshold.svg
:alt: The defect takeover fraction moving three decades between two oxide qualities.
:width: 100%

**Figure 11.** Look at how far the two open markers are apart. The takeover point — where
the defect path carries as much flux as the whole intact area — moves by orders of
magnitude with the quality of the coating. **A threshold quoted without its oxide is
meaningless**, and the better the oxide, the smaller the defect fraction that ruins it.
```

Here is the conditional claim made concrete. Holding the defect population fixed at the
configured 2% and varying only the intact oxide thickness:

| $L_{ox}$ | $j_{\text{defect}}/j_{\text{intact}}$ | defect share of flux | $\eta$ | PRF | PRF if perfect |
|---|---|---|---|---|---|
| 1 µm (as configured) | 33.62 | 40.69% | 1.652 | 34.81 | 57.52 |
| 48 µm (×48) | 1385 | 96.58% | 28.68 | 96.23 | 2760 |
| 4.8 mm (×4800) | 1.380×10⁵ | 99.96% | 2761 | 99.96 | 2.76×10⁵ |

Read the third column against the fact that the defects occupy **2% of the area in every
row**. At the configured thickness they already carry 41% of the flux, twenty times their
area share. At 48 µm they carry 97%, and at 4.8 mm 99.96%: the coating has become a sieve
whose PRF can never exceed about 100, set by the 1% of pinholes.

```{important}
**Defect leverage is a property of the barrier, not of the defects.** The reason 2% of
the area can carry 41% of the flux is that the intact path is good at its job; the defect
path wins by comparison. When the intact oxide is more permeable than the metal
underneath it there is nothing for a defect to short-circuit, and
$j_{\text{defect}} \approx j_{\text{intact}}$. The active study's 1 µm layer passes 58×
less than the metal alone, so the defects have real leverage.

So for the active study, Level 3 changes the answer substantially: $\eta = 1.652$, and PRF
falls from a perfect-coating 57.5 to an achieved 34.8. **That is a statement about this
operating point, not about defects in general**, and it rests on a calibrated, not measured, oxide
constant: the Model 1 `K_ox` is an equivalent Henry constant matched to Sieverts-form data
at $P_{cal} = 10^5$ Pa (see {doc}`../caveats`). A calibration at a lower pressure makes
the intact oxide a better barrier and gives the defects more leverage.
```

The last two columns separate two different questions. `PRF_perfect` is what the coating
*could* deliver if it were flawless; `PRF` is what it actually delivers. At 4.8 mm the
defects cost almost all of the achievable protection (100 against 276,000); at 48 µm they
cost 97% (96 against 2,760); even at the configured 1 µm they cost 40% (35 against 58). That is the regime where defect control is worth engineering
effort.

### Permeation Reduction Factor

$$\mathrm{PRF} = \frac{J_{\text{bare metal}}}{J_{\text{coated}}}$$

PRF is the coating-effectiveness metric: how many times less hydrogen crosses because
the coating is there. PRF = 1 means no benefit, PRF = 100 means a hundredfold reduction.
`calculate_PRF` returns both the achieved `PRF` and `PRF_perfect` for the same oxide
without defects, so the gap between them attributes the shortfall to the defects
specifically.

The canonical wrapper's `flux_bare_metal` is the Level 1 flux of the same metal,
`4.327598e-06`, so its `PRF` is the same number as `calculate_PRF`'s, 34.81. PRF stays
finite here but is `nan` from the L3L6 wrapper, so use the Level 3 value when you need a
coating number.

### Reading the resistance fractions

`level3_model_wrapper` reports three fractions which sum to exactly 1:

```text
frac_oxide    0.592730
frac_metal    0.000358
frac_defect   0.406911
sum           1.000000000
```

```{important}
These are not three of a kind. `frac_oxide` and `frac_metal` describe a **series**
split — which of the two layers controls the flux on the intact path — while
`frac_defect` describes a **parallel** split: the share of flux that bypasses the
intact oxide entirely.

The code makes them commensurable deliberately, by scaling the series split by
the share of flux that actually travels the series path. That is what allows all
three to sum to 1 and lets the parallel axis compete directly against the two
series terms when `assign_regime_L3` picks a winner.

The series split is each layer's **degree of rate control**,
$X_i = \partial\ln J/\partial\ln k_i$ for that layer's permeance
(`series_rate_control_L3`). The oxide is linear in $P$ and the metal in
$\sqrt{P}$, so the share of the *pressure* each drops is not their share of
the control: with $P_{\text{down}} = 0$,

$$X_{ox} = \frac{P_{up} - P_{int}}{P_{up} + P_{int}},$$

and the layers hand over at $P_{int} = P_{up}/3$, not $P_{up}/2$. The metal's
differential resistance here is the $2L\sqrt{P}/(DK_s)$ form of
`calculate_metal_resistance`, evaluated at the solved interface pressure, where
it is exact. Level 2b's `resistance_ratio` evaluates that
form at the upstream pressure instead, so the two diagnostics should not be
expected to agree numerically.
```

For the active study `frac_oxide = 0.59`: the oxide carries most of the rate control, so
the wrapper's `regime = oxide`. But the defect bypass is close behind at 41%, and the
metal keeps only 0.04%. The oxide is so good a barrier at 873 K that 2% of defect area
carries 41% of the flux, and half as many defects again — 3% of the area instead of
2% — tips the label to `defect`.

The wrapper's `regime` is the largest of these three fractions. The direct solver's
`regime` is the hierarchical label described under *Design choices*; the two are
different readings of the same wall and use different words.

## Procedure

In the order the code runs it:

1. Read `area_fraction` as $f_{\text{defect}}$, defaulting to 0.01, and set
   $f_{\text{intact}} = 1 - f_{\text{defect}}$.
2. Validate $0 \le f_{\text{defect}} \le 1$ and raise otherwise.
3. **Intact path** — run the full Level 2b series solve, giving $j_{\text{intact}}$.
4. **Defect path** — `calculate_defect_path_flux`, branching on `type`: a pinhole is the
   bare-metal Level 1 flux, a crack is Level 2b with $L_{ox}$ scaled by
   `thickness_factor`, a grain boundary is Level 2b with $D_{ox}$ scaled.
5. Weight each by its area fraction to get the two `*_contribution` values.
6. Sum them into `flux_total`.
7. Compare the contributions to set `dominant_path`.
8. Form `defect_enhancement_factor` $= J_{\text{total}}/j_{\text{intact}}$.
9. Classify hierarchically with `classify_regime_level3`.

## Design choices

**Why defect types are re-runs rather than separate models.** A pinhole, a crack and a
fast grain boundary differ only in which property of the same transport problem is
modified. Writing three physical models would triple the surface area for a bug and
guarantee they drift apart; re-running the Level 2 solve with one property changed keeps
exactly one series solver in the codebase.

**Why the regime label is hierarchical.** `regime` reads
`oxide_limited/regime_intact_oxide`: tier 1 resolved to `oxide_limited` (resistance ratio
1.7×10³, far above the threshold of 10), so the defect-versus-intact comparison was
applied, and the intact area still carries the larger share (59% against 41%). At 48 µm
the defects carry 97% and the label becomes `oxide_limited/defect_limited`. The comparison only ever subdivides an oxide-limited wall; below that
threshold a reader looking for a defect verdict in `regime` will not find one, which
{py:mod}`calculations.classify_regime` explains. `dominant_path` reports `intact_oxide`
here.

**Why both `PRF` and `PRF_perfect` are returned.** One number cannot answer both "is
this coating worth having" and "how much is the defect population costing me". Returning
the pair makes the attribution explicit instead of leaving it to be reconstructed.

## Checks and failure modes

| Check | Expected | Where |
|---|---|---|
| $J_{\text{total}}$ equals the area-weighted sum | exact | `check_equations.py` — *L3: J_total = sum* |
| contributions sum to the total | exact | *L3: contributions sum* |
| $f_{\text{defect}} \to 0$ recovers Level 2b | `7.523759e-08` both | *L3 → L2b* |
| component fractions sum to the declared total | $0.01 + 0.005 + 0.005 = 0.02$ | `worked_values.py` |
| $\eta \ge 1$ whenever $j_{\text{defect}} \ge j_{\text{intact}}$ | monotone | holds across all three thicknesses |

```{important}
**The returned key is `defect_enhancement_factor`, not `enhancement_factor`.** There is
no key by the shorter name, so `result.get('enhancement_factor', ...)` silently returns
your default — which is how a `nan` found its way into a draft of this chapter.

Note also the two flux pairs. `flux_*_per_area` is the local flux density in each
region; `flux_*_contribution` is that density multiplied by the region's area fraction.
Only the contributions sum to `flux_total`. Comparing a per-area value against a
contribution understates the defect path by a factor of $1/f$.
```

| Symptom | Meaning |
|---|---|
| `ValueError`: area fraction must be 0–1 | A fraction outside $[0,1]$ reached the solver |
| `defect_enhancement_factor` is `nan` | Almost certainly the key-name trap above |
| No defect verdict in `regime` | Expected when tier 1 is not `oxide_limited`; read `dominant_path` |
| Defects report as unimportant in a sensitivity run | Check the oxide first. On a non-limiting coating this is correct and uninformative. |

```{note}
**Worked values.** Active study, 1 µm coating, defects at the configured 2%.
Regenerated by `docs/_tools/worked_values.py`.
```

```text
flux_total                  1.243200e-07  mol/m²/s
flux_intact_contribution    7.373283e-08     (area-weighted)
flux_defect_contribution    5.058720e-08     (area-weighted)
flux_intact_per_area        7.523759e-08
flux_defect_per_area        2.529360e-06
defect_enhancement_factor   1.652366
dominant_path               intact_oxide
PRF                         3.481014e+01
PRF_perfect                 5.751910e+01
regime                      oxide_limited/regime_intact_oxide
```

### Verified recovery limits

The level should reduce to its parents when its own physics is switched off, and the
canonical wrapper should agree with the direct call. All three hold exactly:

| Limit | Should recover | Result |
|---|---|---|
| all defect fractions → 0, through the wrapper | Level 2b | `7.523759e-08` — exact |
| `level3_model_wrapper` vs `calculate_parallel_path_flux` | each other | `1.243200e-07` from both — exact |
| the wrapper's `flux_bare_metal` | Level 1 | `4.327598e-06` — exact |

These are the checks worth re-running after touching the parallel-path module or the
wrapper, because they fail loudly and locally, whereas a wrong flux looks plausible.

### Worked values at the default operating point

```{note}
**Worked values.** Real numbers from the active study — 316L / Cr₂O₃ at 873 K, 1 bar
upstream, vacuum downstream, a 1 mm wall and a 1 µm coating — from
`level3_model_wrapper(DEFAULT_PARAMS_LEVEL3)`. They are specific to that study and are
regenerated by `docs/_tools/worked_values.py`, whose `--check` mode diffs them so a model
change surfaces here rather than as quietly wrong prose.
```

```text
flux                  1.243200e-07  mol/m²/s
flux_intact           7.373283e-08
flux_defect           5.058720e-08     (intact + defect = flux, exact)
flux_bare_metal       4.327598e-06
PRF                   34.81014
P_interface           3.022567e+01  Pa
D_metal               2.363871e-10  m²/s
defect_enhancement    1.652366
permeability          3.935276e-13
permeance             3.931345e-10
regime                oxide
```

`permeability` is the *apparent* permeability $J L_{\text{tot}}/\Delta\sqrt{P}$,
backed out of the flux above, so it agrees with `flux` and `regime` instead of
contradicting them. Note where it lands: $3.935276\times10^{-13}$ against a bare
metal $\Phi_m = 1.368507\times10^{-11}$, a ratio of $0.0288$. The gap is the coating:
at 1 µm the oxide carries `frac_oxide` $= 0.59$ of the rate control and the defects most
of the rest, so the wall is nowhere near $D_mK_s$. The number reads oxide-controlled,
just as `regime` does. It is not a material constant; see {doc}`permeability`.

The oxide's `K_ox` here is Model 1's equivalent Henry constant, matched to the
Sieverts-form data at $P_{cal} = 10^5$ Pa, the pressure of the data (see
{doc}`../caveats`); these numbers move with that calibration.

## What Level 3 still cannot tell you

Dissociation at the gas-facing surface is still infinitely fast. Every level so far has
assumed that the surface imposes no resistance — that H₂ arrives, splits and dissolves
without delay. On an oxide with a high dissociation barrier that assumption can be the
worst one in the model, and it is the last one the hierarchy removes.

That is Level 6. Adding it to this wall gives L3L6 — a defective oxide on a perfect
metal with surface kinetics, the most complete configuration the project offers. L3L6
belongs to Model 2, so read {doc}`two-models` before comparing it with Level 3.
