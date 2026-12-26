# Level 5 — the full system

```{note}
**Model 1.** Dissociation sits at the oxide/metal interface, so the oxide carries
intact H₂ under Henry's law. The Level 6 family makes a different choice — see
{doc}`two-models` before comparing results across the two.
```

## Purpose

Level 5 is a defective oxide over a defective metal: Level 3's parallel paths,
with Level 4's microstructural metal underneath every one of them. It introduces
no new physics. What it introduces is **coupling**, and the interesting question
is whether the two corrections simply multiply.

They do not, quite, and the size of the discrepancy is a measure of how real the
coupling is.

**What it cannot tell you.** Dissociation at the gas-facing surface is still infinitely
fast — the last assumption the hierarchy removes, and the subject of
{doc}`level6-surface-kinetics`.

## At a glance

| | |
|---|---|
| **Inputs** | Every Level 3 and Level 4 input, over one operating point |
| **Outputs** | `flux`, `frac_oxide`, `frac_metal`, `frac_defect`, `regime`, `PRF`, `D_eff`, `P_interface` |
| **Code** | `calculate_parallel_path_flux_defective_metal`, `level5_model_wrapper` |
| **Solver** | One `brentq` interface solve **per path**, each with the microstructural metal |

## Concepts

### The assembly

Each path through the oxide — intact, pinhole, crack, grain boundary — sits above
its own patch of metal. For each one, solve the two-layer problem for its own
interface pressure:

$$J_{ox}^{(i)}(P_{\text{up}} \to P_{\text{int}}^{(i)})
= J_{\text{metal}}(P_{\text{int}}^{(i)} \to P_{\text{down}};\ D_{\text{eff}})$$

then combine by area fraction as at Level 3:

$$J_{\text{total}} = \sum_i j^{(i)}f^{(i)}, \qquad \sum_i f^{(i)} = 1$$

The only change from Level 3 is the metal's diffusivity: $D_L$ becomes the
grain-boundary-enhanced $D_{\text{eff}}$ of Level 4. It does not depend on hydrogen
concentration, so it is computed once and the Level 3 calculation runs unchanged
with it in place of $D_L$.

<!-- verify-docs: allow calculate_full_system_flux -->

```{note}
The source design note presented Level 5 through a function called
`calculate_full_system_flux()`. **There is no such function.** The real entry
points are:

| Function | Use |
|---|---|
| `level5_model_wrapper` | canonical — takes a parameter dict, used by the SA |
| `calculate_parallel_path_flux_defective_metal` | direct call with explicit props |

The wrapper and the direct call agree exactly (`1.243205e-07` from both), so use
whichever is convenient; the wrapper is preferable because it resolves every
input from the active study rather than requiring you to assemble props dicts
correctly.
```

### The corrections do not simply multiply

```{figure} ../figures/fig-13-level5-not-multiplicative.svg
:alt: Bars comparing the baseline, each correction alone, their naive product, and the true Level 5 result.
:width: 90%

**Figure 13.** Look at the last two bars. Having measured the oxide-defect correction
and the effect of a slower metal (here $D/4$) separately, it is natural to multiply
them — the hatched bar. The true result is the red one. On the Example Wall the
product is off by **+9.7%**, because both changes act through the interface
pressure and are therefore coupled, not independent.
```

Level 3 gave `1.243200e-07`. Level 4 gave a diffusivity enhancement factor
$\eta = 1.000011492$. If the two were independent, Level 5 would be their
product.

| Quantity | Value |
|---|---|
| Level 5 flux / Level 3 flux | 1.000004042 |
| Level 4 `enhancement_ratio` | 1.000011492 |
| ratio | 0.999992550 |

The 7e-6 discrepancy is tiny but it is not noise, and its origin is the one
Figure 13 shows at full size: **changing the metal's diffusivity changes where the
interface pressure settles.** A faster metal drains hydrogen away a little faster,
lowering $P_{\text{int}}$ slightly, which shifts a little more of the driving force
onto the oxide. Level 3's interface pressure was `3.022567e+01` Pa; Level 5's is
`3.022497e+01` Pa.

So the levels are genuinely coupled through the interface solve, not merely
composed. In this oxide-controlled wall the coupling swallows most of the metal
correction: the metal speeds up by 0.0011%, the wall by only 0.0004%, and almost all of
that through the pinholes, where the metal is the only layer. It stays
invisible here because the grain-boundary correction is itself so small; with a metal
correction of real size the same mechanism matters.

### Reading the resistance fractions

Level 5 reports three fractions which sum to exactly 1:

```text
frac_oxide    0.592728
frac_metal    0.000358
frac_defect   0.406913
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
series terms when `assign_regime_L5` picks a winner.

The series split is each layer's **degree of rate control**,
$X_i = \partial\ln J/\partial\ln k_i$ for that layer's permeance
(`series_rate_control_L5`). The oxide is linear in $P$ and the metal in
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
`regime = oxide`. But the defect bypass is close behind at 41%, and the metal keeps only
0.04%. The oxide is so good a barrier at 873 K that 2% of defect area carries 41% of the
flux, and a modestly larger defect population would tip the label to `defect`.

### PRF at Level 5 isolates the coating

`flux_bare_metal` is `4.327648e-06`, which is exactly the Level 1 flux multiplied
by $\eta$ — the bare-metal reference **carries the microstructure too**.

$$4.327598\times10^{-6} \times 1.000011492 = 4.327648\times10^{-6}\;\checkmark$$

This matters for interpretation. Because both sides of

$$\mathrm{PRF} = \frac{J_{\text{bare, microstructured}}}{J_{\text{coated, microstructured}}}$$

use the same metal diffusivity, the ratio measures **the coating alone**, not coating
plus microstructure. A PRF of 34.81040 therefore says the oxide cuts the flux by a
factor of 35 — it says nothing about the microstructure, whose effect (here +0.001%) sits in both
numerator and denominator and is visible only in `modification_factor`.

## Checks and failure modes

### Verified recovery limits

A composite model should reduce to each of its parents when the corresponding
physics is switched off. All three hold exactly:

| Limit | Should recover | Result |
|---|---|---|
| `enable_gb_enhancement=False` | Level 3 | `1.243200e-07` — exact |
| the above **and** defect fractions → 0 | Level 2b | `7.523759e-08` — exact |
| defect fractions → 0, microstructure on | Level 2b + Level 4 | `7.523759e-08` (+7e-9 relative) |
| `level5_model_wrapper` vs direct call | each other | agree to machine precision |

These are the checks worth re-running after touching either parent module,
because they fail loudly and locally, whereas a wrong composite flux looks
plausible.

### Worked values at the default operating point

```{note}
**Worked values.** Real numbers from the active study — 316L / Cr₂O₃ at 873 K, 1 bar
upstream, vacuum downstream, a 1 mm wall and a 1 µm coating. They are specific to that
study and are regenerated by `docs/_tools/worked_values.py`, whose `--check` mode
diffs them so a model change surfaces here rather than as quietly wrong prose. The
figures in this chapter use the Example Wall instead and are study-independent.
```

```text
flux                  1.243205e-07  mol/m²/s
flux_intact           7.373283e-08
flux_defect           5.058771e-08     (intact + defect = flux, exact)
flux_bare_metal       4.327648e-06
PRF                   34.81040
P_interface           3.022497e+01  Pa
D_metal               2.363871e-10  m²/s
D_eff                 2.363898e-10  m²/s
modification_factor   1.000011
defect_enhancement    1.652373
permeability          3.935292e-13
permeance             3.931361e-10
regime                oxide
```

`permeability` is the *apparent* permeability $J L_{\text{tot}}/\Delta\sqrt{P}$,
backed out of the flux above, so it agrees with `flux` and `regime` instead of
contradicting them. Note where it lands: $3.935292\times10^{-13}$ against a bare
metal $\Phi_m = 1.368507\times10^{-11}$, a ratio of $0.0288$ — far from
`modification_factor` $= 1.000011$. The gap is the coating: at 1 µm the oxide carries
`frac_oxide` $= 0.59$ of the rate control and the defects most of the rest, so the wall is nowhere near
$D_{\text{eff}}K_s$. The number reads oxide-controlled, just as `regime` does. It is
not a material constant; see {doc}`permeability`.

The oxide's `K_ox` here is Model 1's equivalent Henry constant, matched to the
Sieverts-form data at $P_{cal} = 10^5$ Pa, the pressure of the data (see
{doc}`../caveats`); these numbers move with that calibration.

```{note}
An earlier version of this block was computed at a **48 nm** coating, where the oxide
really was negligible and the ratio matched `modification_factor` to four digits. The
configured thickness is now 1 µm. If you have inherited a PRF of 1.000188, it is from
that older geometry.

A later version still applied a trap-reduced diffusivity to the metal, which
double-counted trapping (see {doc}`../STEADY_STATE`). A flux of `3.182694e-06`, a PRF
of 1.003924 or a `modification_factor` of 0.738 is from before that was removed.

Most recently: until the oxide solubility was split into a Henry and a Sieverts
constant, Level 5 read the Sieverts `K_ox` as a Henry constant, which at 1 bar made the
oxide about 316× more permeable than the Sieverts data imply. A flux of `4.304753e-06`, a PRF of 1.005318 or `regime = metal` is from before
that split. After the split, two corrections to the Cr₂O₃ data followed: $D_{ox}$ from
the same Nemanič sample as $\Phi_{ox}$ (Sample 4), and an oxide activation energy of
160 kJ/mol (Nemanič 2023 at 673 K with Tanaka 2011 at 1273 K) in place of Stöver's
234 kJ/mol. A flux of `1.228872e-06` or a PRF of 3.52 is from between those changes.
```

`PRF` is finite here but becomes `nan` at Level 5L6, so prefer the Level 5 value
when you need a coating number.

## What Level 5 still cannot tell you

Dissociation at the gas-facing surface is still infinitely fast. Every level so
far has assumed that the surface imposes no resistance — that hydrogen arrives,
splits and dissolves without delay. On an oxide with a high dissociation barrier
that assumption can be the worst one in the model, and it is the last one the
hierarchy removes.

That is Level 6, and combining it with everything here gives L5L6 — the most
complete configuration the project offers.
