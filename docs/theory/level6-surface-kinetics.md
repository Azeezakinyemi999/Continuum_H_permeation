# Level 6 — surface kinetics

```{note}
**Model 2.** Dissociation moves to the gas/oxide surface, so what crosses the
oxide is now *atomic* H under Sieverts' law. This is a different oxide model from
Levels 1–3, not merely an added resistance, and it is why L3 and L3L6 results are
not directly comparable — see {doc}`two-models`.
```

## Purpose

Every level so far has assumed that hydrogen arriving at the wall splits and
dissolves instantly, so the gas-facing surface imposes no resistance. Level 6
removes that assumption: dissociative adsorption proceeds at a finite rate, the
surface coverage $\theta$ becomes an unknown to be solved for, and the wall sees
not the gas pressure but an *effective* pressure set by that coverage.

Level 6 composes with the other levels rather than replacing them, so it appears
as `L1L6`, `L2aL6`, `L2bL6` and — on a defective oxide over a perfect metal — `L3L6`.
These four make up Model 2.

**What it cannot tell you.** With Level 6 the resistance chain is complete. What remains
outside the model is time dependence — see the closing section.

## At a glance

| | |
|---|---|
| **Inputs** | $k_{diss}$, $K_{eq}$, plus the inputs of whichever level it composes with |
| **Outputs** | `theta`, `P_int`, `J_ss`, `rate_limiting`, `resistances` |
| **Code** | [`surface_kinetics`](../api/surface_kinetics) |
| **Solver** | `brentq` on $\theta \in [10^{-10},\,1-10^{-10}]$ |

## Concepts

### Three fluxes, one unknown

With surface kinetics active there are three transport steps in series, and at
steady state all three carry the same flux:

$$J_{\text{surface}} = k_{\text{diss}}P_{\text{up}}(1-\theta)^2 - k_{\text{recomb}}\theta^2$$

$$J_{\text{oxide}} = \alpha\left[g(\theta) - \sqrt{P_{\text{int}}}\right]$$

$$J_{\text{metal}} = \beta\left[\sqrt{P_{\text{int}}} - \sqrt{P_{\text{down}}}\right]$$

with $g(\theta) = \sqrt{P_{\text{virtual}}}$ from {doc}`foundations` and the
permeances $\alpha, \beta$ from {doc}`level2-oxide`.

That looks like two equations in two unknowns ($\theta$ and $P_{\text{int}}$),
but the oxide-equals-metal condition can be solved for $P_{\text{int}}$ in closed
form:

$$\alpha g(\theta) + \beta\sqrt{P_{\text{down}}} = (\alpha+\beta)\sqrt{P_{\text{int}}}
\;\Longrightarrow\;
\sqrt{P_{\text{int}}}(\theta) = \frac{\alpha g(\theta) + \beta\sqrt{P_{\text{down}}}}{\alpha + \beta}$$

```{important}
$\sqrt{P_{\text{int}}}$ is an **analytical function of $\theta$**. Substituting it
into the surface equation leaves a single residual in a single unknown, bracketed
on $\theta \in (0,1)$ — a physically bounded interval requiring no initial guess.

This is why Level 6 is cheap despite being the most coupled level in the
hierarchy. `sqrt_P_int_from_theta` performs the substitution and
`surface_flux_residual` is the residual that `brentq` drives to zero.
```

### The result that matters: the surface suppresses pressure, not flux directly

```{figure} ../figures/fig-14-level6-pressure-not-flux.svg
:alt: Interface pressure collapsing as dissociation slows, with the flux following and the limiting step changing.
:width: 100%

**Figure 14.** The single most consequential trap in this model. Look at panel (A)
first: a slow surface does not throttle the flux by some efficiency factor, it
**starves the layers behind it** by holding the interface pressure down. Panel (B)
shows the flux following. The colour is the step that limits the wall — purple where
dissociation on the metal does, blue where diffusion through the metal does — and the
dotted line is where it changes, which is how a conclusion drawn at Level 1 can reverse
under L1L6 on the very same wall.
```

Take the bare metal with surface kinetics, `L1L6`, at 873 K and 1 bar:

```text
theta                 0.573614764
P_int = P_virtual     1190.673636   Pa
J_ss                  4.722188e-07  mol/m²/s
R_surface             6.2384e+07
R_metal               7.3072e+07
fraction_surface      46.05%
fraction_metal        53.95%
rate_limiting         metal
```

Level 1 without surface kinetics gave `4.327598e-06` — so switching the surface
on **cut the flux by a factor of 9.16**. Yet the resistance decomposition
gives the surface slightly less than half the resistance, and `rate_limiting`
reports `metal`.

Both are correct, and reconciling them is the key to reading Level 6 output.

If the surface were infinitely fast, $\theta$ would equilibrate with the gas at
$\theta_{eq} = 0.924975$. Instead it sits at $0.573615$ — the surface is
**starved**, because dissociation cannot keep up with what diffusion removes. A
depleted coverage means a low virtual pressure, and the wall downstream sees that
virtual pressure rather than $P_{\text{up}}$:

$$\frac{P_{\text{up}}}{P_{\text{virtual}}} = 83.9861
\qquad\Longrightarrow\qquad
\sqrt{83.9861} = 9.1644$$

which is exactly the measured flux ratio, because flux scales as $\sqrt{P}$.

### Reading coverage

```{figure} ../figures/fig-08-langmuir-coverage.svg
:alt: Coverage setting an effective pressure, and the vacancy factor falling as the surface crowds.
:width: 100%

**Figure 8.** Look at panel (B) at high coverage. The vacancy factor $(1-\theta)^2$
multiplies the dissociation rate, so once the surface is crowded the wall cannot take
hydrogen in any faster however much pressure is applied. That saturation is why
the L6 family can make a wall surface-limited that Level 1 called metal-limited.
```

$\theta$ is the most diagnostic single number Level 6 produces:

| $\theta$ relative to $\theta_{eq}$ | Interpretation |
|---|---|
| $\theta \approx \theta_{eq}$ | surface fast; Level 6 reduces to the level below it |
| $\theta \ll \theta_{eq}$ | surface starved; dissociation is throttling the system |
| $\theta \to 1$ | saturated; $g(\theta) \to \infty$ and the isotherm stiffens |

The $\theta \to 1$ limit is worth respecting: `g_theta` returns `inf` at
$\theta \geq 1$ by design, which keeps the bracketing well-posed rather than
producing a silent overflow.

### The full system: L3L6

Combining surface kinetics with the defective oxide of Level 3, on the same perfect
metal, gives the most complete configuration available. H₂ dissociates at the oxide
surface over the intact and defective oxide, and at the bare metal surface under the
pinholes; atomic H then crosses each path's oxide (if any) and the metal. From
`level3L6_model_wrapper(DEFAULT_PARAMS_LEVEL3L6)`:

```text
flux               8.645060e-08  mol/m²/s
theta              0.622033
frac_surface       6.096455e-02
frac_oxide         8.474467e-01
frac_metal         9.158873e-02
sum                1.000000000
regime             oxide
PRF                nan
k_diss  (oxide)    1.573278e-10
k_diss_metal       2.498430e-10
K_eq    (oxide)    2.799050e-05
K_eq_metal         3.349488e-03
```

Against Level 3's `1.243200e-07`, the Level 6 wall passes **30%** less here — a
factor of 1.44. `regime` is **`oxide`**, as it is at Level 3 on the same wall; the
oxide surface takes only 6.1% of the rate control. Most of the gap comes from the bare
metal exposed at the pinholes, which carry 35% of Level 3's flux: making the
metal-surface dissociation 1000× faster brings L3L6 to `1.189488e-07`, close to Level 3,
while making the oxide surface 1000× faster changes the flux by only 2.2%. Note the two separate kinetic pairs as
well — the oxide surface and the bare metal exposed at pinholes have their own
constants, as {doc}`equilibrium-models` describes.

```{important}
**The two models now agree on the controlling step, but that is a calibration choice,
not a convergence.** `frac_oxide` is `5.927305e-01` at Level 3 and `8.474467e-01` at
L3L6 (whose fractions have no separate defect term). Before the oxide solubility was
split, Model 1 read the Sieverts-calibrated `K_ox` as a Henry constant and its oxide
came out about 316× more permeable at 1 bar.

Model 1 now reads its own `K_ox_henry_ref`, an *equivalent* Henry constant matched to
the Sieverts-form data at $P_{cal} = 10^5$ Pa, so the two oxides pass the same flux at
1 bar by construction. Away from 1 bar they part again: the Henry oxide's flux scales
as $P$, the Sieverts oxide's as $\sqrt{P}$. The difference between L3 and L3L6 still
mixes a change of surface model with a change of oxide sorption law, so it is still not
a measurement of what surface kinetics cost (compare L1 with L1L6 for that). At any
other pressure the two models part; see {doc}`../caveats`.
```

`PRF` is `nan` from this wrapper at default parameters: it sets `PRF` to `nan` rather
than computing a bare-metal flux with surface kinetics. Use the Level 3 value when a
coating-effectiveness number is needed.

`calculate_mixed_defect_flux_L6`, which the wrapper calls, also reports which path sets
the wall's rate. `system_rate_limiting` is the rate-limiting step of the path that
carries at least 70% of the flux, and `'mixed'` when no path does; here the intact path
dominates and it reads `oxide`. `failed_paths` lists any defect path whose coverage
solve failed and was left out of the total, and `flux_weighted_resistances` gives the
surface, oxide and metal fractions weighted by each path's share of the flux.

## Procedure

### Entry points

| Function | Configuration |
|---|---|
| `solve_steady_state_flux_L1L6` | bare metal + surface |
| `solve_steady_state_flux_L2aL6` | oxide only + surface |
| `solve_steady_state_flux` | oxide + metal + surface, resolving properties by name |
| `solve_steady_state_flux_direct` | same, with explicit property arguments |
| `calculate_path_flux_L6` | one oxide path (intact, pinhole, crack or oxide grain boundary) + surface |
| `calculate_mixed_defect_flux_L6` | the L3L6 assembly: every path of a defective oxide on a perfect metal |
| `level3L6_model_wrapper` | canonical — parameter dict, used by the SA |

`solve_steady_state_flux_L1L6` returns `J_ss`, not `flux` — there is no `flux`
key on it, which has caught callers before.

## Checks and failure modes

### Flux matching is the correctness check

Because the solve enforces only one residual, the other equalities are
predictions and can be checked independently. Measured at the default operating
point:

| Configuration | Fluxes compared | Worst mismatch |
|---|---|---|
| L1L6 | surface vs metal | `1.23e-15` |
| L2bL6 | surface vs oxide vs metal | `6.09e-16` |

Machine precision in both. This is the check to run after any change to the
surface module, because a wrong $\theta$ breaks flux equality immediately and
visibly, whereas it perturbs the reported flux only subtly.

## What the hierarchy still does not include

With Level 6 the resistance chain is complete: surface, oxide, defect paths, metal.
The metal is a perfect lattice throughout; grain-boundary fast paths and trapping in
the metal are not modelled ({doc}`level1-metal`). What remains outside the model is
time dependence — every
level is steady-state, and `STEADY_STATE.md` sets out why that is sufficient for
the questions asked here and what would invalidate it.

The next practical step is not another level but a sensitivity analysis: with
roughly thirty parameters and a regime that shifts as they vary, the useful
question is which of them the answer actually depends on. That is the
regime-stratified workflow.
