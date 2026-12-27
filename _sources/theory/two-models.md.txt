# Two models of four levels each

The chapters that follow are numbered Levels 1, 2, 3 and 6, which makes them look
like refinements of one model. They are not. Levels 1–3 and the Level 6
family rest on **different physical hypotheses about where H₂ dissociates**, and
that choice propagates into the oxide's sorption law, the units of its
permeability, and which results may legitimately be compared with which.

So there are two models, each with the same four walls:

- **Model 1** — L1 (perfect metal), L2a (perfect oxide alone), L2b (perfect oxide on
  perfect metal), L3 (defective oxide on perfect metal). H₂ dissociates at the
  oxide/metal interface.
- **Model 2** — L1L6, L2aL6, L2bL6, L3L6: the same four walls with a finite-rate
  dissociation step at the gas-facing surface.

The metal is a perfect lattice in both: hydrogen crosses it by lattice diffusion,
with no grain-boundary fast path. Grain boundaries appear only in the oxide, as one of
Level 3's defect paths.

```{note}
**Why the numbering jumps from 3 to 6.** Levels 4 and 5 put a grain-boundary-enhanced
metal under Levels 1 and 3. They are not part of this repository's model; the highest
level is a defective oxide on a perfect metal. The last release that has them is
v1.4.0.
```

Read this page before the level chapters. It says only which model you are in
and what that costs you; the physics is derived in
{doc}`equilibrium-models` and the thermodynamics in {doc}`foundations`.

## The fork

Dissociation is the branch point, because hydrogen crosses the oxide as whatever
species the model leaves it as.

```{figure} ../figures/schematic-two-models.svg
:alt: The same oxide-on-metal wall drawn twice. In Model 1, H2 molecules cross the oxide and split at the oxide/metal interface; in Model 2, H2 splits on the oxide surface and H atoms cross both layers.
:width: 100%

**Schematic 1.** The two models on the same wall. Look at where the line sits. In
Model 1 (a) H₂ crosses the oxide as molecules and splits on the metal, at the
oxide/metal interface (purple), so the oxide obeys Henry's law. In Model 2 (b) H₂ splits
on the oxide surface at a finite rate (green), and atomic H crosses both layers, so the
oxide obeys a Sieverts-like law. The metal obeys Sieverts' law in both.
```

```{figure} ../figures/fig-04-henry-vs-sieverts.svg
:alt: Flux against pressure on log-log axes, a Henry layer with slope one and a Sieverts layer with slope one half.
:width: 100%

**Figure 4.** Look at the two slopes. A Henry (molecular) layer gives flux linear in
pressure, slope 1; a Sieverts (atomic) layer gives flux in the square root, slope ½.
The slope is therefore a measurement, not a convention — it tells you which law governs
the step that controls the wall.
```

```{list-table}
:header-rows: 1
:widths: 22 39 39

* -
  - **Model 1** — L1, L2a, L2b, L3
  - **Model 2** — L1L6, L2aL6, L2bL6, L3L6
* - dissociation happens at
  - the oxide/metal interface
  - the gas/oxide surface, at a finite rate
* - the oxide therefore carries
  - intact H₂ molecules
  - atomic H
* - so the oxide obeys
  - Henry's law, $C = K_{ox}P$
  - Sieverts' law, $C = K_{ox}\sqrt{P}$
* - the metal obeys
  - Sieverts
  - Sieverts
* - fluxes matched
  - 2, at one interface
  - 3, at two interfaces
* - oxide flux function
  - `molecular_diffusion_flux`
  - `oxide_flux`
```

Neither is a mistake. A model with no dissociation step has no atomic hydrogen to
transport, and one with a dissociation step has no intact molecules left. See
{doc}`equilibrium-models` for the full argument, and {doc}`../caveats` for how the
two oxide constants are calibrated.

## Which model each level belongs to

| Level | Wall | Model |
|---|---|---|
| L1 | perfect metal | 1 (no oxide, so the fork does not bite) |
| L2a | perfect oxide alone | 1 |
| L2b | perfect oxide + perfect metal | 1 |
| L3 | defective oxide + perfect metal | 1 |
| L1L6 | perfect metal + surface | 2 (no oxide) |
| L2aL6 | perfect oxide + surface | 2 |
| L2bL6 | perfect oxide + perfect metal + surface | 2 |
| L3L6 | defective oxide + perfect metal + surface | 2 |
| two-sided, `model=1` | an oxide (or none) on each face | 1 |
| two-sided, `model=2` | the same, with surface kinetics on both faces | 2 |

Level 1 models bare metal with no oxide at all, so it sits in Model 1 by numbering
only — nothing in it depends on the oxide's sorption law.

The two-sided wall ({doc}`two-sided-wall`) is built in both models and inherits the fork:
its `model=1` and `model=2` results are no more comparable than L3 and L3L6 are.

## What may be compared with what

This is the practical consequence, and the easiest thing to get wrong.

```{list-table}
:header-rows: 1
:widths: 26 18 56

* - Comparison
  - Valid?
  - Why
* - within Model 1 (L1…L3)
  - yes
  - one set of laws throughout
* - within Model 2 (L1L6…L3L6)
  - yes
  - one set of laws throughout
* - **L1 vs L1L6**
  - **yes**
  - neither has an oxide, so the only difference is the surface term. This is the
    clean way to isolate the cost of finite dissociation.
* - L3 vs L3L6
  - **no**
  - the oxide's sorption law changes as well as the surface term. Any difference
    mixes the two and neither flux nor permeability separates them.
* - L2a vs L2aL6
  - **no**
  - same problem, with the oxide alone
* - L2b vs L2bL6
  - **no**
  - same problem, with the oxide on the metal
```

## Units, in one place

The two models give the oxide's constants different dimensions. Nothing may be
combined across that boundary — it is what makes a single "system permeability"
impossible in Model 1, as {doc}`permeability` sets out.

```{figure} ../figures/fig-05-kox-units-trap.svg
:alt: The symbol K_ox carrying different units under each model, with no conversion between them.
:width: 100%

**Figure 5.** Look at the crossed-out arrow between the two models. The same symbol $K_{ox}$
carries different units in the two models because it describes the dissolution of
different species. There is **no conversion factor** between the columns: these are not
one quantity in two unit systems, they are two quantities.
`calculations.permeability` refuses to combine them, and that refusal is the physics.
```

| Quantity | Symbol | Model 1 | Model 2 |
|---|---|---|---|
| metal solubility | $K_s$ | mol m⁻³ Pa⁻⁰·⁵ | mol m⁻³ Pa⁻⁰·⁵ |
| oxide solubility | $K_{ox}$ | mol m⁻³ **Pa⁻¹** | mol m⁻³ **Pa⁻⁰·⁵** |
| its config keys | | `K_ox_henry_ref`, `H_sol_ox_henry` | `K_ox_ref`, `H_sol_ox` |
| metal permeability | $\Phi_m = D_mK_s$ | mol m⁻¹ s⁻¹ Pa⁻⁰·⁵ | mol m⁻¹ s⁻¹ Pa⁻⁰·⁵ |
| oxide permeability | $\Phi_{ox} = D_{ox}K_{ox}$ | mol m⁻¹ s⁻¹ **Pa⁻¹** | mol m⁻¹ s⁻¹ **Pa⁻⁰·⁵** |
| oxide permeance | $\alpha = \Phi_{ox}/L_{ox}$ | mol m⁻² s⁻¹ **Pa⁻¹** | mol m⁻² s⁻¹ **Pa⁻⁰·⁵** |
| metal permeance | $\beta = \Phi_m/L_m$ | mol m⁻² s⁻¹ Pa⁻⁰·⁵ | mol m⁻² s⁻¹ Pa⁻⁰·⁵ |
| dissociation rate | $k_{\text{diss}}$ | — | mol m⁻² s⁻¹ Pa⁻¹ |
| surface equilibrium | $K_{eq}$ | — | Pa⁻¹ |
| flux | $J$ | mol m⁻² s⁻¹ | mol m⁻² s⁻¹ |
| permeance | $\Pi = J/\Delta\sqrt{P}$ | mol m⁻² s⁻¹ Pa⁻⁰·⁵ | mol m⁻² s⁻¹ Pa⁻⁰·⁵ |

```{important}
$\Phi_{ox}$ and $\Phi_m$ are commensurable in Model 2 and **not** in Model 1.
Any expression that adds, averages or harmonically combines them is therefore
valid at most in Model 2 — and only with thickness weighting. This is exactly the
defect that made the old `permeability` column unreadable; see {doc}`permeability`.

The configuration therefore carries two oxide solubilities: `K_ox_henry_ref`
(mol m⁻³ Pa⁻¹) for Model 1 and `K_ox_ref` (mol m⁻³ Pa⁻⁰·⁵) for Model 2. For Cr₂O₃
only the Sieverts one is fitted to data. The Henry one is matched to it at a
calibration pressure, so the two models agree at that pressure and nowhere else;
see {doc}`../caveats`.
```

## Where to go next

- {doc}`foundations` — chemical potential, coverage, and why a $\sqrt{P}$
  driving force is legitimate
- {doc}`equilibrium-models` — Sieverts, Henry and Langmuir, where each is
  enforced
- {doc}`permeability` — what a permeability means in each model, and the four
  tiers that follow
