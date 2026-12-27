# The two-sided wall

```{note}
**Both models.** The two-sided wall is built for Model 1 (Henry oxide, Levels 1–3) and
for Model 2 (surface kinetics, the L6 family). The fork described in {doc}`two-models`
applies unchanged: do not compare a Model 1 number with a Model 2 number.
```

## Purpose

The one-sided wall — Levels 1–3, with or without the Level 6 surface kinetics — puts an
oxide on the upstream face only. The downstream metal surface is held
at $K_s\sqrt{P_{dn}}$, which in Model 2 means instant recombination. A real component,
though, can oxidise on both faces, the two oxides can differ, and the H₂ pressure on
each side is set independently. The two-sided wall is

$$\text{gas}_{up}\;|\;\text{face}_{up}\;|\;\text{metal}\;|\;\text{face}_{dn}\;|\;\text{gas}_{dn}$$

Each face has its own oxide or none, its thickness, its defects (pinholes, cracks,
oxide grain boundaries), and its oxide's surface kinetics. One exception: the metal's
own surface kinetics, used for a pinhole or a bare face, come from the metal and are
the same on both faces in `two_sided_model_wrapper`. (`solve_two_sided_wall` itself
takes a separate `metal_kinetics` per face.) Each gas is its H₂ partial pressure only.

**What it cannot tell you.** The model has no constriction (spreading) resistance around
a defect, so it gives two limits rather than one answer whenever there are defects (see
below). Gases other than H₂ are outside it, apart from diluting the H₂ (see
[Other gases](#other-gases-not-modelled-yet)).

## At a glance

| | |
|---|---|
| **Inputs** | per face: oxide $(D_{ox}, K_{ox}, L_{ox})$ or none, defect fractions, $k_{diss}$, $K_{eq}$ (Model 2); per side: $P_{H_2}$; the metal $(D, K_s, L_m)$ |
| **Outputs** | `flux`, `X` (degree of rate control of each step), `regime`, `frac_defect_up`/`_dn`, `columns`; `solve_mixed` gives the other limit (`flux_mixed`, `spread_ratio`) |
| **Code** | [`two_sided`](../api/two_sided), wrapper `two_sided_model_wrapper` in [`sensitivity`](../api/sensitivity) |
| **Solver** | closed-form inverse per face + one bracketed `brentq` on J per column |
| **Notebooks** | `effect-of-downstream-oxide.ipynb`, `sensitivity_regime_two_sided.ipynb` in each study |

## One 1-D stack

Let $s$ be the $\sqrt{P}$-equivalent of the H concentration in the metal at a face,
$C = K_s s$, the variable the Level 6 code already uses. A column of wall carries one
flux $J$ through three steps:

$$
J = j_{up}(s_1),\qquad J = \beta\,(s_1 - s_2),\qquad J = -\,j_{dn}(s_2),
\qquad \beta = \frac{D_mK_s}{L_m}
$$

$D_m$ is the metal's lattice diffusivity, as at every level. $j(s)$ is the flux **into**
the metal from that face's own gas. One function therefore
serves both faces, and the minus sign turns uptake into release. Reciprocity (swap the
gases and the faces, and $J$ changes sign) holds by construction and is tested.

Every face function used here has a closed-form inverse $s(J)$, so the residual
$\beta\,(s_1(J) - s_2(J)) - J$ is a function of $J$ alone. It decreases strictly, and it
is bracketed by $J = 0$ and the bare-metal flux $\beta(\sqrt{P_{up}} - \sqrt{P_{dn}})$.

### Face functions

| path | Model 1 | Model 2 |
|---|---|---|
| intact oxide | $j = A(P - s^2)$, $A = D_{ox}K_{ox}/L_{ox}$ | surface in series with $j = \alpha(g(\theta) - s)$ |
| crack | $A \to A/\gamma$ | $\alpha \to \alpha/\gamma$ |
| oxide grain boundary | $A \to \psi A$ | $\alpha \to \psi\alpha$ |
| pinhole, or no oxide | $s = \sqrt{P}$ | metal surface kinetics, $g(\theta) = s$ |

In Model 2 the coverage is carried as $t = \theta/(1-\theta)$, which keeps full
precision near $\theta \to 1$, where slow recombination puts the downstream face. With
$a = k_{diss}P$ and $c = k_{diss}/K_{eq}$:

$$
J_{surf} = \frac{a - c\,t^2}{(1+t)^2},\qquad g = \frac{t}{\sqrt{K_{eq}}}
$$

For a given $J$, $t$ is the positive root of a quadratic, which gives the closed-form
inverse. These are exactly the Level 6 expressions (`surface_flux`, `g_theta`).

**Downstream recombination.** The downstream face uses the same equations with
$P = P_{dn}$. At $P_{dn} = 0$ recombination is finite, so $s_2 > 0$. This differs from
L3L6, which fixes $s_2 = \sqrt{P_{dn}}$. Passing `kinetics=None` (or
`downstream_recombination='instant'` to the wrapper) restores the L3L6 boundary, which
is how the limit test reproduces L3L6.

## Two faces of defects: two limits

Defects on the two faces need not line up, so the wall is no longer a set of independent
1-D paths. How much hydrogen moves *sideways* in the metal, from under an upstream
pinhole to a downstream one, decides the flux, and a 1-D model cannot compute that.
The model gives the two limits instead.

**Columns: the primary result.** There is no sideways diffusion.
Each pairing of an upstream path $u$ with a downstream path $d$ is a column, solved as a
1-D stack:

$$J = \sum_u\sum_d w_{ud}\,J_{stack}(u, d)$$

With the defects on the two faces placed independently, $w_{ud} = f_{u,up}f_{d,dn}$.
The `overlap` option changes only the pinhole/pinhole area: `'never'` gives
$\max(0, f_{up} + f_{dn} - 1)$ and `'aligned'` gives $\min(f_{up}, f_{dn})$. The other
cells are refilled so that each face keeps its own fractions. With no downstream oxide,
this is exactly the Level 3 parallel-path model, and the test suite checks it against
`calculate_parallel_path_flux` (Model 1) and `calculate_mixed_defect_flux_L6` (Model 2,
L3L6).

**Mixed: the other limit.** Sideways diffusion is infinitely fast, so each face presents
one $s$ and its paths act in parallel:

$$J_{face}(s) = \sum_k f_k\,j_k(s)$$

In Model 1 any pinhole then fixes its face at $\sqrt{P_{gas}}$ and the oxide on that face
stops mattering. That is the correct *limit*, not a best estimate: a real pinhole has a
spreading resistance (a disc of radius $r$ feeding a half-space conducts $4rD$), which
the limit sets to zero. In Model 2 the metal's surface kinetics keep a pinhole's face
finite, except on the downstream face under `downstream_recombination='instant'`, where a
downstream pinhole pins that face at $\sqrt{P_{dn}}$ as in Model 1.

**Limits, not bounds.** For a network of linear conductances, adding a conductance can
only raise the flux (Rayleigh's monotonicity law), so $J_{columns} \le J_{mixed}$ would
follow. The steps here are not linear in $s$: the Henry oxide goes as $s^2$, and the
surface steps are second order and saturate. The order is therefore not guaranteed, and
it does fail:

- **Model 1.** No wall has been found with $J_{mixed} < J_{columns}$: none of 16,000
  random walls did, and the test suite checks 200 more on every run.
- **Model 2.** Some walls do. In the same 16,000 random walls, 33 had
  $J_{mixed} < J_{columns}$, the worst by 4 %. The test suite keeps that wall as a
  regression case. Its mixed solution satisfies all three balance equations to better
  than $10^{-10}$, so this is the model, not round-off. It happens in a shipped study
  too: in the 316L pinhole map of `effect-of-downstream-oxide.ipynb` (Section 5, 1 µm of
  oxide on each face), 78 of 289 cells have `spread_ratio` below 1, down to 0.990.

Neither limit is guaranteed to bound the true flux either, since the model does not
compute the true flux. The wrapper reports `spread_ratio` $= J_{mixed}/J_{columns}$.
Where it is near 1, the defect geometry does not matter. Where it is far from 1 (either
way, in Model 2), the answer depends on how big the defects are and how they are spaced,
and the next step would be a spreading-resistance model with a pinhole radius.

## Other gases: not modelled yet

The only gas input on each side is the H₂ partial pressure. Another gas therefore acts
only by diluting the H₂. Adsorbed gases that block surface sites (CO, O₂, CO₂, N₂ …)
are not included.

A first version of this module did include them, as a competitive-Langmuir factor
$B = 1 + \sum_X K_X P_X$ on the vacant-site fraction, with invented $K_X$. It was taken
out (2026-11-29) for two reasons:

- No study has adsorption data for these surfaces, so every result was placeholder-driven.
- The group's microkinetic model (RMG mechanism, Cantera steady states, in the
  `Hydrogen-Surface-kinetics` repository) shows behaviour one constant per gas cannot
  fit. On Ni(111), 0.5 % CO blocks almost as much as 20 % CO.

The planned coupling is to take the effective dissociation rate constant
$k_{d,\mathrm{eff}}(T, \text{composition})$ from the Cantera steady states and use it in
place of $k_{diss}$ for the surface it describes. In Model 1 there is no surface step, so
other gases would still act only through $P_{H_2}$.

## Degrees of rate control

Each step's differential resistance on the common $s$ scale is

$$
r_{face} = -\frac{ds}{dJ},\qquad r_{metal} = \frac{1}{\beta}
$$

$r_{face}$ splits into an oxide part ($1/\alpha$, or $1/(2As)$ in Model 1) and a surface
part, $(1/\sqrt{K_{eq}})(1+t)^3/(2(a + ct))$, which is the Level 6 `surface_resistance`. The degree of rate control is $X_i = r_i/\sum r$. This equals
$\partial\ln J/\partial\ln k_i$, because each step's flux is proportional to its own rate
constant, so the $X_i$ sum to 1. On the columns wall it is the flux-weighted mean over the
columns, $X_i = \sum_c (w_cJ_c/J)X_{i,c}$, which still sums to 1. The test suite checks
it against finite differences.

The regime is the argmax over the five steps `surface_up`, `oxide_up`, `metal`,
`oxide_dn` and `surface_dn`. Defect bypass is not a regime: in the columns picture a
bypassed face hands its share to the other steps. The bypass is reported separately as
`frac_defect_up` and `frac_defect_dn`.

## What the shipped studies show (at their operating points)

These come from `effect-of-downstream-oxide.ipynb` (Sections 3 and 7) at 873 K and 1 bar
upstream, recomputed after the oxide solubility was split into separate Henry and
Sieverts values and the surface kinetics were replaced (December 2026). They depend on
placeholder data, so read them as what the model does, not as predictions. The
Hastelloy N and Incoloy 802 results come from those studies as they stood at
tag `studies-2026-final`, where they were archived.

- **Model 1.** The one-sided wall (upstream oxide only) is limited by the upstream
  oxide for 316L ($X$ = 0.65) and Incoloy 802 (0.72), and by the metal for Hastelloy N
  (0.72). Adding a second 1 µm oxide, with the same defects, on the downstream face cuts
  the flux to 0.31 (316L), 0.14 (Hastelloy N) and 0.35 (Incoloy 802) of the one-oxide
  value.
- **Model 1, where the oxide sits.** Moving a defect-free oxide from the upstream face to
  the downstream face changes nothing at low pressure, where the oxide alone limits. It
  matters at high pressure, where the metal takes part of the drop: at 10 MPa the flux
  falls by 22 % (316L), 7 % (Hastelloy N) and 27 % (Incoloy 802). A Henry layer's
  resistance falls as the pressure it sees rises, and the downstream face sees less.
- **Model 2, 316L (Guo).** With finite recombination, the bare downstream 316L surface
  is the largest resistance in the one-sided wall (`surface_dn` 0.56, upstream oxide
  0.43). The flux is 1.6× below L3L6, which assumes instant recombination. Moving the
  1 µm oxide to the downstream face leaves the flux unchanged at 1 bar (0.999). Putting
  a 1 µm oxide on both faces cuts it to 0.68. A downstream oxide only 0.1 µm thick
  *raises* it, by 1.24×: with the configured kinetics, the oxide surface releases
  hydrogen faster than the bare 316L surface, and a layer that thin adds little
  diffusion resistance. For the same reason, at 10 MPa moving a defect-free oxide
  wholly to the downstream face raises the flux 4.2×, and splitting it between the two
  faces raises it 9.1× whatever the proportions: neither surface is then bare 316L, and
  the flux no longer depends on where the oxide sits. All of this hangs on the kinetics
  of the two surfaces, which is reason to measure them.
- **Model 2, Hastelloy N and Incoloy 802.** Finite recombination changes the one-sided
  wall by only 2–5 % from the same wall with instant recombination. A second 1 µm oxide cuts the flux to 0.14 (Hastelloy N)
  and 0.17 (Incoloy 802). For Incoloy 802 the downstream surface then limits
  (`surface_dn` 0.52).
- **Defect geometry.** With the study defects in both oxides the two limits are far
  apart in Model 1, where a pinhole short-circuits its face in the mixed limit
  (`spread_ratio` 78–495), and in Model 2 for Hastelloy N (101) and Incoloy 802 (10).
  With one face defect-free they come closer (about 1.4–3). There, how the defects are
  sized and spaced matters. 316L in Model 2 is the exception: the limits stay within
  7 % (1.06 with defects on both faces, 1.02–1.04 with one face defect-free).

### What the two-sided sensitivity analysis shows

```{warning}
These results were computed before the oxide solubility was split and the surface
kinetics were replaced (December 2026), and have not been re-run. The defaults now sit
in different regimes (see above), so the numbers below are likely out of date. They will
be replaced when the studies are redone.
```

`sensitivity_regime_two_sided.ipynb` (Model 2, isothermal at 873 K, 32 sampled
parameters, 3,150–3,500 rows per regime cluster) gave the same picture in all three
studies, the two archived ones included:

- Inside the `oxide_dn` and `surface_dn` clusters, a downstream parameter was the top
  driver of log flux: `oxide_thickness_dn` at 3.2–4.4× the dummy-parameter noise floor,
  and `k_diss_ref_dn` at 5.5–6.7×. Once a downstream step limits the wall, that step's
  own properties set the flux, as they would for an upstream step.
- In the untargeted `metal` preset, downstream parameters only just cleared the noise
  floor (at most 1.2×). Over the default ranges, the downstream face mattered only when a
  downstream step became the slow one.
