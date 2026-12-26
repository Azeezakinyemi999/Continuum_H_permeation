# Complete Parameter Reference

Every input required to run the model, extracted from [`calculations/`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/tree/main/calculations/) and the active study config. Generated against `ACTIVE_STUDY = 'Guo_etal_2025_316L'`; values change per study, names and units do not.

**The authoritative flat set is `DEFAULT_PARAMS_LEVEL3L6` — 30 parameters.** `DEFAULT_PARAMS_LEVEL3` is the same set minus the 10 surface-kinetics entries, with the Henry-form oxide solubility pair (`K_ox_henry_ref`, `H_sol_ox_henry`) in place of the Sieverts pair (20 parameters).

Counts: **30 total** = 25 with a range in the L3L6 SA + 5 never sampled.

The metal is a perfect lattice at every level, so it has only lattice-transport parameters. There are no trap or lattice-site-density parameters: hydrogen trapping does not change the steady-state flux and was removed from the model (see [STEADY_STATE.md](STEADY_STATE.md)). There are no metal grain-boundary parameters either; grain boundaries appear only in the oxide, as a defect path (section E).

---

## A. Metal bulk transport — 5

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `D_ref` | 2.8e-11 | m²/s | lattice diffusivity at `T_ref_metal` |
| `E_D` | 52102 | J/mol | activation energy for diffusion |
| `K_s_ref` | 0.039 | mol m⁻³ Pa⁻⁰·⁵ | Sieverts constant at `T_ref_metal` |
| `H_s` | 9648 | J/mol | heat of solution |
| `T_ref_metal` | 673 | K | measurement reference temperature — **fixed** |

## B. Oxide bulk transport — 5

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `D_ox_ref` | 9.6e-19 | m²/s | oxide diffusivity at `T_ref_oxide` |
| `E_D_ox` | 70434 | J/mol | oxide diffusion activation energy |
| `K_ox_henry_ref` | 1.12e-3 | mol m⁻³ **Pa⁻¹** | oxide solubility, Henry form (Model 1). An equivalent constant, `K_ox_ref / sqrt(P_cal_henry)` with `P_cal_henry` = 1e5 Pa (the pressure of the Nemanič 2023 data), not a measurement; see docs/caveats.md |
| `H_sol_ox_henry` | 89566 | J/mol | oxide heat of solution, Henry form (Model 1) |

Level 3L6 (Model 2) replaces these two with the Sieverts pair, which is the fit to the data:

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `K_ox_ref` | 0.35417 | mol m⁻³ Pa⁻⁰·⁵ | oxide solubility, Sieverts form (Model 2) |
| `H_sol_ox` | 89566 | J/mol | oxide heat of solution, Sieverts form (Model 2): Q_p − E_D_ox with Q_p = 160 kJ/mol, from Nemanič 2023 (673 K) and Tanaka 2011 (1273 K) |
| `T_ref_oxide` | 673 | K | measurement reference — **fixed** |

## C. Geometry — 2

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `metal_thickness` | 1e-3 | m | wall thickness — from `CONDITIONS['L_metal']` |
| `oxide_thickness` | 1e-6 | m | oxide layer — from `CONDITIONS['L_oxide']` |

> Both thicknesses now come from `CONDITIONS`, which is the single description of the wall being simulated. The oxide entry keeps a `sample_thickness` (4.8e-8 m) recording the specimen its transport data were measured on; nothing reads it. Until recently that value silently won, and every model call ran a geometry 20× thinner than this table claimed.

## D. Operating conditions — 3

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `P_upstream` | 1e5 | Pa | upstream H₂ partial pressure |
| `P_downstream` | 0 | Pa | downstream pressure — **fixed** |
| `temperature` | 873 | K | operating temperature (pinned in SA) |

## E. Oxide defects (Level 3) — 5

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `f_pinhole` | 0.01 | – | pinhole area fraction |
| `f_crack` | 0.005 | – | crack area fraction |
| `f_gb_defect` | 0.005 | – | oxide grain-boundary area fraction |
| `crack_thickness_factor` | 0.1 | – | $L_{crack} = f \times L_{oxide}$ |
| `gb_diffusivity_factor` | 10 | – | $D_{gb} = f \times D_{oxide}$ |

## F. Oxide surface kinetics (Level 6) — 5

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `k_diss_ref` | 3.387e-10 | mol m⁻² s⁻¹ Pa⁻¹ | dissociation rate constant at `T_ref_surface` (Serra & Perujo 1997 Eq. 4, Cr₂O₃ on MANET) |
| `E_diss` | 58383 | J/mol | dissociation activation energy |
| `K_eq_ref` | 3.64e-5 | Pa⁻¹ | Langmuir adsorption equilibrium constant (placeholder) |
| `H_eq` | 20000 | J/mol | adsorption enthalpy |
| `T_ref_surface` | 965 | K | reference temperature — **fixed** |

## G. Metal surface kinetics (Level 6) — 5

| Parameter | Value | Units | Meaning |
|---|---|---|---|
| `k_diss_metal_ref` | 2.6287e-11 | mol m⁻² s⁻¹ Pa⁻¹ | metal dissociation rate constant |
| `E_diss_metal` | 54996 | J/mol | metal dissociation activation energy |
| `K_eq_metal_ref` | 1.52e-3 | Pa⁻¹ | metal Langmuir constant |
| `H_eq_metal` | 19297 | J/mol | metal adsorption enthalpy |
| `T_ref_surface_metal` | 673 | K | reference temperature — **fixed** |

---

## H. Never sampled in the SA — 5

`T_ref_metal`, `T_ref_oxide`, `P_downstream`, `T_ref_surface`, `T_ref_surface_metal`

Reference temperatures are measurement anchors (varying them is meaningless), and `P_downstream` is 0 by construction.

`temperature` **is** in `SUGGESTED_RANGES_*` but is removed before sampling by `presets_without(REGIME_PRESETS, 'temperature')` and pinned via `fixed_params` — see [`sensitivity.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/sensitivity.py). So the L3L6 SA samples **24** parameters, not 25 (and the L3 SA 16, not 17).

---

## I. Additional inputs not in the flat dict

These live in structured config dicts or as function defaults, and never appear in `DEFAULT_PARAMS_*`.

### Structured-dict only

| Parameter | Value | Location | Meaning |
|---|---|---|---|
| `use_sieverts_pinhole` | `False` | `OXIDE_DEFECTS` | pinhole boundary-condition mode |
| `area_fraction` | 0.02 | `OXIDE_DEFECTS` | total defect fraction (= sum of components) |
| `type` | `'mixed'` | `OXIDE_DEFECTS` | defect-population label |

### Function defaults

| Parameter | Default | Function |
|---|---|---|
| `n_profile_points` | 100 | [`calculate_concentration_profile`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/interface_solver.py) |
| `rule`, `threshold` | `'argmax'`, 0.5 | [`assign_regime`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/sensitivity.py) |
| `method` | `'brentq'` | [`solve_interface_pressure`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/interface_solver.py) |

### Sweep and SA controls

| Parameter | Value | Location |
|---|---|---|
| `T_range`, `n_T_points` | (623, 1200), 20 | `CONDITIONS` |
| `P_range`, `n_P_points` | (1e-4, 1e12), 40 | `CONDITIONS` |
| `L_metal_range`, `n_L_points` | (1e-4, 5e-3), 20 | `CONDITIONS` |
| `L_oxide_range` | (1e-7, 1e-5) | `CONDITIONS` |
| `DEFAULT_SWEEP_TEMPERATURES` | (773, 1073, 1273) K | study config |
| `SEED` | 42 | notebook cell 3 |
| `TARGET_CLUSTER_SIZE` | — | `sensitivity.py` |

---

## I2. Two-sided wall (`two_sided_model_wrapper`)

Everything in A–H, plus the downstream face. The upstream oxide keeps the names above; the
downstream oxide has the same names with suffix `_dn`. All of these are optional in a study
file: `model_config.py` supplies the fallback shown.

| Parameter | Fallback | Source in `study_config.py` | Meaning |
|---|---|---|---|
| `oxide_thickness_dn` | 0 (bare face) | `CONDITIONS['L_oxide_downstream']` | downstream oxide thickness, m |
| `D_ox_ref_dn`, `E_D_ox_dn`, `K_ox_ref_dn`, `H_sol_ox_dn`, `K_ox_henry_ref_dn`, `H_sol_ox_henry_dn`, `T_ref_oxide_dn` | upstream oxide | `OXIDES[OXIDE_DOWNSTREAM]` | downstream oxide transport |
| `f_pinhole_dn`, `f_crack_dn`, `f_gb_defect_dn`, `crack_thickness_factor_dn`, `gb_diffusivity_factor_dn` | upstream defects | `OXIDE_DEFECTS_DOWNSTREAM` | downstream oxide defects |
| `k_diss_ref_dn`, `E_diss_dn`, `K_eq_ref_dn`, `H_eq_dn`, `T_ref_surface_dn` | upstream oxide | `OXIDES[OXIDE_DOWNSTREAM]['surface_kinetics']` | downstream oxide surface (Model 2) |
| `downstream_recombination` | `'finite'` | `MODEL_OPTIONS` | `'instant'` = the one-sided wall's boundary |

Each side's gas is its H₂ partial pressure only (`P_upstream`, `P_downstream`); other
gases are not modelled. Ranges and regime presets:
`SUGGESTED_RANGES_TWO_SIDED`, `REGIME_PRESETS_TWO_SIDED`. Theory: `docs/theory/two-sided-wall.md`.

---

## J. Outputs — not inputs

Do not supply these; the model computes them.

$\theta$ (surface coverage), $\Phi$, `PRF`, `flux`, `permeability`, `C_up`/`C_down`/`C_array`, `P_interface`, `regime` / `regime_hierarchy`, `frac_surface`/`frac_oxide`/`frac_metal`/`frac_defect`.

Also derived, not independent: `D_0`, `K_s0`, `Phi_0`, `Phi_ref`, `Q_p` in `METALS`, and `D_ox_0`, `K_ox_0`, `Phi_ox_ref`, `Q_p_ox_J_per_mol` in `OXIDES`. These are alternate Arrhenius parameterisations of the same transport data — the model reads the `*_ref` + `E_*`/`H_*` form.

---

## K. Minimum set per level

| Level | Needs | Count |
|---|---|---|
| L1 — perfect metal | A + C(metal) + D | 9 |
| L2a — perfect oxide | B + C(oxide) + D | 9 |
| L2b — oxide + metal series | A + B + C + D | 15 |
| L3 — defective oxide | + E | 20 |
| L3L6 — + surface kinetics | A–G, with the Sieverts oxide pair | 30 |
