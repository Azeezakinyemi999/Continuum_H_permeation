# Complete Output Reference

Every quantity the model returns, function by function, extracted by AST-parsing [`calculations/`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/tree/main/calculations/) and verified by execution where possible. Companion to [PARAMETERS.md](PARAMETERS.md).

Generated against `ACTIVE_STUDY = 'Guo_etal_2025_316L'`.

---

## 1. The headline outputs — what a full run gives you

These are the top-level entry points the sensitivity analysis calls. **Verified by execution**, not just parsed.

### `level3_model_wrapper(params_dict)` → 18 keys

[`sensitivity.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/sensitivity.py) — `level3_model_wrapper`: Level 3, a defective oxide on a perfect metal (lattice diffusivity only).

| Key | Example | Units | Meaning |
|---|---|---|---|
| `flux` | 1.243e-07 | mol m⁻² s⁻¹ | **total permeation flux** |
| `permeability` | 3.935e-13 | mol m⁻¹ s⁻¹ Pa⁻⁰·⁵ | apparent permeability, $J L_{tot}/\Delta\sqrt{P}$ |
| `permeance` | 3.931e-10 | mol m⁻² s⁻¹ Pa⁻⁰·⁵ | $J/\Delta\sqrt{P}$ |
| `PRF` | 34.81 | – | permeation reduction factor |
| `P_interface` | 30.23 | Pa | pressure at the oxide/metal interface |
| `flux_intact` | 7.373e-08 | mol m⁻² s⁻¹ | flux through intact oxide |
| `flux_defect` | 5.059e-08 | mol m⁻² s⁻¹ | flux through defect paths |
| `flux_bare_metal` | 4.328e-06 | mol m⁻² s⁻¹ | reference flux, no oxide |
| `defect_enhancement` | 1.652 | – | defect path enhancement |
| `frac_oxide` | 0.5927 | – | oxide's degree of rate control (share of total) |
| `frac_metal` | 3.584e-04 | – | fraction in metal |
| `frac_defect` | 0.4069 | – | fraction in defect paths |
| `regime` | `'oxide'` | – | **argmax regime label** |
| `D_metal` | 2.364e-10 | m²/s | lattice diffusivity at T |
| `K_s_metal` | 0.05789 | mol m⁻³ Pa⁻⁰·⁵ | Sieverts constant at T |
| `D_ox` | 1.717e-17 | m²/s | oxide diffusivity at T |
| `K_ox` | 0.04384 | mol m⁻³ Pa⁻¹ | oxide solubility at T: Henry (`K_ox_henry_ref`) in L3; Sieverts (`K_ox_ref`, mol m⁻³ Pa⁻⁰·⁵) in L3L6, where it is 13.86 |
| `temperature` | 873 | K | echo of input |

With `return_full_record=True`, adds 2 more: `regime_hierarchy`, `dominant_path`.

### `level3L6_model_wrapper(params_dict)` → 23 keys

[`sensitivity.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/sensitivity.py) — `level3L6_model_wrapper`: Level 3 with surface kinetics (Model 2).

Same as above except: **no** `flux_bare_metal`, `frac_defect`, `defect_enhancement`; **adds** these 8. The shared keys take their own values (e.g. `flux` 8.645e-08, `frac_oxide` 0.8474, `frac_metal` 0.09159, `regime` `'oxide'`).

| Key | Example | Units | Meaning |
|---|---|---|---|
| `frac_surface` | 6.096e-02 | – | surface step's degree of rate control |
| `theta` | 0.6220 | – | **Langmuir surface coverage** |
| `Phi_transport` | 2.342e-13 | mol m⁻¹ s⁻¹ Pa⁻⁰·⁵ | tier-3 transport permeability |
| `eta_surf` | 0.9837 | – | surface efficiency, $\Phi_{app}/\Phi_{transport}$ |
| `k_diss` | 1.573e-10 | mol m⁻² s⁻¹ Pa⁻¹ | oxide dissociation rate at T |
| `K_eq` | 2.799e-05 | Pa⁻¹ | oxide adsorption equilibrium at T |
| `k_diss_metal` | 2.498e-10 | mol m⁻² s⁻¹ Pa⁻¹ | metal dissociation rate at T |
| `K_eq_metal` | 3.349e-03 | Pa⁻¹ | metal adsorption equilibrium at T |

With `return_full_record=True`, adds 2 more: `system_rate_limiting`, `dominant_path`.

> ⚠️ Two things the verification run surfaced. `PRF` is **NaN** from the L3L6 wrapper by construction: it computes no bare-metal flux with surface kinetics to divide by, so it returns `np.nan` (it is finite from L3). And `T_operating = 873 K` sits above both data windows, 316L `[468, 823] K` and Cr₂O₃ `[473, 773] K`. `get_metal_properties_at_T` and `get_oxide_properties_at_T` therefore print an extrapolation warning (from `_warn_if_extrapolating` in [`oxide_permeation.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/oxide_permeation.py)); the two wrappers evaluate their Arrhenius terms inline and print nothing.

### `two_sided_model_wrapper(params_dict, model=1|2)` → 18 keys

[`sensitivity.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/calculations/sensitivity.py) — the two-sided wall (`calculations/two_sided.py`). Columns combination unless stated.

| Key | Units | Meaning |
|---|---|---|
| `flux` | mol m⁻² s⁻¹ | columns flux: no sideways diffusion in the metal (the primary result) |
| `flux_mixed` | mol m⁻² s⁻¹ | mixed flux: infinitely fast sideways diffusion (the other limit) |
| `spread_ratio` | – | `flux_mixed / flux`: how far apart the two limits are. Not a bound; it can fall below 1 in Model 2 |
| `permeability`, `permeance` | as L3 | apparent, over metal + both oxides |
| `PRF`, `flux_bare_metal` | –, mol m⁻² s⁻¹ | same wall and gases with both oxides removed |
| `frac_surface_up`, `frac_oxide_up`, `frac_metal`, `frac_oxide_dn`, `frac_surface_dn` | – | degrees of rate control (sum to 1) |
| `frac_defect_up`, `frac_defect_dn` | – | share of the flux through columns with a defect on that face |
| `P_interface_up`, `P_interface_dn` | Pa | $s^2$ at each metal face, intact/intact column |
| `temperature` | K | echo of input |
| `regime` | – | argmax of the five `frac_*` steps |

With `return_full_record=True`, adds `dominant_column` (e.g. `intact/pinhole`).

---

## 2. `permeation_calc.py` — bulk metal transport (Level 1)

The metal is a perfect lattice at every level: hydrogen dissolves as atoms (Sieverts) and diffuses with the lattice diffusivity. There is no trapping or metal grain-boundary output: trapping does not change the steady-state flux and was removed from the model (see [STEADY_STATE.md](STEADY_STATE.md)), and the metal carries no grain-boundary fast path.

| Function | Returns |
|---|---|
| `sieverts_concentration()` | scalar: `concentration` [mol/m³] |
| `fick_flux()` | scalar: `flux` [mol m⁻² s⁻¹] |
| `calculate_simple_metal_flux()` | **7 keys:** `flux`, `C_up`, `C_down`, `permeability`, `Diffusivity`, `solubility`, `units` |

## 3. `oxide_permeation.py` — oxide transport (Levels 2–3)

| Function | Returns |
|---|---|
| `molecular_diffusion_flux()` | scalar: `flux` |
| `calculate_oxide_resistance()` | scalar: `resistance` |
| `calculate_metal_resistance()` | scalar: `resistance` |
| `get_oxide_properties_at_T()` | **3 keys:** `D_ox`, `K_ox`, `thickness` |
| `get_metal_properties_at_T()` | **2 keys:** `D_metal`, `K_s_metal` |
| `compare_resistances()` | **5 keys:** `R_oxide`, `R_metal`, `ratio`, `limiting_mechanism`, `P_interface` |
| `calculate_transition_pressure()` | scalar: `P_transition` |
| `pressure_dependence_analysis()` | `results` — array/dict over the pressure sweep |

## 4. `interface_solver.py` — oxide/metal coupling

| Function | Returns |
|---|---|
| `calculate_metal_flux_sieverts()` | scalar: `flux` |
| `solve_interface_pressure()` | **7 keys:** `P_interface`, `P_upstream`, `P_downstream`, `flux`, `flux_error`, `converged`, `P_interface_normalized` |
| `calculate_concentration_profile()` | **8 keys:** `x_oxide`, `C_oxide`, `x_metal`, `C_metal`, `x_all`, `C_all`, `P_interface`, `C_discontinuity` |
| `calculate_oxide_metal_system()` | `solution` dict |

## 5. `parallel_oxide_defect_paths.py` — defect paths (Level 3)

| Function | Returns |
|---|---|
| `calculate_defect_path_flux()` | scalar: `flux_defect` |
| `calculate_parallel_path_flux()` | **14 keys:** `flux_total`, `flux_intact_contribution`, `flux_defect_contribution`, `flux_intact_per_area`, `flux_defect_per_area`, `dominant_path`, `defect_enhancement_factor`, `area_fraction_defect`, `P_interface_intact`, `regime_intact`, `regime_classification`, `regime`, `regime_base`, `regime_detail` |
| `calculate_PRF()` | **8 keys:** `PRF`, `PRF_perfect`, `efficiency`, `regime`, `test_pressure`, `flux_bare_metal`, `flux_with_oxide`, `flux_reduction_factor` |

## 6. `surface_kinetics.py` — surface steps (Level 6)

| Function | Returns |
|---|---|
| `get_all_properties()` | **8 keys:** `k_diss`, `k_recomb`, `K_eq`, `D_ox`, `K_ox`, `L_ox`, `D_m`, `K_s_m` |
| `compute_permeances()` | tuple: `alpha`, `beta` |
| `g_theta()`, `sqrt_P_int_from_theta()`, `surface_resistance()` | scalars |
| `surface_flux()`, `oxide_flux()`, `metal_flux()` | scalar fluxes |
| `solve_steady_state_flux_L1L6()` | **6 keys:** `theta`, `P_int`, `J_ss`, `beta`, `rate_limiting`, `resistances` |
| `solve_steady_state_flux_L2aL6()` | **6 keys:** `theta`, `P_surf`, `J_ss`, `alpha`, `rate_limiting`, `resistances` |
| `solve_steady_state_flux()` | **10 keys:** `theta`, `P_int`, `J_ss`, `J_surface`, `J_oxide`, `J_metal`, `alpha`, `beta`, `rate_limiting`, `resistances` |
| `solve_steady_state_flux_direct()` | same **10 keys** |
| `calculate_path_flux_L6()` | **10 keys:** `flux`, `theta`, `P_int`, `path_type`, `alpha`, `beta`, `kinetics_used`, `flux_balance`, `resistances`, `rate_limiting` (on a failed coverage solve, 7 keys instead: `flux`, `theta`, `P_int` as NaN, `path_type`, `alpha`, `beta`, `error`) |
| `calculate_parallel_path_flux_L6()` | **16 keys:** `J_total`, `enhancement_factor`, `dominant_path`, `fraction_intact`, `fraction_defect`, `flux_from_intact`, `flux_from_defect`, `fraction_from_defect`, `intact_path`, `defect_path`, `alpha_intact`, `alpha_defect`, `alpha_ratio`, `defect_type`, `thickness_factor`, `diffusivity_factor` |
| `calculate_mixed_defect_flux_L6()` | **15 keys:** `J_total`, `enhancement_factor`, `dominant_path`, `dominant_fraction`, `flux_breakdown`, `fraction_intact`, `total_defect_fraction`, `intact_path`, `defect_paths`, `system_rate_limiting`, `dominant_resistances`, `alpha_intact`, `defect_config`, `flux_weighted_resistances`, `failed_paths`. The one L3+L6 solver. `system_rate_limiting` is the dominant path's limiting step, or `'mixed'` when no path carries 70 % of the flux; `failed_paths` lists defect paths whose coverage solve failed and were left out. If the intact path fails it returns only `J_total` (NaN) and `error` |

## 7. `classify_regime.py` — regime labels

| Function | Returns |
|---|---|
| `classify_regime_level2()` | **6 keys:** `model_level`, `base_regime`, `regime_hierarchy`, `regime_detail`, `regime_subdetail`, `classification_depth` |
| `classify_regime_level3()` | the 6 above **+** `flux_ratio_defect_to_intact` |

A metal-limited wall is labelled `metal_limited`, with no second tier.

**Regime label vocabulary.** `base_regime`: `surface_limited`, `oxide_limited`, `metal_limited`. `regime_detail` (oxide-limited walls only): `defect_limited`, `regime_intact_oxide`. `regime` (argmax, used by the SA): `surface`, `oxide`, `metal`, `defect`.

## 8. `sensitivity.py` — SA outputs

### `givendata_sensitivity_by_regime()` → nested `results[regime][metric]`

Each entry: `n` (cluster size), `log` (whether log₁₀ was applied), `pawn`, `delta`, `floor`, and `skipped` if the cluster was too small.

### `summarize_givendata()` → tidy DataFrame, 9 columns

`regime`, `metric`, `parameter`, `pawn_median`, `delta`, `S1_givendata`, `n`, `floor`, `delta_over_floor`

`delta_over_floor` ≤ 1 means **not resolved above the dummy-parameter noise floor** — the go/no-go column for reading any ranking.

Metrics available: **L3** `['flux', 'permeability', 'PRF']` (`REGIME_SA_METRICS_L3`), **L3L6** `['flux', 'permeability', 'theta']` (`REGIME_SA_METRICS`), **two-sided** `['flux', 'PRF', 'spread_ratio']` (`REGIME_SA_METRICS_TWO_SIDED`).

### Other returns

| Function | Returns |
|---|---|
| `run_global_lhs_scan()` | tuple of 2 — samples DataFrame, records DataFrame |
| `run_targeted_regime_scans()` | tuple of 4 |
| `load_regime_scans()` | tuple of 3 |
| `partition_by_regime()` | `partition` dict, keyed by regime label |
| `size_draws_for_target()` | `sized` dict — draws per preset |
| `regime_comparison_matrix()` | `df`, `mat` |
| `check_against_config()` | `problems` list |
| `top_drivers()` | ranked parameter list |
| `plot_*()` (4 functions) | matplotlib `fig` |

---

## 9. Quick index — where to get a given quantity

| You want | Read |
|---|---|
| Permeation flux | `flux` / `J_ss` / `J_total` |
| Permeability | `permeability` |
| Barrier effectiveness | `PRF`, `PRF_perfect`, `efficiency`, `flux_reduction_factor` |
| Which step limits transport | `regime`, `rate_limiting`, `system_rate_limiting`, `limiting_mechanism` |
| Resistance split | `frac_surface`, `frac_oxide`, `frac_metal`, `frac_defect`, `resistances` |
| Diffusivity and solubility at T | `D_metal`, `K_s_metal`, `D_ox`, `K_ox` |
| Surface coverage | `theta` |
| Spatial profiles | `x_all`, `C_all`, `x_metal`, `C_metal` (`calculate_concentration_profile`) |
| Interface pressure | `P_interface`, `P_int`, `C_discontinuity` |
| Intact vs defect split | `flux_intact`, `flux_defect`, `dominant_path`, `flux_breakdown` |
| Numerical health | `converged`, `flux_error`, `flux_balance`, `error`, `failed_paths` |
| Sensitivity ranking | `delta`, `pawn_median`, `delta_over_floor` |
