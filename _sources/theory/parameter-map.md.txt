# Parameter map

One quantity, many names. The metal's diffusivity is called `D` at Level 1, `D_m`
at L1L6, `D_metal` inside a properties dict, and `D_ref` in the study
configuration — four spellings of one number, and that is before the sensitivity
analysis renames the wall thicknesses again.

That is survivable. What is not survivable is the reverse: a single name carrying
more than one meaning. `thickness` is the metal in {doc}`level1-metal` and the
oxide in {doc}`level2-oxide`; `alpha` is the oxide permeance in one module and the
crack-thinning factor in another. Nothing errors when those are confused.

This page inventories both, and proposes one canonical name per quantity.

```{warning}
**The canonical names below are a PROPOSAL, except where marked ✅.**

Every unmarked name in a "canonical" column is what a quantity *would* be called
under a unified scheme; the "replaces" column holds the name that is real today and
that you must use. A ✅ marks one that has since been adopted, and for those the
canonical name is the real one.

Adopted so far: three model switches, all since removed (the two trapping switches
went with trapping, see {doc}`../STEADY_STATE`, and the grain-boundary switch when
Levels 4 and 5 were removed after v1.4.0); `f_gb_defect`,
`data_pressure_range`, `crack_thickness_ratio` and `gb_diffusivity_ratio`; and the
`thickness` function parameters. Each was taken because the short name meant two
different things in two places, not for tidiness. `alpha` and `beta` in
`calculations.surface_kinetics` are left alone on purpose: they are the permeances
the theory chapters derive under those symbols.
```

## How to read it

**Three naming layers.** The same physical quantity is named independently at
each, and a rename has to cross all three to be complete:

```{list-table}
:header-rows: 1
:widths: 22 78

* - layer
  - where it lives
* - function argument
  - the positional parameters of each level's entry point
* - dict key
  - inside `oxide_props`, `metal_props` and the defect configuration
* - study configuration
  - `CONDITIONS`, `METALS`, `OXIDES`, `OXIDE_DEFECTS`, and the
    flat `DEFAULT_PARAMS_LEVEL3` / `DEFAULT_PARAMS_LEVEL3L6` the sensitivity
    analysis varies
```

**Three suffixes, used consistently in the proposal.** A bare name is the value
*at the operating temperature*; `_ref` is the value *at the reference
temperature*; `_energy` or `_enthalpy` is the Arrhenius exponent that connects
them. The current code blurs this — `D_ref` and `D_metal` are related but
genuinely different numbers, and no present naming makes that visible.

---

## A. Metal bulk transport

```{list-table}
:header-rows: 1
:widths: 34 30 36

* - canonical
  - quantity (units)
  - replaces
* - `metal_diffusivity`
  - lattice diffusivity at T, m²/s
  - `D` · `D_m` · `D_metal`
* - `metal_diffusivity_ref`
  - same, at reference T
  - `D_ref`
* - `metal_diffusivity_prefactor`
  - Arrhenius D₀, derived
  - `D_0`
* - `metal_diffusion_energy`
  - activation energy, J/mol
  - `E_D`
* - `metal_solubility`
  - Sieverts constant at T
  - `K_s` · `K_s_m` · `K_s_metal`
* - `metal_solubility_ref`
  - same, at reference T
  - `K_s_ref`
* - `metal_solubility_prefactor`
  - derived
  - `K_s0`
* - `metal_solution_enthalpy`
  - enthalpy of solution, J/mol
  - `H_s`
* - `metal_permeability_ref`
  - Φ = D·K_s at reference T
  - `Phi_ref`
* - `metal_permeability_prefactor`
  - derived
  - `Phi_0`
* - `metal_permeability_energy`
  - E_D + ΔH_s, derived
  - `Q_p`
* - `metal_thickness`
  - wall thickness, m
  - `thickness` · `L_m` · `L_metal` · `metal_thickness`
* - `metal_reference_temperature`
  - Arrhenius anchor, K
  - `T_ref` (in METALS) · `T_ref_metal`
```

## B. Oxide bulk transport

```{list-table}
:header-rows: 1
:widths: 34 30 36

* - canonical
  - quantity (units)
  - replaces
* - `oxide_diffusivity`
  - H₂ (Model 1) or H (Model 2) diffusivity at T, m²/s
  - `D_ox` — already uniform
* - `oxide_diffusivity_ref`
  - same, at reference T
  - `D_ox_ref`
* - `oxide_diffusivity_prefactor`
  - derived
  - `D_ox_0`
* - `oxide_diffusion_energy`
  - activation energy
  - `E_D_ox`
* - `oxide_solubility`
  - Henry (Model 1) or Sieverts (Model 2) constant at T
  - `K_ox` — already uniform
* - `oxide_solubility_ref`
  - Sieverts constant (Model 2) at reference T
  - `K_ox_ref`
* - `oxide_henry_solubility_ref`
  - Henry constant (Model 1) at reference T; matched to `K_ox_ref` at `P_cal_henry`
  - `K_ox_henry_ref`
* - `oxide_solubility_prefactor`
  - derived
  - `K_ox_0`
* - `oxide_solution_enthalpy`
  - enthalpy of solution
  - `H_sol_ox` (Sieverts) · `H_sol_ox_henry` (Henry)
* - `oxide_permeability_ref`
  - Φ_ox at reference T
  - `Phi_ox_ref`
* - `oxide_permeability_energy`
  - its activation energy
  - `Q_p_ox_J_per_mol` — the only name carrying its units
* - `oxide_thickness`
  - layer thickness, m
  - `thickness` · `L_ox` · `L_oxide` · `oxide_thickness`
* - `oxide_reference_temperature`
  - Arrhenius anchor, K
  - `T_ref` (in OXIDES) · `T_ref_oxide`
```

Which model the oxide is in decides the *units* of its solubility — see
{doc}`two-models`. At temperature both are called `K_ox`; the reference values have
separate names, because one number cannot serve both laws (see {doc}`../caveats`).

## C. Operating point and sweep ranges

```{list-table}
:header-rows: 1
:widths: 34 30 36

* - canonical
  - quantity
  - replaces
* - `upstream_pressure`
  - charging-face H₂ pressure, Pa
  - `P_up` · `P_upstream`
* - `downstream_pressure`
  - exit-face pressure, Pa
  - `P_down` · `P_downstream`
* - `operating_temperature`
  - wall temperature, K
  - `temperature` · `T_K` · `temperature_K` · `T_operating`
* - `sweep_pressure_range`
  - SA span for upstream pressure
  - `P_range`
* - `sweep_temperature_range`
  - SA span for temperature
  - `T_range`
* - `sweep_metal_thickness_range`
  - SA span
  - `L_metal_range`
* - `sweep_oxide_thickness_range`
  - SA span
  - `L_oxide_range`
* - `sweep_defect_fraction_range`
  - SA span
  - `defect_fraction_range`
* - `sweep_dissociation_rate_range`
  - SA span
  - `k_diss_sweep_range`
* - `n_sweep_samples`
  - samples per SA axis
  - `n_points` (in CONDITIONS)
* - `defect_fractions_compared`
  - the discrete fractions a figure contrasts
  - `defect_fractions_compare`
* - `defect_limit_check`
  - the limit case the notebooks assert
  - unchanged
```

## D. Surface kinetics — Model 2 only

```{list-table}
:header-rows: 1
:widths: 40 26 34

* - canonical
  - quantity
  - replaces
* - `oxide_dissociation_rate`
  - rate constant, gas/oxide surface
  - `k_diss` · `k_diss_ref`
* - `oxide_dissociation_energy`
  - its activation energy
  - `E_diss`
* - `oxide_surface_equilibrium`
  - adsorption/absorption equilibrium constant
  - `K_eq` · `K_eq_ref`
* - `oxide_surface_enthalpy`
  - its reaction enthalpy
  - `H_eq`
* - `oxide_surface_reference_temperature`
  - Arrhenius anchor
  - `T_ref` (oxide surface block) · `T_ref_surface`
* - `metal_dissociation_rate`
  - rate constant, bare metal at a pinhole
  - `k_diss_metal` · `k_diss_metal_ref`
* - `metal_dissociation_energy`
  - its activation energy
  - `E_diss_metal`
* - `metal_surface_equilibrium`
  - equilibrium constant, bare metal
  - `K_eq_metal` · `K_eq_metal_ref`
* - `metal_surface_enthalpy`
  - its reaction enthalpy
  - `H_eq_metal`
* - `metal_surface_reference_temperature`
  - Arrhenius anchor
  - `T_ref` (metal surface block) · `T_ref_surface_metal`
```

```{note}
This is the most systematic block in the configuration as it stands. The
oxide/metal pairing is consistent throughout — one surface per exposed material,
five parameters each — and only the `_ref` suffix wobbles between the nested and
flattened forms. At the configuration layer the two models are cleanly nested:
`DEFAULT_PARAMS_LEVEL3L6` is a strict superset of `DEFAULT_PARAMS_LEVEL3`, adding
exactly these ten names and removing none.
```

## E. Metal microstructure — removed

The metal is a perfect lattice at every level, so there is no grain size, boundary
width, boundary character or metal grain-boundary diffusivity ratio to name. These
names left the code with Levels 4 and 5; the last release that has them is v1.4.0.
Grain boundaries in the **oxide** remain, as a defect path (section F).

## F. Oxide defects

```{list-table}
:header-rows: 1
:widths: 34 30 36

* - canonical
  - quantity
  - replaces
* - `pinhole_area_fraction`
  - area share with no oxide
  - `f_pinhole` · `components['pinholes']`
* - `crack_area_fraction`
  - area share with thinned oxide
  - `f_crack` · `components['cracks']`
* - `oxide_gb_area_fraction`
  - area share through oxide boundaries
  - `f_gb_defect` · `components['grain_boundaries']`
* - `total_defect_area_fraction`
  - their sum
  - `area_fraction` · `defect_area_fraction`
* - `crack_thickness_ratio`
  - L_crack / L_oxide
  - `thickness_factor` · `crack_thickness_factor`
* - `oxide_gb_diffusivity_ratio`
  - D_gb / D_oxide
  - `diffusivity_factor` · `gb_diffusivity_factor` · `beta` (in `calculations.permeability`)
* - `defect_population`
  - which defect type a call models
  - `type` · `defect_type`
* - `pinhole_uses_sieverts`
  - whether a pinhole takes the Sieverts limit
  - `use_sieverts_pinhole`
```

## G. Model switches and numerics

```{list-table}
:header-rows: 1
:widths: 34 30 36

* - canonical
  - quantity
  - replaces
* - `n_profile_points`
  - wall discretisation
  - `n_points` (function argument)
```

The three model switches adopted here earlier have all been removed with the physics
they switched (section I, `include_gb_*`).

## H. Provenance — not physics

These describe where a number came from. Mistaking one for a model input is a
recorded error in this project: a sample thickness is the specimen the data were
measured on, never the wall being simulated.

```{list-table}
:header-rows: 1
:widths: 34 30 36

* - canonical
  - quantity
  - replaces
* - `data_sample_thickness`
  - specimen thickness the source data used
  - `sample_thickness`
* - `data_temperature_range`
  - validity window of the source data
  - `temperature_range`
* - `data_pressure_range`
  - pressure validity of the source data
  - `pressure_range` (in METALS)
* - `data_pressure`
  - the pressure the source measured at
  - `pressure`
* - `gas_species`
  - H₂ / D₂ / T₂
  - `gas`
* - `source_reference`
  - citation
  - `reference`
* - `notes`
  - free text
  - `Notes`
```

---

## I. Collisions — one name, more than one meaning

This is the half that is a defect rather than a tidiness problem. An alias costs a
reader a moment; a collision silently produces the wrong number.

```{list-table}
:header-rows: 1
:widths: 18 40 42

* - current
  - splits into
  - why it must split
* - `thickness` ✅ **done (parameters)**
  - `metal_thickness` · `oxide_thickness` · `layer_thickness`
  - the metal in `calculate_simple_metal_flux`, the oxide in
    `molecular_diffusion_flux` and `calculate_oxide_resistance`, and
    **genuinely generic** in `fick_flux`, which is applied to both layers.
    All ten declarations renamed at the time — seven metal, two oxide, and
    `fick_flux` to `layer_thickness`; some of the metal ones have since been
    removed with Levels 4 and 5. The **dict key is deliberately left as `thickness`**:
    inside `metal_props['thickness']` the dict already says which layer it is, so
    it was never the ambiguous half, and renaming it would have reached 112
    notebook sites for no gain
* - `f_gb` ✅ **moot**
  - `oxide_gb_area_fraction`
  - was a volume fraction inside the metal and an area fraction of oxide defects,
    which differed by more than two orders of magnitude. The metal meaning went
    with Levels 4 and 5; the oxide one is `f_gb_defect`
* - `n_points` ✅ **done (parameters)**
  - `n_profile_points` · `n_points` *(config, kept)*
  - the sensitivity analysis's samples per axis against the wall discretisation,
    whose default differs per level. The thirteen function parameters are now
    `n_profile_points`; the config key stays `n_points`, because once the other
    meaning is gone there is nothing left for it to collide with, and the
    notebooks read it 200 times
* - `beta`
  - `metal_permeance` · `oxide_gb_diffusivity_ratio`
  - a permeance carrying units in `calculations.surface_kinetics`, a dimensionless
    ratio in `calculations.permeability`
* - `alpha`
  - `oxide_permeance` · `crack_thickness_ratio`
  - the oxide permeance in `calculations.surface_kinetics` and
    `calculations.permeability`, a local name for the crack-thinning factor in
    `calculations.parallel_oxide_defect_paths`. It also named the metal
    grain-boundary diffusivity ratio until Levels 4 and 5 were removed
* - `T_ref`
  - four scoped reference temperatures
  - one name in four dicts. The flattened sensitivity layer already splits it
    correctly; the nested configuration relies on scope
* - `include_gb_*` ✅ **done, then moot**
  - an enhancement switch · a trapping switch
  - **near-identical names, opposite physics.** Enhancement speeds diffusion up
    through a fast path; trapping slowed it down by holding hydrogen still.
    Renamed; later, trapping was removed from the model altogether, and the metal
    grain-boundary fast path went with Levels 4 and 5, so neither switch remains
* - pressure ranges
  - `sweep_pressure_range` · `data_pressure_range`
  - `P_range` is the span the sensitivity analysis sweeps; `pressure_range` is the
    window the source data are valid over. Unrelated, nearly homonymous
```

## Totals

**117 distinct names in use → 86 under the proposal**, as counted on 2026-10-06.
Thirty-one eliminated as aliases, eight split because they carry more than one
meaning. The removal of trapping has since deleted the trap, lattice-density and
trapping-switch names outright, and the removal of Levels 4 and 5 the metal
microstructure names, so both counts are now smaller.

---

## What a rename would cost

Measured rather than estimated, against the codebase as of 2026-10-06.

### Where the work is

`thickness` is the most-feared case and the most tractable. Classifying every
occurrence by its syntactic role shows that nearly all of it self-identifies:

```{list-table}
:header-rows: 1
:widths: 46 14 40

* - role
  - count
  - attributable by
* - `metal_props['thickness']`
  - 25
  - the dict — metal
* - `oxide_props['thickness']`
  - 19
  - the dict — oxide
* - dict-literal key
  - 19
  - which dict is being built
* - bare name use
  - 25
  - the enclosing function's parameter
* - parameter declaration
  - 10
  - the function
* - keyword argument
  - 12
  - the callee
* - `crack_oxide_props['thickness']`
  - 4
  - the dict — oxide, a thinned copy
```

Forty-eight sites resolve from the dict they are indexed on, and the ten
declarations split cleanly into seven metal and two oxide. **The residue needing
human judgement is one function**: `fick_flux` takes a `thickness` that is
layer-agnostic by design, and should become `layer_thickness` rather than either
canonical name.

### Which layer is expensive

The notebooks invert the intuition. Configuration names are everywhere; solver
argument names are not.

```{list-table}
:header-rows: 1
:widths: 30 24 46

* - name
  - layer
  - notebooks containing it
* - `D_ref`
  - configuration
  - 25 of 25
* - `P_upstream`
  - configuration
  - 24 of 25
* - `thickness`
  - solver
  - 10 of 25
* - `D_lattice`
  - solver
  - 9 of 25
* - `L_m`
  - solver
  - 9 of 25
```

So renaming function arguments is comparatively cheap, and renaming configuration
keys touches every notebook in the repository.

### One rename path fails silently

```{danger}
A model wrapper absorbs an unrecognised parameter name without complaint.
`level3_model_wrapper` copies the defaults and applies `.update(params_dict)`, so
a key that no longer exists is stored and then never read. Verified: passing a
stale name alongside no other change returns a flux bit-identical to the baseline,
with no error and no warning.

`check_against_config` closes this for the regime presets only. It checks that
every key a preset pins exists in the matching `DEFAULT_PARAMS`, and reports one
that does not as "silently ignored, not applied". Verified by adding a stale key
to a Level 3 preset in memory: the check names it. A stale key passed straight to
a wrapper, outside any preset, is still absorbed without a word.

The exposure the guard covers: 25 distinct parameter names pinned across the three
L3L6 regimes and 17 across the three Level 3 regimes. A preset that silently
stopped pinning its parameter would not fail a test — it would quietly degrade a
targeted regime scan into an untargeted one, which is the whole basis of the
regime-stratified workflow.

Defaults with no sweep range are checked only for being finite scalars:
`P_downstream`, `T_ref_metal`, `T_ref_oxide`, and under L3L6 also `T_ref_surface`
and `T_ref_surface_metal`.
```

### Suggested order

1. **A preset-key guard in `check_against_config`** — done: every regime preset
   key must exist in the corresponding defaults. It passes on the configuration as
   shipped and turns a stale or misspelt preset key into a loud failure.
2. **Fix the collisions in section I.** Small, self-contained, and the only part
   that can silently produce a wrong number. It does not require touching the
   hundreds of alias sites.
3. **The alias rename in sections A–H, if at all.** Cheapest at the solver layer,
   most expensive at the configuration layer, and of no scientific consequence —
   this is readability, weighed against churn in 25 notebooks.
