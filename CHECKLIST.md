# Project checklist

Outstanding work, checked off in the commit that does it. Each item is meant to be one
commit: fix, test, commit, next.

Items are listed with enough context to act on without re-deriving the finding.

Levels 4 and 5 (grain-boundary fast paths in the metal, alone and under a defective oxide)
were removed on 2026-12-26; the last release with them is v1.4.0. The highest level is now
Level 3, a defective oxide on a perfect metal, with or without Level 6. Closed items keep the
names they had when they were done: there, L5 and L5L6 (`level5_model_wrapper`,
`REGIME_PRESETS_L5`, `series_rate_control_L5`, `sensitivity_regime_L5*.ipynb`, ...) are what
is now L3 and L3L6, at a time when the metal still carried a grain-boundary enhancement.

---

## Operating-point authority

`CONDITIONS` should define the scenario the simulation is built on — state and geometry —
and `METALS`/`OXIDES` should describe only what the material *is*. That rule is currently
enforced nowhere: nothing in `calculations/` reads `CONDITIONS`, so the operating point is
restated in four places with four different answers, and the material dict silently
overrides the geometry.

- [x] **Fix 0 — a way to regenerate the gate's reference values.** `--emit` mode on
      `container/model_smoke_test.py` that prints a ready-to-paste `REFERENCE[<study>]`
      block. Needed because two fixes below invalidate 13 pinned values per study and
      there is no generator — `container/revalidate_reference.py` is a cross-interpreter
      diff script, not this.
- [x] **Fix 1 — unify `VALIDATION` with `CONDITIONS`.** `1e5` appears eight times across
      `P_ref`/`P_fixed*`, `P_down = 0` three times. Unify the *operating point*
      unconditionally; keep the deliberately wider *sweep grids* (`L2b.delta_ox_sweep`
      spans 1e-4→1e-12 m to show the thin-film limit) with a comment saying why.
- [x] **Fix 2 — the gate takes its operating point from `CONDITIONS`.** ⚠ re-baseline.
      `container/model_smoke_test.py` hardcodes `P_DOWN = 1.0e2` where `CONDITIONS` says
      **0**, plus `L_METAL`. `P_down = 0` is safe for the solver but shifts `J_ss` by
      3.3 %, so the references must be re-measured in the same commit.
- [x] **Fix 3 — `CONDITIONS` owns the oxide geometry.** ⚠ re-baseline, the main one.
      `CONDITIONS['L_oxide'] = 1e-6` is dead code; `OXIDES[...]['thickness'] = 4.8e-8`
      wins in both readers, so every model call runs a geometry 20× thinner than the
      config states. Switching to 1e-6 moves L5 by 0.4 % but **drops L5L6 flux 3× and
      flips its regime from metal-limited to oxide-limited**, so the gate references, the
      generated doc numbers and the "the oxide barely matters" prose all change with it.
- [x] **Fix 3b — re-section the study file.** Five labelled sections in dependency
      order: identity, what is being studied (CONDITIONS, OXIDE_DEFECTS, MODEL_OPTIONS,
      ranges, presets, VALIDATION grids), what the materials are, derived, presentation.
      Gathers the five model switches — `enable_gb_as_trap`, `use_sieverts_pinhole`,
      `enable_gb_enhancement`, `enable_trapping`, `D_eff_method` — which are scattered
      across three dicts and are not data. A pure move: verified by diffing the module
      namespace before and after, which must be identical.
      (Of these five, only `use_sieverts_pinhole` remains: trapping was removed — see
      "Trapping double-counted in the steady-state flux" — and the grain-boundary switch
      went with Levels 4 and 5.)
- [x] **Fix 4 — `CONDITIONS` owns the swept operating ranges.** The range of conditions
      being studied *is* an operating condition, but it is stated twice and the two
      disagree — and each set has a nonsense bound: `P_range` reaches 1e12 Pa (10 million
      bar) and the SA's `oxide_thickness` floor is 1e-10 m (0.1 Å, sub-atomic).
      `CONDITIONS` takes defensible bounds — T `(573, 1273)`, P `(1e-7, 1e7)`, L_metal
      `(1e-4, 5e-3)`, L_oxide `(1e-9, 1e-5)` — and the four operating entries in
      `SUGGESTED_RANGES_*` reference them. Material-parameter ranges stay put. The
      divergence check narrows to its real job: reporting *preset* overrides that leave
      the window, which are deliberate and should be visible.
- [x] **Fix 5 — name the provenance keys as provenance.** `METALS[...]['metal_thickness']`
      is a *list* of the source experiment's specimen thicknesses sitting where a reader
      looks for wall thickness.
- [x] **Fix 7 — dissolve `VALIDATION`.** It was a fourth statement of the operating
      point wearing level prefixes. Gone: the entries that were conditions moved into
      `CONDITIONS`, the sweep grids are built in the notebooks from a `CONDITIONS` range,
      eight point-count names collapsed to `n_points`, and eight dead or discarded keys
      were deleted. `REQUIRED_EXPORTS` no longer asks a study for it.
- [x] **Fix 6 — one shared `CONDITIONS`. REJECTED, 2026-09-25.** Each study is an
      independent experiment; Guo 2025 has nothing to do with Fuerst or Incoloy 802.
      The four identical blocks are therefore not duplication to be removed — they are
      four scenarios that happen to agree today, and nothing should force them to keep
      agreeing. No shared definition, and deliberately no test asserting they match.

## Two-sided wall (added 2026-11-28)

- [ ] **Other gases are not modelled.** Each side is its H2 partial pressure only. Site
      blocking by CO, O2 etc. should come from the Cantera microkinetic model
      (`Hydrogen-Surface-kinetics`) as an effective `k_diss`, once it covers a surface the
      continuum model uses (Cr2O3, or the alloy at pinholes). A Langmuir placeholder was
      tried and removed on 2026-11-29.
- [ ] **Downstream recombination matters in Model 2 for 316L.** With finite recombination, the
      bare 316L back face is the largest resistance in the Guo wall (`surface_dn` 0.56; flux
      1.6x below L3L6, was 15x before the December 2026 data changes). A 0.1 um downstream
      Cr2O3 raises the flux 1.24x because the oxide surface releases faster than bare 316L.
      Both surface data sets need checking before this is reported.
- [ ] **Pinhole size and spacing.** Where `spread_ratio` is far from 1 (both oxides with
      pinholes: 101 for Hastelloy N and 10 for Incoloy 802 in Model 2, 78-495 in Model 1), the
      flux depends on defect geometry the model does not have. A spreading-resistance model
      (pinhole radius r_p) is the next step if those walls matter.
- [x] **Columns and mixed are limits, not bounds (2026-12-26).** The docs claimed
      J_columns <= J_true <= J_mixed. Rayleigh monotonicity only holds for linear networks; in
      Model 2, 33 of 16,000 random walls have J_mixed < J_columns (worst 4%, balance residuals
      below 1e-10), as do 78 of 289 cells of the 316L Model 2 pinhole map (down to 0.990).
      Docs, docstrings and notebooks now say "limits"; `test_two_sided.py` keeps the
      worst wall as a regression case and checks the order only for Model 1 (no counterexample
      in 16,000; not proven).
- [ ] **`solve_mixed` loses precision.** It roots on s_up and reads the flux back as
      `J_up(s_up)` (or `b*(s1 - s2)` when a face is pinned), so the flux error is the root error
      times dJ/ds. Solve on J instead, as `solve_stack` does: invert each face's paths and
      bracket the inner root between the per-path `s_of_J` values.
- [ ] **`solve_columns` divides by zero at P_up = P_dn = 0 (Model 2).** `_r_surface` divides
      by a + c*t, which is 0 there. `solve_mixed` returns 0 through its equal-pressure branch.
      Return J = 0 with undefined X (or skip the resistances) when both pressures are 0.
- [ ] **A Model 1 two-sided SA would sample inert parameters.** `SUGGESTED_RANGES_TWO_SIDED`
      includes the Sieverts `K_ox_ref`/`H_sol_ox` and every surface-kinetics input, which
      Model 1 ignores, while the Henry `K_ox_henry_ref` is not sampled. Give Model 1 its own
      ranges (or drop these with `presets_without`) before running one.
- [x] **One K_ox for two oxides.** Split (branch `split-oxide-solubility`): Model 1 reads
      `K_ox_henry_ref`/`H_sol_ox_henry`, Model 2 reads `K_ox_ref`/`H_sol_ox`, on both faces.
- [x] **Check the Henry calibration pressure.** Nemanič et al. 2023 derived the oxide
      permeability from the ~1 bar flux (Eq. 1, Table 3), so `P_cal_henry` = 1e5 Pa is right.
- [x] **`D_ox_ref` was from the wrong sample.** 7.8e-19 m²/s was Sample 3 in Nemanič 2023
      Table 3, while Phi, K, D_ox_0 and the 48 nm thickness are Sample 4. Now 9.6e-19 (Sample 4),
      so D_ox_ref * K_ox_ref = Phi_ox_ref = 3.4e-19. SA range and presets rescaled with it.
- [x] **Oxide Q_p.** 234 kJ/mol was Stöver 1986's highest apparent value (range 100-234,
      read as the "almost undamaged" limit). It overshoots Tanaka 2011 (1273 K) 500x and gives a
      PRF of ~3 where He 2014 measured 58 (316L, 873 K). Now 160 kJ/mol, a two-point fit through
      Nemanič 2023 (673 K) and Tanaka 2011 (1273 K): `H_sol_ox` = 89566 J/mol.
- [x] **Oxide surface T_ref (2026-11-29).** `k_diss_ref` = 9.487e-8 is Grant 1988 Eq. 16 at 965 K,
      but was labelled T_ref = 1623 K, so k_diss at 873 K was 19× too slow (2.4e-9, not 4.4e-8).
      T_ref is now 965 K; `K_eq_ref` rescaled to 3.64e-5 so K_eq(T) is unchanged. The default
      L5L6 flux moves 0.15% (the surface step is not limiting there). Grant DOI corrected to
      10.1016/0022-3115(88)90319-4.
- [x] **Oxide surface kinetics from Cr-oxide measurements (2026-11-29).** Grant 1988 Eq. 16 (316
      oxidised in air) is, by Grant's own thesis, molecular flow through a 0.4 um oxide, so it
      double-counted the oxide in Model 2 and is 1e2-1e4x faster than measured Cr-oxide surfaces.
      Now Serra & Perujo 1997 Eq. 4 (25-30 nm Cr2O3 on MANET, D2, 574-746 K) for 316L and
      Hastelloy N, and Esteban et al. 2002 Eq. 4 (oxidised Incoloy 800, D2, 680-780 K) for
      Incoloy 802, whose metal surface is now Esteban Eq. 6 (bare Incoloy 800; 11-130x slower than
      Grant Eq. 14 over 673-1073 K). Effect at the defaults (873 K, 1 bar): Guo L5L6 flux -2%;
      Incoloy L5L6 1.08e-7 -> 5.7e-8, oxide-limited -> metal (pinholes), surface share 0 -> 0.29.
      Still open: all are D2 data; K_eq/H_eq remain placeholders; Hastelloy N's metal surface is
      still Grant Eq. 14 (316). Measured E_diss are 40-58 kJ/mol, below DFT's 133 (Luo 2022).
      SA ranges (widened earlier the same day) cover all of these: `k_diss_ref` [1e-14, 9.5e-6]
      at 965 K, `E_diss` [40, 150] kJ/mol.
- [ ] **Good thick scales beat the oxide Φ by ~1000×.** Schaefer 1984 measured impeding factors
      of 500-2500 for 2-4 µm in-situ Cr₂O₃ on 1 cm Incoloy 802 (923-1173 K), rising with T.
      The current Φ_ox (Nemanič + Tanaka 2011) predicts 2-10 there, falling with T. Thin or
      early scales (Nemanič 48 nm, Kurokawa ~100 nm, Tanaka 2011) agree with the Φ fit;
      dense scales grown at high T do not. Buchkremer reads those as surface-controlled. So
      the oxide "quality" sets the answer to ~3 decades. This matters for the Incoloy study
      and for what MHI's real scales look like.
      SA range for `D_ox_ref` widened 2026-11-29 to [9.6e-23, 9.6e-17] (1e-4..1e2 x default).
- [ ] **Oxide data window.** `temperature_range` stays [473, 773] (the Nemanič/Stöver window), so
      873 K still warns, although the Q_p fit spans 673-1273 K. Decide whether to widen it.
- [ ] **Derive the Henry constants instead of storing them.** Each study stores
      `K_ox_henry_ref` (1.12e-3 at 673 K) as a literal, although it is `K_ox_ref / sqrt(P_cal)`
      by definition. Compute it in `model_config.py` from `K_ox_ref` and `P_cal_henry` so the
      two cannot drift apart when either changes.
- [x] **Incoloy 802 `E_diss` sits on its range floor.** The Esteban 2002 default, 40.1 kJ/mol,
      is 0.1 kJ/mol above the SA floor of 40 kJ/mol. The report recommends 40-150. Decide
      (owner's call) whether to lower the floor so the default is not at the edge.
      **Moot (2026-12-26):** the Incoloy 802 study was archived at tag `studies-2026-final`.
- [ ] **Isotope basis of the surface constants.** Serra & Perujo 1997 and Esteban 2002 measured
      D2. The model uses their sigma*k1 for H2 unchanged. Confirm that sigma*k1 is per D2, and
      whether a D2 -> H2 correction (e.g. sqrt(2) for a rate going as 1/sqrt(m)) is intended.

## Known defects, not yet scheduled

- [ ] **The regime presets were tuned for a model that no longer exists.** Since the oxide
      solubility split (December 2026) untargeted LHS over the default ranges mixes the regimes
      (N=300, seed 7, temperature sampled: 316L L3 defect 58%, oxide 22%, metal 20%; L3L6
      surface 48%, metal 27%, oxide 25%; Hastelloy N and Incoloy 802 alike, before they were
      archived at tag `studies-2026-final`), and preset yields have fallen. 2026-12-26, with
      Levels 4-5 removed: the pages that said the default ranges give one regime are revised,
      and the presets were re-measured on L3/L3L6 (comment above `REGIME_PRESETS` in
      `Guo_etal_2025/study_config.py`). Every preset still lands in its regime, but the L3
      `oxide` preset is weak at 773 K: 27% of its draws are oxide-limited, because the slow
      oxide it imposes lets even 1e-7-1e-5 of defect area carry most of the flux. Narrowing
      `_SA_DEFECTS_OFF` to [1e-10, 1e-8] raised a 500-draw probe to 68% (773 K), 83% (1073 K),
      84% (1273 K); not applied, and its effect on the two-sided presets is not measured. The
      metal presets override nothing, so their yield is the untargeted metal share (12-34%).
- [ ] **Audit every number quoted in the docs.** `worked_values.py` protects only the canonical
      wrapper outputs. The December 2026 review found stale numbers in `OUTPUTS.md`,
      `permeability.md`, `level6-surface-kinetics.md`,
      `caveats.md` and `two-sided-wall.md` (fixed), and `latex/Model_Equations.tex`'s parameter
      section still describes one Incoloy configuration with Grant 1988 surface kinetics and
      E_D,ox = 1.24 eV (not fixed). Audit the rest, or generate the quoted numbers.

- [x] **Four SA defaults lie outside their own sweep ranges** — `D_ref`,
      `k_diss_metal_ref`, `E_diss_metal`, in the 316L study only. The sensitivity analysis
      therefore never evaluates the nominal case for those parameters. Either the default
      or the range is wrong; `check_against_config()` has reported this for some time.
      **Fixed: the ranges were wrong.** They were Incoloy 802's (the comment said so),
      copied into the 316L study and its `Application/` copy. `D_ref` and
      `k_diss_metal_ref` are now +/- 2 decades about the 316L defaults, as the other
      studies do for theirs, and `E_D` / `E_diss_metal` +/- 15 kJ/mol. The two preset
      overrides that hard-coded Incoloy numbers (`_SA_FAST_METAL` `D_ref`,
      `_SA_SLOW_SURFACE` `k_diss_metal_ref`) moved with them. `check_against_config()`
      is clean on all four studies.
- [x] **`REQUIRED_EXPORTS` was incomplete — five names, not one.** It omitted
      `get_surface_kinetics_from_config` (imported at module level by
      `surface_kinetics.py`), plus `R`, `F`, `apply_style` and
      `DEFAULT_SWEEP_TEMPERATURES`, all imported only by notebooks. A study missing any
      of them passed the contract and failed later anyway. The set is now derived rather
      than maintained: a test re-scans every import of `model_config` — across
      `calculations/`, `container/`, `docs/_tools/` and all 24 notebooks — and fails if
      the contract is short, or if it demands a name nobody imports.
- [x] **The notebook tests covered 8 of 24 files.** `test_operating_conditions.py`
      globbed `*/[A-Z]*.ipynb`, which matches only `Proposal` and `Surface_proposal`;
      `sensitivity_regime_*` and `regime_parallel_coords*` start lowercase and were never
      scanned. That is how the contract gap survived. Widened to `[A-Za-z]*`; the four
      previously-unscanned notebooks turned out clean.
- [ ] **`Proposal.ipynb` has an invalid escape sequence** (`\P`, almost certainly a
      `$\Phi$` label in a non-raw string). A `DeprecationWarning` today, a
      `SyntaxWarning` in a later Python.
- [ ] **Every study runs at 873 K because it was copied, not chosen — and for two of
      them that is outside their own metal's validated window, downward.** Guo (316L)
      operates 50 K above its metal's [468, 823] K ceiling; Fuerst (Hastelloy N) and
      Incoloy 802 operate **150 K below** their metals' [1023, 1223] K floor, and their
      `T_range` starts 450 K below it. Extrapolating an Arrhenius fit downward is the
      least forgiving direction. Now that each study is explicitly independent, each
      needs an operating point chosen for its own material — or an explicit note that
      the extrapolation is intended. **2026-12-26:** the Hastelloy N and Incoloy 802 studies
      were archived at tag `studies-2026-final`; what remains is 316L, 50 K above its
      metal's ceiling.
- [x] **The L6 activation-energy extraction was contaminated by borderline points.**
      Diagnosed and fixed: the Arrhenius fit accepted any point classified "pure
      surface" at a 90% threshold, but the remaining 10% belongs to a path whose
      activation energy is ~234 kJ/mol against the surface's ~58, biasing the fit upward
      by ~10 kJ/mol. Raising the threshold to 0.99 returns 59.2 against a configured
      57.95, and repairs the oxide fit too (217 -> 231 against 234). Ticks per
      Surface_proposal run: 8 -> 12. The threshold was always too loose; widening
      `T_range` merely produced enough borderline points to expose it. One panel still
      warns in each study (85.1 for 316L, and two for Incoloy 802, which runs 150 K
      below its metal's validated window) — a genuinely mixed regime, not a fit artefact.
- [x] **The L5 sensitivity panel now runs at 873 K, outside the oxide's validated
      window.** It used to use 673 K, chosen to sit inside [473, 773] K. Deliberate, per
      the decision to reference `T_operating` directly; recorded so the count of places
      that extrapolate stays honest.
      **Moot (2026-12-26):** the panel (oxide defects against metal microstructure) went
      with Level 5.
- [x] **The measurement-validity windows are named inconsistently.** The metal carried
      `temp_range` / `pressure_range`, the oxide `temperature_range`. Both mean the same
      thing — where the source data are valid — and only the oxide's was read, by
      `get_oxide_properties_at_T`, to warn on extrapolation. The metal's was read by
      nothing, so a metal extrapolation was silent.
      **Fixed:** the metal's window is now `temperature_range` in all four studies, and
      both readers call one shared `_warn_if_extrapolating`. The warning this exposed is
      not cosmetic — every study now warns at its *own* operating point, and two of them
      run 150 K **below** their metal's measured floor, the least forgiving direction for
      an Arrhenius extrapolation:

      | study | metal window | runs at |
      |---|---|---|
      | Guo_etal_2025 | [468, 823] K | 873 K — 50 K above |
      | Fuerst_et_al_2024 | [1023, 1223] K | 873 K — 150 K below |
      | incoloy802_cr2o3 | [1023, 1223] K | 873 K — 150 K below |

      Changes no number: the gate passes unchanged on all four studies and
      `worked_values --check` is clean. `pressure_range` is left alone — nothing reads it
      for either material, so renaming it would be churn without a consumer.
- [x] **The preset yields quoted in `study_config.py` are stale.** The comment above
      `REGIME_PRESETS_L5` claims `metal 97.0%, oxide 77.7%, defect 87.3%`; measured today
      they are 34%, 78%, 100% (150 draws, seed 42). Unchanged by the geometry fix —
      verified by probing before and after — so the comment simply predates other work.
      `size_draws_for_target()` measures yields at run time, so nothing depends on the
      comment being right, but it reads as authoritative.
      **Closed 2026-11-26:** the numbers are no longer in any `study_config.py`. Measured
      yields are printed by the SA notebooks (Phase 1); under log-uniform sampling they
      are e.g. 316L L5 oxide 54-67%, metal 38-65%, defect 76-95%.
- [ ] **Oxide properties are extrapolated ~500 K past their validated ceiling, silently.**
      The Cr₂O₃ data carry `temperature_range = [473, 773]` K; the SA sweeps to 1273 K.
      `get_oxide_properties_at_T` warns, but the Level 3 wrappers (`level3_model_wrapper`,
      `level3L6_model_wrapper`) — the ones the SA actually calls — compute the Arrhenius
      directly and never consult the range.

- [x] **Trapping double-counted in the steady-state flux.** The metal flux was
      $J = D_{eff}\,\Delta C_L/L$, pairing the Oriani trap-reduced diffusivity with the
      *lattice* concentrations. Oriani's $D_{eff}$ belongs with the gradient of the
      *total* concentration, and $J = -D_{eff}\,\partial C_{tot}/\partial x =
      -D_L\,\partial C_L/\partial x$; at steady state traps exchange no net hydrogen, so
      the flux does not depend on trap density, binding energy or occupancy. Trapping
      sets the time lag and the inventory, which this model does not predict.
      **Done:** trapping removed rather than switched off (`6c637f1`). Level 4 is
      grain-boundary enhancement only, through `defective_metal.metal_diffusivity()`,
      and every Level 4/5 solver is its Level 1–3 counterpart run with that one
      diffusivity. Gone: trap lists, `lattice_density`, `enable_trapping`,
      `enable_gb_as_trap`, `D_eff_method`, the `mode` argument, the
      `traps_defect_limited`/`lattice_limited` regime tier, and nine SA inputs
      (L5 28 -> 19, L5L6 36 -> 27). `tests/test_metal_diffusivity.py` pins the
      Level 4/5 -> Level 1-3 reductions and guards against trapping code returning.
      Numbers moved at the 316L default point: L5 flux 3.183e-6 -> 4.305e-6,
      PRF 1.0039 -> 1.0053, `frac_oxide` 7.8e-3 -> 1.05e-2, `D_modification`
      0.738 -> 1.000011; L5L6 flux 9.089e-7 -> 9.860e-7, `frac_oxide` 0.696 -> 0.750;
      regimes unchanged (L5 metal, L5L6 oxide). The gate was re-baselined and the pinned
      SA rankings, which named trap inputs, dropped until the next scan. The argument is
      written up in `STEADY_STATE.md`, which replaces `TRAPPING_VALIDATION.md`.
      **2026-12-26:** Levels 4 and 5 were then removed altogether, with the module and the
      test named above; the metal is a perfect lattice at every level.

## Sensitivity-analysis design (PI review, 2026-11-25)

- [x] **Scale parameters were sampled uniformly in linear space over ranges of up to
      fourteen decades.** `f_pinhole` in [1e-5, 0.1] put 99.9% of draws above 1e-4,
      `P_upstream` in [1e-7, 1e7] Pa put 99.99999% above 1 Pa, and so on for every
      pre-exponential, thickness and area fraction. The indices described the top
      decade of each range only.
      **Fixed:** `lhs_sample` lays the hypercube out in log10 for every positive scale
      quantity and maps it back; energies, heats and temperature, which already sit in
      an exponent, stay linear (`LINEAR_SAMPLED_PARAMS`). New inputs default to log, and
      a log range reaching zero is refused. The analysis side needs no change: PAWN
      slices on quantiles and delta on ranks, so both are invariant to the transform.

- [x] **The regime fractions compared resistances in different units.** The SA strata
      are `argmax` of the resistance fractions, so the fractions decide which cluster a
      sample lands in. Two of them were wrong:
      - **L5L6 surface.** `R_surface = 1/(k_diss P (1-theta)^2)` is in m2 s/mol; `1/alpha`
        and `1/beta` are in m2 s Pa^0.5/mol. Near equilibrium the surface was
        under-weighted by sqrt(P)/2 (158x at 1 bar) and over-weighted ~6000x at 1e-7 Pa.
        The docs' own example, a surface that cuts the 316L flux 9.2x, read as 2.78%
        surface.
      - **L5 oxide/metal.** The split was the linear pressure drop across the oxide,
        while the metal runs on sqrt(P), which leaned labels towards `oxide` (review
        item 6): at P_int = 0.4 P_up it said 60% oxide where speeding up the metal
        raises the flux more.

      **Fixed:** every fraction is now a degree of rate control,
      X_i = d ln J / d ln k_i, computed from differential resistances in one unit
      (`surface_resistance`, `series_rate_control_L5`). The fractions sum to 1 and
      `tests/test_rate_control.py` checks each one against a finite-difference X_i. The
      L5 split now matches Figure 7, which already used the differential metal
      resistance. The 316L default point keeps its labels (L5 metal, L5L6 oxide); the
      docs example is now 46% surface / 54% metal. The gate is unchanged.

- [x] **The Level 2b interface solve failed at the edges the SA samples.** Two bugs,
      both reported as at most `converged=False` and usually not at all:
      - brentq's `xtol=1e-12` is absolute, in Pa. Below ~1e-3 Pa upstream the interface
        pressure is smaller than that, so brentq stopped at the bracket edge and returned
        `converged=True` with up to ~95% flux imbalance.
      - When the root lay outside the bracket (within 1e-10 of a limit) the fallback
        always took `P_min`, the oxide-dominated limit. On a metal-dominated wall (1 nm
        oxide, 1e7 Pa) that returned 3e3 mol/m2/s for a wall that passes 3e-8.

      **Fixed:** `xtol` scales with the bracket, and the fallback uses the exact root of
      the quadratic in sqrt(P_int), taking the flux from the well-conditioned metal side.
      In a 6000-draw log-uniform L5 scan, 15 rows had been wrong by up to 11.8 decades
      and had changed regime. `tests/test_interface_solver.py`; the gate is unchanged.

- [x] **SA failures were masked (review item 5).** Both wrappers caught every exception,
      printed a traceback and returned `flux = 1e-20`, i.e. -20 on the log10 scale the
      indices use; the row was then dropped from the clusters without a count. In L5L6 a
      NaN path flux made `J_total` NaN and every flux weight 0, and `argmax(0, 0, 0)`
      labelled the row `surface`.
      **Fixed:** a failure returns NaN outputs, `regime='undefined'` and an `error`
      message, and warns. A non-finite total flux is a failure. `run_global_lhs_scan`
      records the `error` column and always prints a failure count with the commonest
      messages. On the current presets and log-uniform ranges no draw fails.
      `tests/test_sa_failures.py`.

- [x] **The GB enhancement ignored the sampled `E_D` (review item 7).**
      `gb_enhancement_factor` read `METALS[...]['E_D']`, so on every SA draw the lattice
      diffusivity used the sampled `E_D` and the grain-boundary term used the config's.
      **Fixed:** `Q_bulk` is an optional override, passed through `metal_diffusivity` in
      `microstructure_params`, and both wrappers pass the sampled `E_D`. No pinned
      number moves. With LAGB boundaries the enhancement is clamped to ~1x, so in the
      shipped studies this changes almost nothing; that is a separate microstructure
      question (the 316L and Incoloy values are copied from Hastelloy N).
      **Moot (2026-12-26):** the enhancement was removed with Levels 4 and 5.

- [x] **The SA design overstated what its indices resolve (review item 11).**
      - The delta noise floor was ~0.09 at 1500-row clusters, so many rankings sat inside
        it. delta's floor barely shrinks with n (KDE bias); PAWN's falls as ~1/sqrt(n)
        but had no floor computed at all.
      - The L5 notebook used 3 dummies and L5L6 used 20. The floor is a max over dummies,
        so the two floors were not comparable.
      - The clusters are selected on the output, so every index is regional (conditional
        on preset and regime, with inputs made dependent by the selection). Nothing said so.

      **Done:** a PAWN floor (`floor_pawn`, `pawn_over_floor`) alongside delta's; 20
      dummies everywhere; `TARGET_CLUSTER_SIZE` 1500 -> 5000, which halves the PAWN
      floor. The notebooks and docs state the regional reading, and a new Phase 4 repeats
      the indices on each preset's full scan (`routeB_presetwide.csv`) to show what the
      selection contributes. Scans carry a `SCAN_VERSION` in their stamp, and the
      notebook cache refuses older ones.

- [x] **delta for `theta` came out at 60-3000 (PR #2 review).** delta is bounded in
      [0, 1]. `theta` was analysed linearly, but it spans about 15 decades below 0.1 in the
      surface cluster and 1e-12 to 0.99 in the metal cluster, so its KDE is a spike narrower
      than the 100-point grid delta integrates on. Only theta in the surface and metal
      clusters was affected, but those numbers were reported as rankings.
      **Fixed:** theta is analysed as log10(theta/(1-theta)) (`LOGIT_METRICS_DEFAULT`),
      which brings every delta into range and the surface/theta floor from ~0.4 to ~0.07.
      Any entry whose delta still exceeds 1 is set to NaN with a warning.

- [x] **The SA ran serially, for hours per notebook.** Every model evaluation and every
      (regime, metric) PAWN/delta call ran one at a time, and delta dominates, at about
      30 s per (regime, metric) at 1500 rows.
      **Done:** both stages run in a spawn-based process pool (`n_jobs`, default every
      CPU or `$PERMEATION_N_JOBS`). Workers are pinned to the parent's study. Each SALib
      call seeds itself, so results are identical to serial
      (`tests/test_sa_parallel.py`, marked slow).

## Test coverage

- [x] **Physics test suite.** The model wrappers are pinned only by the 13 values in the
      container gate. `level3_model_wrapper` / `level3L6_model_wrapper` are what the whole
      sensitivity analysis calls and nothing else covers them.
      **Done:** `tests/test_wrapper_physics.py`, 20 tests stating invariants rather than
      values — flux positive and finite; monotonic in pressure, both thicknesses and
      temperature; `frac_*` partitioning to 1; `regime` equal to the argmax of those
      fractions; `PRF >= 1`; sealing the defects never raising the flux; and Sieverts'
      half-power in pressure. Most apply to both wrappers, so they hold for any study.
      It was later joined by `tests/test_metal_diffusivity.py`, which was deleted with
      Levels 4 and 5 on 2026-12-26.

      Deliberately absent: any assertion that L3L6 collapses onto L3 as the surface
      becomes fast. They are different models, not refinements — Henry vs Sieverts in
      the oxide — so they do not converge, and asserting it would pin a bug in place.

      Two findings from building it, both from mutation-checking rather than from the
      tests passing. The Sieverts test originally *skipped* itself unless the nominal
      point was metal-limited, and every mutation that broke the square root also moved
      the regime — so the guard skipped the test instead of failing it. It now forces a
      bare-metal wall (`oxide_thickness=1e-9`, defects sealed) and asserts the log-log
      slope is 0.5, which does catch a dropped root in `permeation_calc.py`. And only
      one of the three `np.sqrt` sites is on the L5 path at all; the two in
      `interface_solver.py` can be broken without any wrapper test noticing.
- [ ] **`level3L6_model_wrapper` returns `nan` at zero driving force.** With
      `P_upstream == P_downstream == 0` (the default downstream pressure) Level 3 correctly
      gives 0.0 and Level 3L6 gives `nan` — the surface solve cannot bracket a root when
      there is nothing to drive it. Found
      while writing the physics suite, where it is recorded as a strict `xfail`, so
      fixing it will announce itself by turning that test into an unexpected pass.
- [x] **No test executes a notebook end to end.** The figure and study-resolution suites
      check notebook *source*; a run is verified only by hand.
      **Done:** `tests/test_notebook_execution.py` runs `Guo_etal_2025/Proposal.ipynb`
      through `nbconvert` in its own folder, asserts no cell produced an `error` output,
      and asserts all six figures were written *by that run* rather than left over from
      an earlier one. ~60 s, marked `slow`, deselectable with `-m "not slow"` but on by
      default. The executed copy goes to `tmp_path`, so running the tests never rewrites
      the committed notebook.

      One notebook, not 24, and deliberately: the `sensitivity_regime_*` notebooks run
      full sampling scans, and the `regime_parallel_coords*` ones only read scan CSVs
      that are gitignored and cannot be regenerated without running the scans first —
      they would have to be skipped on a fresh clone.

      Mutation-checked in both directions: a cell that raises is caught by the error
      assertion, and a `save_figure` turned into a no-op — which leaves the notebook
      running perfectly cleanly — is caught by the figure count.
- [ ] **The notebooks declare kernel `"name": "python3"`, which is not necessarily the
      interpreter that has the package.** On this machine that kernelspec points at a
      different conda environment and the first cell dies on `import calculations`; the
      environment with the editable install is registered as `mace_env`. Nothing in the
      repository pins the association, so whether a notebook runs depends on what the
      reader happens to have registered under the name `python3`. The new execution test
      works around it by finding the kernelspec whose `argv[0]` matches `sys.executable`,
      which is a fix for the test and not for the notebooks.

## Repository hygiene

- [x] **The Guo SA notebooks' stored outputs predate the geometry re-baseline.** Merging
      `fix/eta-surf-not-default` brought re-executed copies of `sensitivity_regime_L5`,
      `sensitivity_regime_L5L6` and both `regime_parallel_coords*`, but that branch forked
      at `0c264dd`, before `acfe540` made `CONDITIONS` own the oxide geometry — so they
      were computed on the 48 nm layer, where L5L6 flux is 3x higher and the regime reads
      metal rather than oxide. Its outputs were therefore dropped and only its
      `sensitivity.py` change taken; the notebook *source* is identical either way.
      The committed outputs are now stale in both copies and a correct set needs a real
      re-execution, which is hours per notebook — the L5L6 773 K oxide preset alone draws
      >100k samples.
      **Done 2026-11-26** on branch `sensitivity-analysis`: `sensitivity_regime_L5` and
      `_L5L6` re-run in `Guo_etal_2025/`, `Fuerst_et_al_2024/` and `incoloy802_cr2o3/`
      (which also replaces the Fuerst and Incoloy copies that held another study's
      outputs), ~16-20 min each with the parallel SA. The `regime_parallel_coords*`
      notebooks ran cleanly and stay committed without outputs. `Application/`, a stale
      copy of the Guo study, was deleted on 2026-11-27.

- [x] **`docs/two-models` is unmerged**, 8 commits ahead of `main`, and edits two of the
      same documentation pages as the current branch — `docs/api/config.md` and
      `docs/how-to/switch-study.md`. Whichever merges second needs reconciling.
      **Merged.** It was more than docs: it brought `calculations/permeability.py`,
      `tests/test_permeability.py` (35 tests, 290 -> 325) and the four-tier permeability
      metric. Six conflicts, all from the branch predating this one:

      | file | resolution |
      |---|---|
      | `calculations/config/model_config.py` | ours — the branch only flipped the deleted `ACTIVE_STUDY` literal |
      | `docs/getting-started.md` | hand-merged; `--theirs` would have reverted the page to the switch era |
      | `docs/how-to/sensitivity-analysis.md` | kept our figure-folder paragraph, took their warning relocation |
      | `docs/how-to/switch-study.md`, `docs/theory/equilibrium-models.md` | theirs — warnings relocated to `caveats.md` |
      | `docs/_tools/worked_values.txt` | regenerated rather than hand-merged |

      What the merge actually fixes: `permeability` was a harmonic mean of two bulk
      constants, so L5 and L5L6 both reported `4.000079e-15` despite fluxes differing
      3.5x. They now read 1.008e-11 and 2.878e-12, each backed out of its own flux. The
      old number understated by **775x**.

      The two new pages arrived stale, written against the pre-restructuring config, and
      were corrected against the running code rather than merged as-is: `caveats.md` had
      a 48 nm wall, `frac_oxide = 3.8e-4` and `PRF ~ 1.0002` (now 1 um, 7.8e-3, 1.004),
      and `config-file.md` documented `calculations/config/studies/`, a `VALIDATION`
      block, `metal_thickness` and a fifteen-name export contract — all retired.

      Note `verify_docs.py` passed on that stale page: it checks that referenced config
      *names* resolve, so it never noticed `VALIDATION` being documented after deletion.
      A prose claim about a name that no longer exists is outside what it can see.
- [x] **`container/README.md:157`** still describes the deleted `ACTIVE_STUDY` switch and
      `calculations/config/studies/`. It is accurate about the shipped 1.1.0 image and
      wrong about the repository, so it needs a "since 1.1.0" note rather than a rewrite.
      **Done that way.** The changelog entry stays true to the image it documents and is
      marked superseded; a new "Since 1.1.0" section states what a reader comparing a
      1.1.0 result against a current checkout needs to know — chiefly that the numbers
      moved, because `CONDITIONS` now owns the wall (1 um oxide, not the 48 nm coupon)
      and `permeability` is apparent rather than a bulk harmonic mean.
      `test_container_readme_mentions_the_switch_only_as_history` keeps the name in
      changelog territory: it may be described as history, never as instruction.
