import os
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from SALib.sample import latin as latin_sampler
from SALib.analyze import pawn as pawn_analyzer
from SALib.analyze import delta as delta_analyzer


# Parameter definitions and study design live in calculations/model.py.
# Dependency direction is strictly sensitivity -> model -> config; nothing in
# model.py may import from here.
# Parameter defaults, ranges, presets and draw counts live in the SENSITIVITY
# ANALYSIS PARAMETERS section of calculations/config/model_config.py — one file to
# open when you want to change what the study explores. Only the names this module
# actually uses are imported; everything else there is imported directly from
# model_config by whoever needs it, rather than re-exported here as a shim.
from calculations.permeability import (
    apparent_permeability, permeance, transport_permeability,
    surface_efficiency, MODEL_2,
)
from calculations.config.model_config import (
    CONDITIONS,
    DEFAULT_PARAMS_LEVEL5, DEFAULT_PARAMS_LEVEL5L6,
    SUGGESTED_RANGES_LEVEL5, SUGGESTED_RANGES_LEVEL5L6,
    REGIME_PRESETS, REGIME_PRESETS_L5,
    DEFAULT_PARAMS_TWO_SIDED, SUGGESTED_RANGES_TWO_SIDED, REGIME_PRESETS_TWO_SIDED,
)


# =============================================================================
# ANALYSIS WIRING
# Which model outputs the scan records, which of them get analysed, and which are
# log-transformed. These mirror what the model wrappers below actually return, so
# they live with the wrappers rather than in the config file — change a wrapper's
# return dict and these change with it.
# =============================================================================

REGIME_LABELS    = ('surface', 'oxide', 'metal')   # L5L6, surface kinetics
REGIME_LABELS_L5 = ('oxide', 'metal', 'defect')    # L5, no surface kinetics

# --- L5L6 --------------------------------------------------------------------
# Scalar model outputs stored as columns in the scan DataFrame.
SCAN_OUTPUT_FIELDS = [
    'flux', 'permeability', 'theta',
    'frac_surface', 'frac_oxide', 'frac_metal',
    'PRF', 'D_eff', 'P_interface', 'flux_intact', 'flux_defect',
    'permeance', 'Phi_transport', 'eta_surf',
]
# String diagnostics stored alongside.
SCAN_LABEL_FIELDS = ['regime', 'system_rate_limiting', 'dominant_path']

# 'flux' is primary. 'permeability' is now the apparent permeability backed out of
# that same flux, so it tracks it rather than contradicting it — the old note here
# said it was "bulk-only by construction", which stopped being true when the
# harmonic mean of material constants was replaced.
#
# 'eta_surf' is deliberately NOT here, despite being the sharpest surface metric
# available: Φ_app = Φ_transport · η_surf exactly, and Φ_transport is
# pressure-independent, so η_surf carries the whole surface effect in one
# dimensionless number. It is left out because analysing a fourth metric costs
# ~33% more PAWN/delta work, and this cell already runs for hours on the largest
# cluster (the 773 K oxide preset draws >100k samples). That is too steep a
# standing price for something wanted occasionally.
#
# It is still written to every scan CSV by level5L6_model_wrapper, so the data is
# there whenever you want it — add it to this list, or analyse the column
# directly, when a run is specifically about surface kinetics. 'theta' is the raw
# coverage behind it and stays. The regime-defining frac_* remain excluded —
# degenerate within their own cluster.
REGIME_SA_METRICS = ['flux', 'permeability', 'theta']

# Metrics analysed on a log10 scale so the density estimators behind PAWN/delta
# aren't dominated by a few huge values (raw flux spans ~10 decades).
LOG_METRICS_DEFAULT = ('flux', 'permeability')
# theta is a coverage on (0, 1), but in the surface-limited cluster it spans
# ~15 decades below 0.1 and in the metal cluster runs from ~1e-12 up to 0.99.
# Analysed linearly, it piles up in a spike at 0 and δ came out at 60-3000,
# impossible for an index on [0, 1]. The logit resolves both ends.
LOGIT_METRICS_DEFAULT = ('theta',)

# --- L5 (no surface kinetics) ------------------------------------------------
SCAN_OUTPUT_FIELDS_L5 = [
    'flux', 'permeability', 'PRF',
    'frac_oxide', 'frac_metal', 'frac_defect',
    'D_eff', 'D_modification', 'P_interface',
    'flux_intact', 'flux_defect', 'flux_bare_metal',
    'permeance',
]
SCAN_LABEL_FIELDS_L5 = ['regime', 'regime_hierarchy', 'dominant_path']

# 'flux' is primary. 'PRF' (bare-metal flux / coated flux) is the coating-
# effectiveness metric and replaces L5L6's 'theta'.
#
# 'permeability' is the apparent permeability J·L_tot/Δ√P, derived from the solved
# flux, so it now responds to f_pinhole, f_crack and f_gb_defect. The previous note
# here warned that it ignored the defect paths and would look insensitive to the
# parameters defining the 'defect' regime; that was true of the old harmonic mean
# and is no longer true. It is still a tier-4 quantity — Model 1's Henry oxide and
# Sieverts metal have no common permeability — so read it only together with its
# operating point.
REGIME_SA_METRICS_L5 = ['flux', 'permeability', 'PRF']
LOG_METRICS_L5       = ('flux', 'permeability', 'PRF')   # PRF spans decades too

# --- Two-sided wall (calculations/two_sided.py) --------------------------------
# Regimes are the five series steps in wall order; the frac_* are their degrees of
# rate control and sum to 1. Defect bypass is reported separately per face
# (frac_defect_up / _dn): in the columns picture a bypassed face hands its share to
# the other steps rather than forming a regime of its own.
REGIME_LABELS_TWO_SIDED = ('surface_up', 'oxide_up', 'metal', 'oxide_dn', 'surface_dn')
SCAN_OUTPUT_FIELDS_TWO_SIDED = [
    'flux', 'flux_mixed', 'spread_ratio', 'permeability', 'permeance', 'PRF',
    'flux_bare_metal',
    'frac_surface_up', 'frac_oxide_up', 'frac_metal', 'frac_oxide_dn', 'frac_surface_dn',
    'frac_defect_up', 'frac_defect_dn', 'P_interface_up', 'P_interface_dn', 'D_eff',
]
SCAN_LABEL_FIELDS_TWO_SIDED = ['regime', 'dominant_column']
# spread_ratio = flux_mixed / flux: how far apart the no-sideways-diffusion (columns)
# and infinitely-fast (mixed) limits are, i.e. how much the defect geometry could
# matter. Not a bound: in Model 2 it can fall below 1.
REGIME_SA_METRICS_TWO_SIDED = ['flux', 'PRF', 'spread_ratio']
LOG_METRICS_TWO_SIDED       = ('flux', 'PRF', 'spread_ratio')


def presets_without(presets, *drop):
    """Copy of ``presets`` with the named parameters removed from every range dict.

    Used to take a parameter OUT of the sampled set so it can be pinned via
    run_global_lhs_scan(fixed_params=...) instead. The motivating case is
    ``temperature``: it enters D, K_s, D_ox and K_ox exponentially over 573-1273 K
    and so monopolises the variance of log10(flux) — a dummy-parameter test on the
    varying-T clusters put every other parameter at or below the noise floor
    (delta ~0.09), while temperature scored ~0.5. Pinning it lets the remaining
    parameters compete; in a T-banded probe ``H_sol_ox`` then reached 5x the floor in
    the oxide regime and ``f_crack`` surfaced in the defect regime.

    >>> presets_without(REGIME_PRESETS_L5, 'temperature')
    """
    return {r: {k: v for k, v in rng.items() if k not in drop}
            for r, rng in presets.items()}


def _preset_overrides(preset, base):
    """Which entries of ``preset`` actually differ from its base ranges."""
    return {k: list(v) for k, v in preset.items()
            if k in base and list(v) != list(base[k])}


#: The swept parameters that ARE operating conditions, and the CONDITIONS window each
#: one must be read against. Material-parameter ranges have no counterpart here — they
#: describe materials, not the scenario, and are not expected to sit in any window.
OPERATING_RANGE_OF = {
    'temperature':     'T_range',
    'P_upstream':      'P_range',
    'metal_thickness': 'L_metal_range',
    'oxide_thickness': 'L_oxide_range',
}


def preset_range_divergence(presets=None, conditions=None):
    """Preset overrides that sample outside the range of conditions being studied.

    Reported, never failed. A regime preset leaves the window deliberately — the
    'metal' preset of the L5L6 set sweeps metal_thickness down to 5e-5 m precisely so
    the metal stops limiting, which is how it targets its regime at all. What is not
    acceptable is for that to be invisible: CONDITIONS states the conditions under
    study, and a scan that ranges outside them is making a wider claim than the study
    does.

    Parameters
    ----------
    presets : dict of {name: {param: [lo, hi]}}, optional
        Defaults to both shipped preset sets, labelled by level.
    conditions : dict, optional
        Defaults to the active study's CONDITIONS.

    Returns
    -------
    list of str
        One line per override that leaves its window; empty when none do.
    """
    cond = CONDITIONS if conditions is None else conditions
    if presets is None:
        presets = {f"L5L6/{k}": v for k, v in REGIME_PRESETS.items()}
        presets.update({f"L5/{k}": v for k, v in REGIME_PRESETS_L5.items()})

    notes = []
    for label, ranges in presets.items():
        for param, cond_key in OPERATING_RANGE_OF.items():
            if param not in ranges or cond_key not in cond:
                continue
            lo, hi = ranges[param]
            c_lo, c_hi = cond[cond_key]
            if lo < c_lo or hi > c_hi:
                notes.append(
                    f"{label}: {param} [{lo:g}, {hi:g}] extends beyond "
                    f"CONDITIONS['{cond_key}'] ({c_lo:g}, {c_hi:g})")
    return notes


def check_against_config(raise_on_fail=True, verbose=True):
    """Validate the SENSITIVITY ANALYSIS PARAMETERS section of model_config.py.

    The defaults there are derived from METALS / OXIDES / MICROSTRUCTURE /
    OXIDE_DEFECTS / CONDITIONS, so value drift against the material data is
    impossible by construction. What this checks is everything derivation does NOT
    guarantee:

    1. every derived value is a finite scalar — catches a config entry that has
       become a list or a sweep range (the materials' sample_thickness entries are
       lists, which is one reason geometry reads from CONDITIONS)
    2. every swept parameter has a default
    3. every default lies strictly INSIDE its own sweep range. A default outside
       the range means the two disagree about what is plausible; a default sitting
       exactly ON a bound is only half-sampled, which is how K_eq_metal_ref once
       slipped through
    4. L5 and L5L6 still agree on every value they share — the inherited defaults
       and ranges, and the preset overrides both levels have in common

    Returns a list of problem strings (empty when clean).
    """
    problems = []

    # 1-2. derived values must be usable scalars
    for name, params in (('L5', DEFAULT_PARAMS_LEVEL5),
                         ('L5L6', DEFAULT_PARAMS_LEVEL5L6)):
        for k, v in params.items():
            if isinstance(v, (str, bool)):
                continue
            if isinstance(v, (list, tuple)):
                problems.append(f"{name}: {k} is a {type(v).__name__} ({v!r}) — expected "
                                f"a scalar; check its model_config source")
            elif not isinstance(v, (int, float)):
                problems.append(f"{name}: {k} has non-numeric type {type(v).__name__}")

    # 3. defaults must sit strictly inside their sweep range
    for name, params, ranges in (('L5', DEFAULT_PARAMS_LEVEL5, SUGGESTED_RANGES_LEVEL5),
                                 ('L5L6', DEFAULT_PARAMS_LEVEL5L6, SUGGESTED_RANGES_LEVEL5L6)):
        for k, (lo, hi) in ranges.items():
            if k not in params:
                problems.append(f"{name}: {k} is swept but has no default")
                continue
            v = params[k]
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                if not (lo <= v <= hi):
                    problems.append(f"{name}: default {k}={v:g} lies OUTSIDE its sweep "
                                    f"range [{lo:g}, {hi:g}]")
                elif v == lo or v == hi:
                    problems.append(f"{name}: default {k}={v:g} sits exactly ON a sweep "
                                    f"bound [{lo:g}, {hi:g}] — one side is never sampled")

    # 4a. the two levels must agree wherever their defaults/ranges overlap
    for label, a, b in (('DEFAULT_PARAMS', DEFAULT_PARAMS_LEVEL5, DEFAULT_PARAMS_LEVEL5L6),
                        ('SUGGESTED_RANGES', SUGGESTED_RANGES_LEVEL5, SUGGESTED_RANGES_LEVEL5L6)):
        for k in set(a) & set(b):
            va, vb = a[k], b[k]
            if isinstance(va, (list, tuple)) or isinstance(vb, (list, tuple)):
                va, vb = list(va), list(vb)
            if va != vb:
                problems.append(f"{label}: L5 and L5L6 disagree on {k} "
                                f"({va!r} vs {vb!r}) — they must share one value")

    # 4b. shared preset overrides must match. Compared by what each preset actually
    # changes relative to its own base, so this needs no access to the private
    # building blocks in model_config and stays correct if they are restructured.
    for reg in set(REGIME_PRESETS) & set(REGIME_PRESETS_L5):
        ov6 = _preset_overrides(REGIME_PRESETS[reg], SUGGESTED_RANGES_LEVEL5L6)
        ov5 = _preset_overrides(REGIME_PRESETS_L5[reg], SUGGESTED_RANGES_LEVEL5)
        for k in set(ov5) & set(ov6):
            if ov5[k] != ov6[k]:
                problems.append(f"'{reg}' preset: L5 and L5L6 disagree on {k} "
                                f"({ov5[k]!r} vs {ov6[k]!r}) — both compose the same blocks")

    # 4c. every preset must pin a parameter that EXISTS.
    #
    # This is the one inconsistency in this file that nothing else can catch. A model
    # wrapper builds its parameters as DEFAULT_PARAMS.copy() then .update(params_dict),
    # so a key that is misspelled, or left behind by a rename, is stored and then never
    # read. No error, no warning: the flux comes back bit-identical to the unpinned
    # case. Verified by passing a deliberately stale name through
    # level5_model_wrapper -- the result was unchanged to the last digit.
    #
    # The checks above do not reach it. 3 demands a default for every swept RANGE, and
    # 4b compares the two preset dicts against EACH OTHER, so a name that is wrong in
    # both, or wrong in a parameter no range sweeps, passes clean.
    #
    # What that costs is the whole point of a preset. A preset exists to pin a
    # parameter so a regime scan lands inside one regime; a preset that silently stops
    # pinning turns a targeted scan into an untargeted one, and every test still
    # passes. The L5L6 presets pin 36 distinct names and the L5 presets 28, which is
    # the surface this protects.
    for label, presets, params in (('L5L6', REGIME_PRESETS, DEFAULT_PARAMS_LEVEL5L6),
                                   ('L5', REGIME_PRESETS_L5, DEFAULT_PARAMS_LEVEL5)):
        for reg, block in presets.items():
            for k in sorted(set(block) - set(params)):
                problems.append(
                    f"{label} '{reg}' preset pins {k!r}, which is not a "
                    f"{label} parameter — it would be silently ignored, not applied")

    # 5. the two-sided wall: the same guarantees for its own defaults, ranges and
    # presets (its wrapper rejects unknown keys too, but at scan time, row by row).
    for k, v in DEFAULT_PARAMS_TWO_SIDED.items():
        if isinstance(v, (list, tuple)):
            problems.append(f"two-sided: {k} is a {type(v).__name__} ({v!r}) — expected a scalar")
    for k, (lo, hi) in SUGGESTED_RANGES_TWO_SIDED.items():
        if k not in DEFAULT_PARAMS_TWO_SIDED:
            problems.append(f"two-sided: {k} is swept but has no default")
            continue
        v = DEFAULT_PARAMS_TWO_SIDED[k]
        # a default of 0 (no downstream oxide) is a valid switch-off
        # that a log range cannot contain, so it is not a problem
        if isinstance(v, (int, float)) and not isinstance(v, bool) and v != 0:
            if not (lo <= v <= hi):
                problems.append(f"two-sided: default {k}={v:g} lies OUTSIDE its sweep "
                                f"range [{lo:g}, {hi:g}]")
    for k in set(SUGGESTED_RANGES_TWO_SIDED) & set(SUGGESTED_RANGES_LEVEL5L6):
        if list(SUGGESTED_RANGES_TWO_SIDED[k]) != list(SUGGESTED_RANGES_LEVEL5L6[k]):
            problems.append(f"two-sided and L5L6 disagree on the range of {k}")
    for reg, block in REGIME_PRESETS_TWO_SIDED.items():
        for k in sorted(set(block) - set(DEFAULT_PARAMS_TWO_SIDED)):
            problems.append(f"two-sided '{reg}' preset pins {k!r}, which is not a "
                            f"two-sided parameter")

    if verbose:
        if problems:
            print(f"check_against_config: {len(problems)} problem(s)")
            for p in problems:
                print(f"  - {p}")
        else:
            print("check_against_config: clean")

        # Not problems: a preset leaves the window on purpose. Printed so the wider
        # claim a targeted scan makes is visible rather than implicit.
        notes = preset_range_divergence()
        if notes:
            print(f"check_against_config: {len(notes)} preset(s) sample outside "
                  f"CONDITIONS — deliberate for regime targeting, listed so it is seen")
            for n in notes:
                print(f"  · {n}")
    if problems and raise_on_fail:
        raise ValueError("model_config.py sensitivity-parameter inconsistency:\n  "
                         + "\n  ".join(problems))
    return problems

def _failed_record(wrapper_name, exc, full_params, return_full_record,
                   numeric, labels):
    """The record a wrapper returns when the model raises: NaN, not a sentinel.

    Outputs are NaN so a failure can never be mistaken for a real, tiny flux
    (a sentinel such as 1e-20 would become -20 on the log10 scale the indices
    use), and
    ``regime`` is 'undefined' so the row joins no cluster. ``error`` carries the
    message; run_global_lhs_scan counts and reports these rather than letting
    them vanish from the clusters unannounced.
    """
    import warnings
    msg = f"{type(exc).__name__}: {exc}"
    warnings.warn(f"{wrapper_name} failed: {msg}", RuntimeWarning, stacklevel=3)
    record = {k: np.nan for k in numeric}
    record['temperature'] = full_params.get('temperature', np.nan)
    record['regime'] = 'undefined'
    record['error'] = msg
    if return_full_record:
        for k in labels:
            record[k] = 'error'
    return record


# =============================================================================
# MODEL WRAPPER — LEVEL 5
# =============================================================================

def series_rate_control_L5(P_up, P_int, P_down=0.0):
    r"""Oxide's degree of rate control on the Level 5 intact (oxide + metal) path.

    The Level 5 oxide is Henry's-law, linear in pressure, and the metal is
    Sieverts, linear in :math:`\sqrt{P}`:

    .. math::

        J = a\,(P_{up} - P_{int}) = b\,(\sqrt{P_{int}} - \sqrt{P_{down}}),
        \qquad a = D_{ox}K_{ox}/L_{ox},\; b = D_m K_s/L_m

    The fraction of the *pressure* dropped across the oxide,
    :math:`(P_{up}-P_{int})/P_{up}`, is not the oxide's share of the resistance.
    It compares a linear drop with a square-root one and so leans towards the
    oxide: at :math:`P_{int} = 0.4\,P_{up}` it would call the wall 60%
    oxide-limited, although raising the metal's permeance raises the flux more
    than raising the oxide's.

    The quantity that answers "which layer limits the flux" is the degree of rate
    control (Campbell), :math:`X_i = \partial\ln J/\partial\ln k_i`. Scaling both
    permeances by λ scales J by λ at fixed :math:`P_{int}`, so
    :math:`X_{ox} + X_m = 1` exactly, and

    .. math::

        X_{ox} = \frac{r_{ox}}{r_{ox} + r_m},\qquad
        r_{ox} = \frac{1}{a},\quad r_m = \frac{2\sqrt{P_{int}}}{b}

    where :math:`r_m` is the metal's differential resistance in pressure,
    :math:`dP_{int}/dJ` — the :math:`2L\sqrt{P}/(DK_s)` form, evaluated at the
    solved interface pressure, where it is exact rather than a small-ΔP
    approximation. Eliminating a and b with the flux balance:

    .. math::

        X_{ox} = \frac{P_{up} - P_{int}}
                      {(P_{up} - P_{int}) + 2\sqrt{P_{int}}(\sqrt{P_{int}}-\sqrt{P_{down}})}

    which needs only the solved pressures. With :math:`P_{down} = 0` this is
    :math:`(P_{up}-P_{int})/(P_{up}+P_{int})`, so the layers hand over at
    :math:`P_{int} = P_{up}/3`, not at :math:`P_{up}/2`.

    Returns NaN if the pressures are not finite; 0.5 if both drops are zero.
    """
    if not (np.isfinite(P_up) and np.isfinite(P_int) and np.isfinite(P_down)):
        return np.nan
    # clip guards a solver overshoot outside [P_down, P_up]
    p     = float(np.clip(P_int, max(P_down, 0.0), max(P_up, 0.0)))
    s     = np.sqrt(p)
    r_ox  = P_up - p
    r_m   = 2.0 * s * (s - np.sqrt(max(P_down, 0.0)))
    tot   = r_ox + r_m
    return float(r_ox / tot) if tot > 0 else 0.5


def level5_model_wrapper(params_dict, return_full_record=False):
    """
    Wrapper for LEVEL 5 complete hierarchical model (L3 + L4).

    Combines defective oxide (L3) and defective metal microstructure (L4).
    Uses reference-point Arrhenius: X(T) = X_ref * exp(-E/R * (1/T - 1/T_ref)).

    Parameters
    ----------
    params_dict : dict
        Any subset of parameters from DEFAULT_PARAMS_LEVEL5.
        Missing parameters are filled from defaults.
    return_full_record : bool
        When True, also attach the string diagnostics 'regime_hierarchy' and
        'dominant_path'. Used by the regime-stratified scan (run_global_lhs_scan).

    Returns
    -------
    dict
        - 'flux': Total permeation flux [mol/m²/s]
        - 'permeability': Apparent permeability J·L_tot/Δ√P [mol/m/s/Pa^0.5]
          (tier 4 — only meaningful with its (T, P_up, P_down))
        - 'PRF': Permeation Reduction Factor [-]
        - 'D_eff', 'D_modification', 'P_interface'
        - 'flux_intact', 'flux_defect', 'flux_bare_metal'
        - 'frac_oxide', 'frac_metal', 'frac_defect': regime fractions (sum ~1)
        - 'regime': argmax label — 'oxide' | 'metal' | 'defect' | 'undefined'

    Note
    ----
    'regime' holds the argmax label used to build the regime clusters. The
    hierarchical Level 3 string from the solver (e.g. 'oxide_limited/defect_limited')
    is in 'regime_hierarchy', so partition_by_regime() can key on 'regime' unchanged.

    'D_eff' is the metal diffusivity the solve used (lattice, raised by
    grain-boundary fast paths) and 'D_modification' is D_eff / D_lattice >= 1.
    Trapping is not modelled: it does not change steady-state flux.
    """
    from calculations.parallel_oxide_defect_paths import (
        calculate_parallel_path_flux_defective_metal,
    )
    from calculations.permeation_calc import calculate_defective_metal_flux

    full_params = DEFAULT_PARAMS_LEVEL5.copy()
    full_params.update(params_dict)

    try:
        R = 8.314  # J/mol/K
        T = full_params['temperature']

        # Reference-point Arrhenius
        T_ref_m  = full_params['T_ref_metal']
        T_ref_ox = full_params['T_ref_oxide']
        inv_m    = 1.0 / T - 1.0 / T_ref_m
        inv_ox   = 1.0 / T - 1.0 / T_ref_ox

        D_metal   = full_params['D_ref']    * np.exp((-full_params['E_D']      / R) * inv_m)
        K_s_metal = full_params['K_s_ref']  * np.exp((-full_params['H_s']      / R) * inv_m)
        D_ox      = full_params['D_ox_ref'] * np.exp((-full_params['E_D_ox']   / R) * inv_ox)
        # Model 1: Henry-form oxide solubility (mol/m³/Pa), not the Sieverts K_ox_ref
        K_ox      = full_params['K_ox_henry_ref'] * np.exp((-full_params['H_sol_ox_henry'] / R) * inv_ox)

        oxide_props = {
            'D_ox':      D_ox,
            'K_ox':      K_ox,
            'thickness': full_params['oxide_thickness'],
        }
        metal_props = {
            'D_metal':   D_metal,
            'K_s_metal': K_s_metal,
            'thickness': full_params['metal_thickness'],
        }

        grain_size   = full_params['grain_size']
        gb_thickness = full_params['gb_thickness']

        microstructure_params = {
            'grain_size':            grain_size,
            'grain_shape':           full_params['grain_shape'],
            'gb_type':               full_params['gb_type'],
            'gb_thickness':          gb_thickness,
            # the sampled E_D, so the GB enhancement moves with it
            'Q_bulk':                full_params['E_D'],
        }

        f_pin = full_params.get('f_pinhole', 0.0)
        f_cra = full_params.get('f_crack',   0.0)
        f_gb  = full_params.get('f_gb_defect', 0.0)
        defect_params = {
            'area_fraction': f_pin + f_cra + f_gb,
            'type': 'mixed',
            'components': {
                'pinholes':         f_pin,
                'cracks':           f_cra,
                'grain_boundaries': f_gb,
            },
            'thickness_factor':   full_params.get('crack_thickness_factor', 0.1),
            'diffusivity_factor': full_params.get('gb_diffusivity_factor', 10.0),
        }

        P_upstream   = full_params['P_upstream']
        P_downstream = full_params['P_downstream']
        include_gb   = full_params.get('enable_gb_enhancement', True)

        result_l5 = calculate_parallel_path_flux_defective_metal(
            P_upstream=P_upstream,
            P_downstream=P_downstream,
            oxide_props=oxide_props,
            metal_props=metal_props,
            defect_params=defect_params,
            temperature=T,
            microstructure_params=microstructure_params,
            enable_gb_enhancement=include_gb,
        )

        result_bare = calculate_defective_metal_flux(
            D_lattice=D_metal,
            K_s=K_s_metal,
            metal_thickness=metal_props['thickness'],
            P_up=P_upstream,
            P_down=P_downstream,
            temperature=T,
            microstructure_params=microstructure_params,
            enable_gb_enhancement=include_gb,
        )

        flux_total = result_l5['flux_total']
        flux_bare  = result_bare['flux']
        if not (np.isfinite(flux_total) and np.isfinite(flux_bare)):
            raise FloatingPointError(
                f"non-finite flux (total {flux_total!r}, bare metal {flux_bare!r})")
        PRF        = flux_bare / flux_total if flux_total > 0 else float('inf')
        D_eff      = result_l5.get('D_eff_metal', D_metal)

        # Apparent permeability (tier 4), backed out of the flux this level solved:
        #   Φ_app = J·L_tot / Δ√P
        # so it carries the defect paths and the metal microstructure, and cannot
        # disagree with flux or PRF the way the old harmonic mean did.
        #
        # There is deliberately no stack permeability here. This is Model 1: the
        # oxide dissolves molecular H₂ (Henry, mol/m/s/Pa) while the metal carries
        # atomic H (Sieverts, mol/m/s/Pa^0.5), so Φ_oxide and Φ_metal are not
        # commensurable and no weighting combines them. Report them per layer if
        # you need them. Φ_app is the only wall-level value that exists, and it is
        # meaningful only alongside (T, P_upstream, P_downstream).
        L_total      = oxide_props['thickness'] + metal_props['thickness']
        permeability = apparent_permeability(flux_total, P_upstream, P_downstream, L_total)
        permeance_v  = permeance(flux_total, P_upstream, P_downstream)

        # --- Regime fractions -------------------------------------------------
        # Parallel axis: what share of the flux bypasses the intact oxide.
        # Series axis: the degree of rate control of each layer on the intact
        # path, d ln J / d ln (layer permeance); see series_rate_control_L5.
        # The series split is then scaled by the share of flux that actually
        # travels the series path, so all three fractions sum to 1 and the
        # parallel axis competes directly against the two series terms.
        f_int = result_l5['flux_intact_contribution']
        f_def = result_l5['flux_defect_contribution']
        f_tot = f_int + f_def
        frac_defect = f_def / f_tot if f_tot > 0 else np.nan

        P_int = result_l5.get('P_interface_intact', np.nan)
        if np.isfinite(P_int) and np.isfinite(frac_defect):
            x_ox       = series_rate_control_L5(P_upstream, P_int, P_downstream)
            series     = 1.0 - frac_defect
            frac_oxide = x_ox * series
            frac_metal = (1.0 - x_ox) * series
        else:
            frac_oxide = frac_metal = np.nan

        record = {
            'flux':         flux_total,
            'PRF':          PRF,
            'D_eff':        D_eff,
            'D_modification': D_eff / D_metal if D_metal > 0 else 1.0,
            'permeability': permeability,
            'permeance':    permeance_v,
            'P_interface':  result_l5.get('P_interface_intact', 0),
            'flux_intact':  f_int,
            'flux_defect':  f_def,
            'flux_bare_metal': flux_bare,
            'frac_oxide':   frac_oxide,
            'frac_metal':   frac_metal,
            'frac_defect':  frac_defect,
            'regime':       assign_regime_L5(frac_oxide, frac_metal, frac_defect),
            'D_metal':      D_metal,
            'K_s_metal':    K_s_metal,
            'D_ox':         D_ox,
            'K_ox':         K_ox,
            'temperature':  T,
            'modification_factor': result_l5.get('modification_factor', 1.0),
            'defect_enhancement': result_l5.get('defect_enhancement_factor', 1.0),
        }
        if return_full_record:
            record['regime_hierarchy'] = result_l5.get('regime', 'unknown')
            record['dominant_path']    = result_l5.get('dominant_path', 'unknown')
        return record

    except Exception as e:
        return _failed_record(
            'level5_model_wrapper', e, full_params, return_full_record,
            numeric=SCAN_OUTPUT_FIELDS_L5 + ['D_metal', 'K_s_metal', 'D_ox', 'K_ox',
                                             'modification_factor', 'defect_enhancement'],
            labels=('regime_hierarchy', 'dominant_path'))


# =============================================================================
# REGIME LABELLING — single source of truth
# =============================================================================


def _argmax_label(fracs, rule='argmax', threshold=0.5):
    """Shared labelling rule behind assign_regime / assign_regime_L5.

    Kept in one place so the two model levels cannot drift apart on how a set of
    fractions becomes a regime string.

    Parameters
    ----------
    fracs : dict[str, float]
        {label: fraction}; should sum to ~1 on a valid solve.
    rule : {'argmax', 'threshold'}
    threshold : float
        Dominance cutoff, used only when rule='threshold'.

    Returns
    -------
    str
        The winning label, 'mixed' (threshold rule, no clear winner), or
        'undefined' when any fraction is NaN/None — i.e. a failed solve, which
        partition_by_regime() then drops from the clusters.
    """
    for v in fracs.values():
        if v is None or (isinstance(v, (float, np.floating)) and np.isnan(v)):
            return 'undefined'

    label, val = max(fracs.items(), key=lambda kv: kv[1])

    if rule == 'argmax':
        return label
    elif rule == 'threshold':
        return label if val > threshold else 'mixed'
    else:
        raise ValueError(f"rule must be 'argmax' or 'threshold', got '{rule}'")


def assign_regime_L5(frac_oxide, frac_metal, frac_defect, rule='argmax', threshold=0.5):
    """
    Regime label for the LEVEL 5 model (no surface kinetics).

    Without a surface step there are only two series resistances, so the third
    competitor is the *parallel* one: flux that bypasses the intact oxide through
    pinholes/cracks/grain-boundary paths. The three fractions come from
    level5_model_wrapper and sum to 1 by construction.

    Parameters
    ----------
    frac_oxide, frac_metal : float
        Share of the driving pressure dropped across the oxide / the metal,
        scaled by the fraction of flux taking the intact (series) path.
    frac_defect : float
        J_defect / J_total — the parallel bypass share.

    Returns
    -------
    str
        One of 'oxide', 'metal', 'defect' (or 'mixed' for rule='threshold'),
        or 'undefined' if any fraction is NaN/None.

    See Also
    --------
    assign_regime : the L5L6 counterpart (surface / oxide / metal).
    """
    return _argmax_label(
        {'oxide': frac_oxide, 'metal': frac_metal, 'defect': frac_defect},
        rule=rule, threshold=threshold)


def assign_regime(frac_surface, frac_oxide, frac_metal, rule='argmax', threshold=0.5):
    """
    Canonical rate-limiting-regime label from the flux-weighted resistance fractions.

    This is the single source of truth used by the regime-stratified sensitivity
    analysis (and anywhere else a regime label is needed), so the definition stays
    consistent across the codebase.

    Parameters
    ----------
    frac_surface, frac_oxide, frac_metal : float
        Flux-weighted resistance fractions (from
        calculate_full_model_flux_L346_v2 -> 'flux_weighted_resistances').
        They should sum to ~1 on a valid solve.
    rule : {'argmax', 'threshold'}
        'argmax'     : regime = whichever fraction is largest (default; always a
                       single label, no 'mixed' bucket).
        'threshold'  : regime = the largest fraction only if it exceeds ``threshold``,
                       otherwise 'mixed' (matches the notebook's dominant-step rule).
    threshold : float
        Dominance cutoff used only when rule='threshold'.

    Returns
    -------
    str
        One of 'surface', 'oxide', 'metal' (or 'mixed' for rule='threshold'),
        or 'undefined' if any fraction is NaN/None (e.g. a failed solve).
    """
    return _argmax_label(
        {'surface': frac_surface, 'oxide': frac_oxide, 'metal': frac_metal},
        rule=rule, threshold=threshold)


# =============================================================================
# MODEL WRAPPER — LEVEL 5L6
# =============================================================================

def level5L6_model_wrapper(params_dict, return_full_record=False):
    """
    Wrapper for LEVEL 5+L6 model: defective oxide + defective metal + surface kinetics.

    Extends Level 5 by adding Langmuir-Hinshelwood surface kinetics at both the
    gas-oxide interface (k_diss, K_eq) and the metal surface at pinholes
    (k_diss_metal, K_eq_metal). Calls calculate_full_model_flux_L346_v2.

    Parameters
    ----------
    params_dict : dict
        Any subset of parameters from DEFAULT_PARAMS_LEVEL5L6.
    return_full_record : bool
        When True, also attach the string diagnostics 'system_rate_limiting' and
        'dominant_path' to the returned dict. Used by the regime-stratified global
        scan (run_global_lhs_scan). Default False returns the scalar metrics only.

    Returns
    -------
    dict
        All Level 5 outputs plus:

        - 'frac_surface': Flux-weighted surface resistance fraction
        - 'frac_oxide':   Flux-weighted oxide resistance fraction
        - 'frac_metal':   Flux-weighted metal resistance fraction
        - 'theta':        Surface coverage on intact path
        - 'regime':       Rate-limiting regime label via assign_regime() (argmax of
                          the flux-weighted fractions; 'undefined' on a failed solve)

        and, when return_full_record=True, 'system_rate_limiting' and 'dominant_path'.
    """
    from calculations.surface_kinetics import calculate_full_model_flux_L346_v2

    full_params = DEFAULT_PARAMS_LEVEL5L6.copy()
    full_params.update(params_dict)

    try:
        R_gas = 8.314
        T = full_params['temperature']

        # Separate reference temperatures per property group
        T_ref_m  = full_params['T_ref_metal']          # metal transport
        T_ref_ox = full_params['T_ref_oxide']          # oxide transport
        T_ref_s  = full_params['T_ref_surface']        # oxide surface kinetics
        T_ref_sm = full_params['T_ref_surface_metal']  # metal surface kinetics

        inv_m  = 1.0 / T - 1.0 / T_ref_m
        inv_ox = 1.0 / T - 1.0 / T_ref_ox
        inv_s  = 1.0 / T - 1.0 / T_ref_s
        inv_sm = 1.0 / T - 1.0 / T_ref_sm

        # Metal transport
        D_metal = full_params['D_ref']   * np.exp((-full_params['E_D']      / R_gas) * inv_m)
        K_s_met = full_params['K_s_ref'] * np.exp((-full_params['H_s']      / R_gas) * inv_m)

        # Oxide transport
        D_ox = full_params['D_ox_ref'] * np.exp((-full_params['E_D_ox']   / R_gas) * inv_ox)
        K_ox = full_params['K_ox_ref'] * np.exp((-full_params['H_sol_ox'] / R_gas) * inv_ox)

        # Oxide surface kinetics
        k_diss = full_params['k_diss_ref'] * np.exp((-full_params['E_diss'] / R_gas) * inv_s)
        K_eq   = full_params['K_eq_ref']   * np.exp((-full_params['H_eq']   / R_gas) * inv_s)

        # Metal surface kinetics (pinholes) — own T_ref, from the metal's surface entry
        k_diss_metal = full_params['k_diss_metal_ref'] * np.exp((-full_params['E_diss_metal'] / R_gas) * inv_sm)
        K_eq_metal   = full_params['K_eq_metal_ref']   * np.exp((-full_params['H_eq_metal']   / R_gas) * inv_sm)

        L_ox = full_params['oxide_thickness']
        L_m  = full_params['metal_thickness']
        P_up = full_params['P_upstream']
        # Read rather than hardcoded: the L5 wrapper honours P_downstream, and a
        # hardcoded 0.0 here made the two levels agree only because the config
        # value happens to be 0. A non-zero downstream pressure would have been
        # silently ignored at L5L6 while L5 applied it, leaving the two levels
        # non-comparable with nothing to signal it.
        P_down = full_params['P_downstream']

        microstructure_params = {
            'grain_size':   full_params['grain_size'],
            'grain_shape':  full_params.get('grain_shape', 'equiaxed'),
            'gb_type':      full_params.get('gb_type', 'LAGB'),
            'gb_thickness': full_params['gb_thickness'],
            'Q_bulk':       full_params['E_D'],   # see level5_model_wrapper
        }
        include_gb = full_params.get('enable_gb_enhancement', True)

        f_pin = full_params.get('f_pinhole',   0.0)
        f_cra = full_params.get('f_crack',     0.0)
        f_gb  = full_params.get('f_gb_defect', 0.0)
        defect_config = {}
        if f_pin > 0:
            defect_config['pinhole'] = {'area_fraction': f_pin}
        if f_cra > 0:
            defect_config['crack'] = {
                'area_fraction':  f_cra,
                'thickness_factor': full_params.get('crack_thickness_factor', 0.1),
            }
        if f_gb > 0:
            defect_config['grain_boundary'] = {
                'area_fraction':     f_gb,
                'diffusivity_factor': full_params.get('gb_diffusivity_factor', 10.0),
            }
        if not defect_config:
            defect_config['crack'] = {'area_fraction': 1e-6}

        r = calculate_full_model_flux_L346_v2(
            P_up=P_up, P_down=P_down, L_m=L_m, temperature=T,
            k_diss=k_diss, K_eq=K_eq,
            D_ox=D_ox, K_ox=K_ox, L_ox=L_ox,
            D_lattice=D_metal, K_s_m=K_s_met,
            microstructure_params=microstructure_params,
            defect_config=defect_config,
            enable_gb_enhancement=include_gb,
            k_diss_metal=k_diss_metal,
            K_eq_metal=K_eq_metal,
        )

        if not np.isfinite(r['J_total']):
            # A path whose coverage solve failed returns flux = NaN, which makes
            # J_total NaN and every flux weight 0, and argmax over (0, 0, 0)
            # would label the row 'surface'. Treat it as the failure it is.
            failed = [k for k, d in r.get('defect_paths', {}).items()
                      if not np.isfinite(d['path_result']['flux'])]
            if not np.isfinite(r['intact_path']['flux']):
                failed.insert(0, 'intact')
            raise FloatingPointError(f"non-finite J_total; failed path(s): {failed}")

        fw           = r.get('flux_weighted_resistances', {})
        intact_theta = r.get('intact_path', {}).get('theta', np.nan)

        # Canonical regime label (argmax of the flux-weighted fractions).
        regime = assign_regime(
            fw.get('fraction_surface', np.nan),
            fw.get('fraction_oxide',   np.nan),
            fw.get('fraction_metal',   np.nan),
        )

        # Model 2 splits cleanly, and the split is exact:
        #     Φ_app = Φ_transport · η_surf
        # Both layers obey Sieverts here (dissociation happens on the outer
        # surface, so atomic H crosses the oxide), which makes Φ_oxide and Φ_metal
        # commensurable and gives the transport stack a genuine, pressure-
        # independent permeability — thickness-weighted, which is what the old
        # harmonic mean was missing.
        #
        # The surface adds no resistance to that stack. It depresses the driving
        # force, replacing √P_up with the virtual pressure g(θ) — the effect the
        # Level 6 chapter reports as P_up/P_virtual. η_surf is that ratio as a
        # factor on permeability, and it is the metric to read for surface
        # sensitivity; `permeability` alone cannot see a rate constant.
        L_total_6      = L_ox + L_m
        D_eff_6        = r.get('D_eff_avg', D_metal)
        permeability_6 = apparent_permeability(r['J_total'], P_up, P_down, L_total_6)
        permeance_6    = permeance(r['J_total'], P_up, P_down)

        # Intact-path stack value. With defects present the wall has several
        # branches, each with its own θ and interface pressure, so this is the
        # intact branch's transport permeability rather than the whole wall's.
        #
        # So Φ_app = Φ_transport · η_surf is exact only on a single-path wall
        # (L2b+L6). Here the product misses the defect branches — the residual is
        # their contribution, and at the default config that is ~0.6%. Do not
        # multiply these two columns and expect `permeability` back.
        Phi_ox_6, Phi_m_6 = D_ox * K_ox, D_eff_6 * K_s_met
        if Phi_ox_6 > 0 and Phi_m_6 > 0 and np.isfinite(Phi_ox_6) and np.isfinite(Phi_m_6):
            Phi_transport_6 = transport_permeability(
                Phi_ox_6, L_ox, Phi_m_6, L_m, MODEL_2)['permeability']
        else:
            Phi_transport_6 = np.nan

        # η_surf from the intact path. A pinhole exposes bare metal to the gas and
        # runs on the metal's own surface kinetics, so on a wall with pinholes a
        # single wall-level η would blend two different surface chemistries.
        eta_surf_6 = (surface_efficiency(intact_theta, K_eq, P_up, P_down)
                      if np.isfinite(intact_theta) else np.nan)

        record = {
            'flux':           r['J_total'],
            'PRF':            np.nan,
            'D_eff':          r.get('D_eff_avg', np.nan),
            'D_modification': r.get('overall_modification_factor', np.nan),
            'permeability':   permeability_6,
            'permeance':      permeance_6,
            'Phi_transport':  Phi_transport_6,
            'eta_surf':       eta_surf_6,
            'P_interface':    r.get('intact_path', {}).get('P_int', np.nan),
            'flux_intact':    r['flux_breakdown'].get('intact', {}).get('contribution', np.nan),
            'flux_defect':    (r['J_total']
                               - r['flux_breakdown'].get('intact', {}).get('contribution', 0)),
            'frac_surface':   fw.get('fraction_surface', np.nan),
            'frac_oxide':     fw.get('fraction_oxide',   np.nan),
            'frac_metal':     fw.get('fraction_metal',   np.nan),
            'theta':          intact_theta,
            'D_metal':        D_metal,
            'K_s_metal':      K_s_met,
            'D_ox':           D_ox,
            'K_ox':           K_ox,
            'k_diss':         k_diss,
            'K_eq':           K_eq,
            'k_diss_metal':   k_diss_metal,
            'K_eq_metal':     K_eq_metal,
            'temperature':    T,
            'regime':         regime,
        }
        if return_full_record:
            record['system_rate_limiting'] = r.get('system_rate_limiting', 'unknown')
            record['dominant_path']        = r.get('dominant_path', 'unknown')
        return record

    except Exception as e:
        return _failed_record(
            'level5L6_model_wrapper', e, full_params, return_full_record,
            numeric=SCAN_OUTPUT_FIELDS + ['D_modification',
                                          'D_metal', 'K_s_metal', 'D_ox', 'K_ox',
                                          'k_diss', 'K_eq', 'k_diss_metal', 'K_eq_metal'],
            labels=('system_rate_limiting', 'dominant_path'))


# =============================================================================
# MODEL WRAPPER — TWO-SIDED WALL (calculations/two_sided.py)
# =============================================================================

def _two_sided_inputs(full_params, model):
    """Flat parameter dict -> (gas_up, gas_dn, face_up, face_dn, metal, T, D_lattice).

    Shared by the wrapper and the notebooks, so a figure and an SA row built from the
    same parameters cannot disagree about what wall they describe.
    """
    from calculations.defective_metal import metal_diffusivity
    from calculations.two_sided import arrhenius

    p = full_params
    T = p['temperature']

    D_lat = arrhenius(p['D_ref'], p['E_D'], T, p['T_ref_metal'])
    K_s = arrhenius(p['K_s_ref'], p['H_s'], T, p['T_ref_metal'])
    micro = {'grain_size': p['grain_size'], 'grain_shape': p.get('grain_shape', 'equiaxed'),
             'gb_type': p.get('gb_type', 'LAGB'), 'gb_thickness': p['gb_thickness'],
             'Q_bulk': p['E_D']}
    D_eff = metal_diffusivity(D_lat, T, micro, p.get('enable_gb_enhancement', True))
    metal = {'D_metal': D_eff, 'K_s_metal': K_s, 'thickness': p['metal_thickness']}

    gas_up = {'P_H2': p['P_upstream']}
    gas_dn = {'P_H2': p['P_downstream']}

    metal_kin = {'k_diss': arrhenius(p['k_diss_metal_ref'], p['E_diss_metal'], T,
                                     p['T_ref_surface_metal']),
                 'K_eq': arrhenius(p['K_eq_metal_ref'], p['H_eq_metal'], T,
                                   p['T_ref_surface_metal'])}

    # Model 1 reads the Henry-form oxide solubility, Model 2 the Sieverts form
    K_name, H_name = (('K_ox_henry_ref', 'H_sol_ox_henry') if model == 1
                      else ('K_ox_ref', 'H_sol_ox'))

    def face(sfx):
        L = p['oxide_thickness' + sfx]
        ox = None
        if L > 0:
            ox = {'D_ox': arrhenius(p['D_ox_ref' + sfx], p['E_D_ox' + sfx], T, p['T_ref_oxide' + sfx]),
                  'K_ox': arrhenius(p[K_name + sfx], p[H_name + sfx], T, p['T_ref_oxide' + sfx]),
                  'thickness': L}
        kin = {'k_diss': arrhenius(p['k_diss_ref' + sfx], p['E_diss' + sfx], T, p['T_ref_surface' + sfx]),
               'K_eq': arrhenius(p['K_eq_ref' + sfx], p['H_eq' + sfx], T, p['T_ref_surface' + sfx])}
        return {'oxide': ox,
                'defects': {'pinhole': p.get('f_pinhole' + sfx, 0.0),
                            'crack': p.get('f_crack' + sfx, 0.0),
                            'grain_boundary': p.get('f_gb_defect' + sfx, 0.0),
                            'thickness_factor': p.get('crack_thickness_factor' + sfx, 0.1),
                            'diffusivity_factor': p.get('gb_diffusivity_factor' + sfx, 10.0)},
                'kinetics': kin, 'metal_kinetics': metal_kin}

    face_up, face_dn = face(''), face('_dn')
    if model == 2 and p.get('downstream_recombination', 'finite') == 'instant':
        face_dn['kinetics'] = None
        face_dn['metal_kinetics'] = None
    elif p.get('downstream_recombination', 'finite') not in ('finite', 'instant'):
        raise ValueError("downstream_recombination must be 'finite' or 'instant', "
                         f"got {p['downstream_recombination']!r}")
    return gas_up, gas_dn, face_up, face_dn, metal, T, D_lat


def two_sided_model_wrapper(params_dict, return_full_record=False, model=2,
                            overlap='independent', mixed=True):
    """
    Wrapper for the TWO-SIDED wall: an oxide (or none) on each face, a gas on each side.

    Defects are combined as independent columns, with no sideways diffusion in the
    metal (:func:`calculations.two_sided.solve_columns`, the primary result). With
    ``mixed=True`` the other limit, infinitely fast sideways diffusion
    (:func:`calculations.two_sided.solve_mixed`), is solved too. The two are limits,
    not guaranteed bounds (see :mod:`calculations.two_sided`).

    Parameters
    ----------
    params_dict : dict
        Any subset of DEFAULT_PARAMS_TWO_SIDED. The upstream face uses the Level 5L6
        names, the downstream oxide the same names with suffix ``_dn``. A key that is
        not a two-sided parameter raises ValueError instead of being silently ignored.
    return_full_record : bool
        Also attach the label ``dominant_column``.
    model : {1, 2}
        1 = Henry oxide, no surface step (L5); 2 = surface kinetics (L5L6).
    overlap : {'independent', 'never', 'aligned'}
        How the pinholes of the two faces line up (see ``column_weights``).
    mixed : bool
        Also solve the mixed limit (infinitely fast sideways diffusion): outputs
        ``flux_mixed`` and ``spread_ratio`` = flux_mixed / flux.

    Returns
    -------
    dict
        ``flux``, ``flux_mixed``, ``spread_ratio``, ``permeability`` (apparent, over the
        whole wall thickness), ``permeance``, ``PRF`` (flux of the same wall with both
        oxides removed / flux), ``flux_bare_metal``, ``frac_<step>`` for the five series
        steps (degrees of rate control, sum to 1), ``frac_defect_up`` /
        ``frac_defect_dn`` (share of the flux through columns with a defect on that
        face), ``P_interface_up`` / ``P_interface_dn`` (metal-face pressure equivalents
        of the intact/intact column), ``D_eff``, ``regime`` (argmax step).
    """
    from calculations.two_sided import (solve_columns, solve_mixed, bare_faces,
                                        LAYERS)

    unknown = set(params_dict) - set(DEFAULT_PARAMS_TWO_SIDED)
    if unknown:
        raise ValueError(f"not two-sided wall parameter(s): {sorted(unknown)}")
    full_params = DEFAULT_PARAMS_TWO_SIDED.copy()
    full_params.update(params_dict)

    try:
        gas_up, gas_dn, face_up, face_dn, metal, T, D_lat = _two_sided_inputs(full_params, model)
        r = solve_columns(gas_up, gas_dn, face_up, face_dn, metal, model, overlap)
        J = r['flux']
        bare = solve_columns(gas_up, gas_dn, bare_faces(face_up), bare_faces(face_dn),
                             metal, model)['flux']
        if not (np.isfinite(J) and np.isfinite(bare)):
            raise FloatingPointError(f"non-finite flux (wall {J!r}, bare metal {bare!r})")
        J_mix = (solve_mixed(gas_up, gas_dn, face_up, face_dn, metal, model)['flux']
                 if mixed else np.nan)

        P_up, P_dn = gas_up['P_H2'], gas_dn['P_H2']
        L_tot = (metal['thickness'] + full_params['oxide_thickness']
                 + full_params['oxide_thickness_dn'])
        record = {
            'flux':            J,
            'flux_mixed':      J_mix,
            'spread_ratio':    J_mix / J if (mixed and J != 0) else np.nan,
            'permeability':    apparent_permeability(J, P_up, P_dn, L_tot),
            'permeance':       permeance(J, P_up, P_dn),
            'PRF':             bare / J if J > 0 else np.inf,
            'flux_bare_metal': bare,
            'frac_defect_up':  r['frac_defect_up'],
            'frac_defect_dn':  r['frac_defect_dn'],
            'P_interface_up':  r['s_up'] ** 2,
            'P_interface_dn':  r['s_dn'] ** 2,
            'D_eff':           metal['D_metal'],
            'D_modification':  metal['D_metal'] / D_lat,
            'temperature':     T,
            'regime':          r['regime'],
        }
        record.update({f'frac_{k}': r['X'][k] for k in LAYERS})
        if return_full_record:
            dom = max(r['columns'], key=lambda c: abs(c['contribution']))
            record['dominant_column'] = f"{dom['up']}/{dom['dn']}"
        return record

    except Exception as e:
        return _failed_record(
            'two_sided_model_wrapper', e, full_params, return_full_record,
            numeric=SCAN_OUTPUT_FIELDS_TWO_SIDED + ['D_modification'],
            labels=('dominant_column',))


def two_sided_L5_wrapper(params_dict, return_full_record=False):
    """:func:`two_sided_model_wrapper` with ``model=1`` (picklable, for parallel scans)."""
    return two_sided_model_wrapper(params_dict, return_full_record, model=1)


def two_sided_L5L6_wrapper(params_dict, return_full_record=False):
    """:func:`two_sided_model_wrapper` with ``model=2`` (picklable, for parallel scans)."""
    return two_sided_model_wrapper(params_dict, return_full_record, model=2)


# =============================================================================
# REGIME-STRATIFIED SENSITIVITY ANALYSIS — LEVEL 5L6
# Global LHS foundation + per-regime given-data SA (Route B).
# Argmax regime labelling; PAWN + Borgonovo-delta on the true in-regime clusters,
# which need no structured design and cost no extra model evaluations.
# =============================================================================


def _make_problem(param_ranges):
    """SALib problem dict from an ordered {name: [lo, hi]} mapping."""
    return {
        'num_vars': len(param_ranges),
        'names':    list(param_ranges.keys()),
        'bounds':   [list(v) for v in param_ranges.values()],
    }


# -----------------------------------------------------------------------------
# Sampling scale: which inputs are drawn log-uniformly
# -----------------------------------------------------------------------------
#: Inputs drawn uniformly in LINEAR space. These are the ones that already enter
#: the model as an exponent -- activation energies and heats of solution inside
#: exp(-E/RT), and temperature itself -- so equal steps in them are already equal
#: multiplicative steps in the rate constants they control.
#:
#: Every other input is a positive scale quantity (a pre-exponential, a
#: thickness, a pressure, an area fraction, a ratio, a grain size) whose range
#: spans one to fourteen decades, and is drawn LOG-uniformly. A uniform draw over
#: [1e-5, 0.1] puts 99.9% of the samples above 1e-4, so the bottom three decades
#: of the range the config states would never be explored; a log-uniform draw
#: gives each decade equal weight, which is what a range written as
#: "1e-5 to 0.1" means.
#:
#: New inputs default to log-uniform, and a range that starts at or below zero is
#: refused rather than silently linearised -- add the name here if it really
#: belongs on a linear scale.
LINEAR_SAMPLED_PARAMS = frozenset({
    'temperature',
    'E_D', 'H_s',                 # metal diffusion / solution
    'E_D_ox', 'H_sol_ox',         # oxide diffusion / solution
    'H_sol_ox_henry', 'H_sol_ox_henry_dn',   # Model 1 (Henry-form) oxide solution
    'E_diss', 'H_eq',             # oxide surface kinetics
    'E_diss_metal', 'H_eq_metal', # metal surface kinetics
    'E_D_ox_dn', 'H_sol_ox_dn',   # downstream oxide (two-sided wall)
    'E_diss_dn', 'H_eq_dn',
})


def sampling_scales(param_ranges, linear_params=LINEAR_SAMPLED_PARAMS):
    """``{name: 'log' | 'linear'}`` for every parameter in ``param_ranges``.

    Raises
    ------
    ValueError
        If a parameter that would be sampled log-uniformly has a lower bound
        at or below zero.
    """
    scales = {}
    for name, (lo, hi) in param_ranges.items():
        if name in linear_params:
            scales[name] = 'linear'
            continue
        if not (lo > 0 and hi > 0):
            raise ValueError(
                f"{name!r} range [{lo:g}, {hi:g}] cannot be sampled log-uniformly; "
                f"add it to LINEAR_SAMPLED_PARAMS if it belongs on a linear scale")
        scales[name] = 'log'
    return scales


def lhs_sample(param_ranges, N, seed=42, linear_params=LINEAR_SAMPLED_PARAMS):
    """Latin hypercube over ``param_ranges``, log-uniform where appropriate.

    The hypercube is laid out in the space each input is sampled in --
    log10 for scale quantities, linear for energies and temperature (see
    LINEAR_SAMPLED_PARAMS) -- and mapped back, so every returned value is in
    physical units and lies within its stated range.

    Returns
    -------
    X : ndarray, shape (N, D)
        Physical parameter values, columns in ``param_ranges`` order.
    scales : dict
        ``{name: 'log' | 'linear'}``, as from :func:`sampling_scales`.
    """
    scales = sampling_scales(param_ranges, linear_params)
    names  = list(param_ranges)
    bounds = [[np.log10(lo), np.log10(hi)] if scales[n] == 'log' else [lo, hi]
              for n, (lo, hi) in param_ranges.items()]
    Z = latin_sampler.sample({'num_vars': len(names), 'names': names,
                              'bounds': bounds}, N, seed=seed)
    X = Z.copy()
    for j, n in enumerate(names):
        if scales[n] == 'log':
            lo, hi = param_ranges[n]
            # clip: 10**log10(x) can land one ulp outside [lo, hi]
            X[:, j] = np.clip(10.0 ** Z[:, j], lo, hi)
    return X, scales


STUDY_STAMP_FILE = 'study.txt'

#: Bumped whenever a change makes saved scans incomparable with new ones, and
#: written into the stamp file beside them, so a notebook cache can refuse a scan
#: drawn under an older design instead of silently reusing it. Version 2
#: (2026-11-26): log-uniform sampling, rate-control regime fractions, fixed
#: interface solve. Unversioned scans are treated as version 1.
SCAN_VERSION = 2


def scan_version(directory):
    """SCAN_VERSION recorded beside the scans in ``directory`` (1 if none)."""
    stamp = os.path.join(directory or '.', STUDY_STAMP_FILE)
    if not os.path.isfile(stamp):
        return None
    with open(stamp) as fh:
        for line in fh:
            if line.startswith('scan_version:'):
                v = line.split(':', 1)[1].strip()
                # 'incomplete': a batch of scans was interrupted part-way
                return int(v) if v.isdigit() else 0
    return 1


def _stamp_study(directory, complete=True):
    """Record which study produced the files in ``directory``, and shout if it changed.

    The scan CSVs carry no study identifier, so a results folder copied from another
    study — or a kernel that started in the wrong directory and fell back to
    another folder's study — is indistinguishable from a fresh run of this one. It writes the
    active study beside the results and warns when a directory that already held one
    study's output starts receiving another's.

    ``complete=False`` records the scan version as 'incomplete' (read back as 0 by
    scan_version), for a directory part-way through a batch of scans: until the
    last one is written, files from an older design may sit beside the new ones.
    """
    from calculations.config.model_config import (
        ACTIVE_STUDY_NAME, ACTIVE_STUDY_PATH, ACTIVE_STUDY_SOURCE,
    )

    stamp = os.path.join(directory or '.', STUDY_STAMP_FILE)

    previous = None
    if os.path.isfile(stamp):
        with open(stamp) as fh:
            first = fh.readline().strip()
        if first.startswith('study:'):
            previous = first.split(':', 1)[1].strip()

    if previous is not None and previous != ACTIVE_STUDY_NAME:
        print(f"  WARNING  {stamp} recorded study {previous!r}, now writing "
              f"{ACTIVE_STUDY_NAME!r}. This directory now holds results from two "
              f"studies; the older CSVs are not labelled and cannot be told apart.")

    with open(stamp, 'w') as fh:
        fh.write(f"study:  {ACTIVE_STUDY_NAME}\n"
                 f"path:   {ACTIVE_STUDY_PATH}\n"
                 f"source: {ACTIVE_STUDY_SOURCE}\n"
                 f"scan_version: {SCAN_VERSION if complete else 'incomplete'}\n")


def _save_scan(df, path, complete=True):
    """Persist the scan DataFrame; parquet if requested+available, else CSV.

    ``complete`` is passed to _stamp_study: False while more scans of the same
    batch are still to be written to this directory.
    """
    path = str(path)
    directory = os.path.dirname(path)
    # Incomplete while the file is being written; the requested state only once
    # the write has succeeded, so a failed write never sits beside a current stamp.
    _stamp_study(directory, complete=False)
    if path.endswith('.parquet'):
        try:
            df.to_parquet(path)
        except Exception as e:
            print(f"  parquet save failed ({e}); falling back to CSV")
            path = path.rsplit('.', 1)[0] + '.csv'
    if not path.endswith('.parquet'):
        df.to_csv(path, index=False)
    _stamp_study(directory, complete=complete)
    print(f"  saved scan -> {path}")


# -----------------------------------------------------------------------------
# Parallel execution
# -----------------------------------------------------------------------------
# Both expensive stages are embarrassingly parallel: each model evaluation is
# independent, and each (regime, metric) index is one self-contained SALib call
# that seeds its own random state. Farming them out changes no number -- the
# results are identical to a serial run (tests/test_sa_parallel.py) -- only the
# wall time. Workers are started with 'spawn' on every platform, so a notebook
# kernel never forks with matplotlib or threads live.

#: Below this many draws a scan runs serially: starting workers costs ~1-2 s each.
PARALLEL_MIN_DRAWS = 2000


def _reaches_workers(fn):
    """True if spawn-started workers can receive ``fn``: it pickles, by reference,
    from a module they can import. A function defined in a notebook or script
    lives in ``__main__``, which pickles in the parent but not in a worker."""
    import pickle
    if getattr(fn, '__module__', None) in (None, '__main__', '__mp_main__'):
        return False
    try:
        pickle.dumps(fn)
    except Exception:
        return False
    return True


#: Thread-count variables of the BLAS/OpenMP libraries numpy and scipy may link. Each worker gets
#: one thread: n_jobs workers already fill the CPUs, and a worker whose OpenBLAS also starts a
#: thread per core oversubscribes them. Measured on a 6-core/12-thread Mac (Guo L5 clusters,
#: delta + PAWN, 12 workers): 338 s with OpenBLAS left alone, 33 s with one thread each, and the
#: unpinned pool was slower than one serial worker.
BLAS_THREAD_VARS = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                    'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')


def _worker_thread_env():
    """The BLAS/OpenMP thread variables as a worker sees them (for tests/test_sa_parallel.py)."""
    return {k: os.environ.get(k) for k in BLAS_THREAD_VARS}


def default_n_jobs():
    """Worker count: $PERMEATION_N_JOBS if set, else every CPU."""
    env = os.environ.get('PERMEATION_N_JOBS', '').strip()
    return max(1, int(env)) if env else (os.cpu_count() or 1)


class _worker_pool:
    """ProcessPoolExecutor whose workers load the SAME study as this process.

    A spawned worker imports calculations afresh, and model_config resolves its
    study at import -- from $PERMEATION_STUDY, else the working directory. Both
    usually agree with the parent, but a notebook that set neither and changed
    directory would load a different study, or none. So the parent's resolved
    study is pinned in the environment the workers inherit, for the pool's
    lifetime only. Workers also run quiet: no study banner, no warnings (a
    failed evaluation is still reported, through the scan's 'error' column).
    Each worker's BLAS/OpenMP libraries get one thread (BLAS_THREAD_VARS): the
    variables are read when a worker imports numpy, so they are set before the
    workers start, and the parent's own numpy, already loaded, is unaffected.
    """

    def __init__(self, n_jobs):
        self.n_jobs = n_jobs

    def __enter__(self):
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        from calculations.config.model_config import ACTIVE_STUDY_PATH
        self._saved = {k: os.environ.get(k) for k in
                       ('PERMEATION_STUDY', 'PERMEATION_STUDY_QUIET', 'PYTHONWARNINGS',
                        *BLAS_THREAD_VARS)}
        os.environ['PERMEATION_STUDY'] = str(ACTIVE_STUDY_PATH)
        os.environ['PERMEATION_STUDY_QUIET'] = '1'
        os.environ['PYTHONWARNINGS'] = 'ignore'
        for k in BLAS_THREAD_VARS:
            os.environ[k] = '1'
        self._pool = ProcessPoolExecutor(self.n_jobs,
                                         mp_context=mp.get_context('spawn'))
        return self._pool

    def __exit__(self, *exc):
        try:
            self._pool.shutdown(wait=True, cancel_futures=True)
        finally:
            for k, v in self._saved.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
        return False


def _evaluate_rows(wrapper, names, X, fixed_params, output_fields, label_fields):
    """Evaluate the wrapper on rows of X; the unit of work for run_global_lhs_scan."""
    rows = []
    for x in X:
        params = dict(zip(names, x))
        rec    = wrapper({**params, **fixed_params}, return_full_record=True)
        row    = dict(params)  # ONLY the sampled values are SA inputs
        # fixed values are recorded for provenance but must stay out of the SA
        # parameter list — a constant column has zero variance, which PAWN and
        # delta cannot condition on.
        row.update(fixed_params)
        for f in output_fields:
            row[f] = rec.get(f, np.nan)
        for f in label_fields:
            row[f] = rec.get(f, 'undefined')
        row['error'] = rec.get('error', '')
        rows.append(row)
    return rows


# -----------------------------------------------------------------------------
# Phase 1 — Step 3: Global LHS foundation (one evaluation pass, full records)
# -----------------------------------------------------------------------------

def run_global_lhs_scan(param_ranges, N, seed=42, wrapper=None,
                        output_fields=None, label_fields=None,
                        fixed_params=None, save_path=None, verbose=True,
                        n_jobs=None):
    """
    Space-filling LHS over all parameters, evaluated once with the full record.

    This single pass feeds BOTH the descriptive partitioning and Route B
    (given-data SA on the true regime clusters) — zero further model evaluations
    are needed for Route B.

    Parameters
    ----------
    param_ranges : dict
        {name: [lo, hi]}; e.g. SUGGESTED_RANGES_LEVEL5L6.
    N : int
        LHS sample size. Choose so the rarest regime cluster has >= a few hundred
        points (set by the rarest regime's frequency).
    seed : int
        Reproducibility seed for latin.sample.
    wrapper : callable
        Model wrapper (default level5L6_model_wrapper); called with
        return_full_record=True.
    save_path : str or None
        If given, persist the tidy DataFrame (CSV, or parquet by extension).
    n_jobs : int or None
        Worker processes for the model evaluations; None means default_n_jobs().
        Scans smaller than PARALLEL_MIN_DRAWS run serially. The result does not
        depend on n_jobs.

    Returns
    -------
    (df, problem)
        df : tidy DataFrame — one row per LHS draw; columns = sampled parameter
             values (the SA inputs X) + SCAN_OUTPUT_FIELDS + SCAN_LABEL_FIELDS.

        problem : SALib problem dict (names/bounds) for reuse downstream, plus
             'scales' = {name: 'log' | 'linear'}.

    Notes
    -----
    Scale parameters are drawn log-uniformly and energies/temperature uniformly
    (see LINEAR_SAMPLED_PARAMS and lhs_sample). PAWN and delta both condition
    on ranks of X, so the given-data indices need no matching transform; the
    choice of scale matters only for WHERE the samples fall.
    """
    if wrapper is None:
        wrapper = level5L6_model_wrapper
    if output_fields is None:
        output_fields = SCAN_OUTPUT_FIELDS
    if label_fields is None:
        label_fields = SCAN_LABEL_FIELDS
    fixed_params = dict(fixed_params or {})

    clash = set(fixed_params) & set(param_ranges)
    if clash:
        raise ValueError(f"{sorted(clash)} is both sampled and fixed — drop it from "
                         f"param_ranges (see presets_without) so it is not an SA input")

    problem = _make_problem(param_ranges)
    names   = problem['names']
    X, scales = lhs_sample(param_ranges, N, seed=seed)
    problem['scales'] = scales
    n       = X.shape[0]

    if verbose:
        n_log = sum(s == 'log' for s in scales.values())
        print(f"\n{'='*70}")
        print(f"GLOBAL LHS SCAN — {n} samples × {len(names)} params (seed={seed}; "
              f"{n_log} log-uniform, {len(names) - n_log} linear)")
        print(f"{'='*70}")

    n_jobs = default_n_jobs() if n_jobs is None else max(1, int(n_jobs))
    if n_jobs > 1 and n >= PARALLEL_MIN_DRAWS and not _reaches_workers(wrapper):
        import warnings
        warnings.warn(f"wrapper {getattr(wrapper, '__qualname__', wrapper)!r} cannot be "
                      f"sent to worker processes (a lambda, nested function, or one "
                      f"defined in a notebook or __main__); scanning serially. Define it "
                      f"at the top level of an importable module to run in parallel.",
                      RuntimeWarning, stacklevel=2)
        n_jobs = 1
    args = (wrapper, names)
    tail = (fixed_params, output_fields, label_fields)
    if n_jobs == 1 or n < PARALLEL_MIN_DRAWS:
        rows = []
        step = max(1, n // 10)
        for i0 in range(0, n, step):
            rows += _evaluate_rows(*args, X[i0:i0 + step], *tail)
            if verbose:
                i = min(i0 + step, n)
                print(f"  scan {i}/{n} ({i / n * 100:.0f}%)")
    else:
        # ~8 chunks per worker: enough to balance uneven solve times, few enough
        # that pickling the wrapper and the results is negligible.
        chunks = np.array_split(X, min(n, 8 * n_jobs))
        with _worker_pool(n_jobs) as pool:
            parts = list(pool.map(_evaluate_rows,
                                  *zip(*[(*args, c, *tail) for c in chunks])))
        rows = [r for part in parts for r in part]
        if verbose:
            print(f"  scan {n}/{n} (100%) on {n_jobs} workers")

    df = pd.DataFrame(rows)

    # Reported whatever `verbose` says: a failed draw joins no cluster, so a
    # silent failure would bias the clusters towards the parameter combinations
    # the solver happens to handle.
    n_fail = int((df['error'] != '').sum())
    if n_fail:
        top = df.loc[df['error'] != '', 'error'].value_counts().head(3)
        print(f"  WARNING  {n_fail}/{n} draws failed ({n_fail / n:.2%}) and are "
              f"labelled 'undefined'. Most common:")
        for m_, c_ in top.items():
            print(f"    {c_:6d} x {m_[:160]}")

    if save_path:
        _save_scan(df, save_path)

    if verbose:
        print("\n  Regime counts:")
        for reg, c in df['regime'].value_counts().items():
            print(f"    {reg:<10s}: {c:6d}  ({c / n * 100:5.1f}%)")

    return df, problem


# -----------------------------------------------------------------------------
# Phase 1 — Step 4: Partition into regime clusters
# -----------------------------------------------------------------------------

def partition_by_regime(df, regime_col='regime', min_cluster=300,
                        drop_undefined=True, verbose=True):
    """
    Split the scan DataFrame into {regime: sub_df}.

    'undefined' (failed-solve) rows are dropped from the clusters by default and
    reported separately. Warns when a cluster is too small for stable given-data
    indices (δ/PAWN).
    """
    counts = df[regime_col].value_counts()
    n = len(df)
    if verbose:
        print("\n  Regime cluster sizes:")
        for reg, c in counts.items():
            print(f"    {reg:<10s}: {c:6d}  ({c / n * 100:5.1f}%)")

    work = df
    n_undef = int((df[regime_col] == 'undefined').sum())
    if drop_undefined and n_undef:
        if verbose:
            print(f"  dropping {n_undef} 'undefined' (failed-solve) rows from clusters")
        work = df[df[regime_col] != 'undefined']

    partition = {reg: sub.reset_index(drop=True)
                 for reg, sub in work.groupby(regime_col)}

    if verbose:
        for reg, sub in partition.items():
            if len(sub) < min_cluster:
                print(f"  ⚠ cluster '{reg}' has {len(sub)} < {min_cluster} pts — "
                      f"given-data δ/PAWN may be noisy; consider a targeted top-up draw.")

    return partition


# -----------------------------------------------------------------------------
# Phase 1 — Step 5: Descriptive plots
# -----------------------------------------------------------------------------
# Figures: the house style (calculations/house_style.py), one figure per panel.
# Every plotter returns a list of calculations.figures.Panel, written by
# calculations.figures.save_panels as <name>-<panel>.pdf, .png and _caption.tex.
# -----------------------------------------------------------------------------

#: Parameter -> its name on a figure. Reference values carry a "ref" subscript (the user's rule).
PARAM_LABELS = {
    "D_ref": r"Metal $D_\mathrm{ref}$", "E_D": r"Metal $E_D$", "K_s_ref": r"Metal $K_{s,\mathrm{ref}}$",
    "H_s": r"Metal $\Delta H_s$", "D_ox_ref": r"Oxide $D_\mathrm{ref}$", "E_D_ox": r"Oxide $E_D$",
    "K_ox_ref": r"Oxide $K_\mathrm{ref}$", "H_sol_ox": r"Oxide $\Delta H_\mathrm{sol}$",
    "K_ox_henry_ref": r"Oxide $K_\mathrm{H,ref}$", "H_sol_ox_henry": r"Oxide $\Delta H_\mathrm{sol,H}$",
    "metal_thickness": "Metal thickness", "oxide_thickness": "Oxide thickness", "P_upstream": "Upstream pressure",
    "f_pinhole": "Pinhole fraction", "f_crack": "Crack fraction", "f_gb_defect": "Oxide GB fraction",
    "crack_thickness_factor": "Crack width factor", "gb_diffusivity_factor": "GB diffusivity factor",
    "grain_size": "Grain size", "gb_thickness": "GB width",
    "k_diss_ref": r"Oxide $k_\mathrm{diss,ref}$",
    "E_diss": r"Oxide $E_\mathrm{diss}$", "K_eq_ref": r"Oxide $K_\mathrm{eq,ref}$", "H_eq": r"Oxide $\Delta H_\mathrm{eq}$",
    "k_diss_metal_ref": r"Metal $k_\mathrm{diss,ref}$", "E_diss_metal": r"Metal $E_\mathrm{diss}$",
    "K_eq_metal_ref": r"Metal $K_\mathrm{eq,ref}$", "H_eq_metal": r"Metal $\Delta H_\mathrm{eq}$",
    "temperature": "Temperature",
}
#: Units only where the model's definition makes them certain; the others are in study_config.py's units.
PARAM_UNITS = {"D_ref": r"m$^2$ s$^{-1}$", "D_ox_ref": r"m$^2$ s$^{-1}$", "P_upstream": "Pa",
               "metal_thickness": "m", "oxide_thickness": "m", "grain_size": "m", "gb_thickness": "m",
               "temperature": "K"}
for _p in PARAM_LABELS:
    if _p in ("E_D", "E_D_ox", "H_s", "H_sol_ox", "H_sol_ox_henry", "E_diss", "H_eq", "E_diss_metal", "H_eq_metal") or _p.endswith("_E_b"):
        PARAM_UNITS.setdefault(_p, r"J mol$^{-1}$")
METRIC_LABELS = {"flux": r"Flux $J$ (mol m$^{-2}$ s$^{-1}$)",
                 "permeability": r"$\Phi_\mathrm{app}$ (mol m$^{-1}$ s$^{-1}$ Pa$^{-1/2}$)",
                 "PRF": "Permeation reduction factor", "theta": r"Surface coverage $\theta$"}
METRIC_WORDS = {"flux": "steady-state flux",
                "permeability": r"apparent permeability $\Phi_\mathrm{app} = J\,L_\mathrm{total}/\Delta\sqrt{P}$",
                "PRF": "permeation reduction factor (bare-metal flux over coated flux)",
                "theta": "surface coverage on the intact path"}
_LOG_PLOT_METRICS = {"flux", "permeability", "PRF"}
_WALLS = {"L5": "a defective oxide on a defective metal",
          "L5L6": "a defective oxide on a defective metal, with surface kinetics"}


def param_label(p, unit=False):
    """A parameter's name on a figure, with its unit in parentheses when asked and known."""
    name = PARAM_LABELS.get(p, p.replace("_", " "))
    return name + (f" ({PARAM_UNITS[p]})" if unit and p in PARAM_UNITS else "")


def _regime_order(regimes):
    """The regimes in the order the results hold them (the order the old figures used), each once."""
    return list(dict.fromkeys(regimes))


def _regime_name(r):
    from calculations.house_style import SA_REGIME_STYLE
    return SA_REGIME_STYLE[r][2] if r in SA_REGIME_STYLE else str(r).capitalize()


def _regime_colour(r):
    from calculations.house_style import GREY, SA_REGIME_STYLE
    return SA_REGIME_STYLE[r][0] if r in SA_REGIME_STYLE else GREY


def _wall(regimes):
    """The wall a set of regime clusters belongs to: 'surface' occurs only with surface kinetics."""
    return _WALLS["L5L6"] if "surface" in set(regimes) else _WALLS["L5"]


def _pinned_temperature(frames):
    """The one temperature every cluster was scanned at, or None when temperature was sampled."""
    vals = set()
    for df in frames:
        if 'temperature' not in getattr(df, 'columns', ()):
            return None
        vals |= set(np.round(df['temperature'].dropna().unique(), 6))
    return float(vals.pop()) if len(vals) == 1 else None


def _at(temperature):
    return f", at {temperature:.0f}~K" if temperature is not None else ""


def _tnum(v, sig=3):
    """A number for a LaTeX caption: 0.66, 18, 490, or $2.5\\times10^{4}$ outside 0.01-1000; true minus."""
    v = float(v)
    if not np.isfinite(v):
        return "n/a"
    if v == 0:
        return "0"
    if 0.01 <= abs(v) < 1000:
        return f"{float(f'{v:.{sig}g}'):g}".replace("-", "$-$")
    k = int(np.floor(np.log10(abs(v))))
    a = float(f"{v / 10 ** k:.{sig}g}")
    if abs(a) >= 10:                                   # 9.996e-14 rounds to 10: write 1e-13
        a, k = a / 10, k + 1
    body = f"10^{{{k}}}" if abs(a) == 1 else f"{abs(a):g}\\times10^{{{k}}}"
    return f"${'-' if a < 0 else ''}{body}$"


def _count(n):
    return f"{int(n):,}".replace(",", "{,}")


def _counts_text(counts):
    from calculations.house_style import tex_join
    return tex_join([f"{_regime_name(r).lower()} {_count(counts[r])}" for r in _regime_order(counts)])


def _bold_num(v, sig=3):
    """A number for a bold label on a figure: '0.0283', or a bold '1.29 x 10^3' in mathtext."""
    import re
    from calculations.house_style import sci
    return re.sub(r'\$(.+?)\$', lambda m: '$\\mathbf{' + m.group(1) + '}$', sci(v, sig))


def _show(show):
    if show:
        plt.show()


def plot_regime_exploration(partition, output_metrics=('flux', 'permeability', 'theta'),
                            scan_df=None, cross_col=None, show=True, temperature=None):
    """
    Per-regime descriptive view: one box plot per output metric, a box per regime cluster
    (the sample counts go in the captions, not in a figure of their own), and (if scan_df
    given) a printed cross-tab of the argmax regime against the solver's own categorical
    verdict.

    Returns a list of calculations.figures.Panel, one per metric, named after the metric.
    temperature : the pinned scan temperature for the captions; read from the clusters'
    'temperature' column when not given.

    cross_col : str, optional
        Column holding that verdict. Defaults to whichever of
        'system_rate_limiting' (L5L6) / 'regime_hierarchy' (L5) is present.
    """
    from calculations import house_style as hs
    from calculations.figures import Panel
    regs = _regime_order(partition) + [r for r in partition if r not in _regime_order(partition)]
    if temperature is None:
        temperature = _pinned_temperature(partition.values())
    counts = {r: len(partition[r]) for r in regs}
    wall = _wall(regs)
    panels = []
    for m in output_metrics:
        if not all(m in partition[r].columns for r in regs):
            continue
        data = [partition[r][m].replace([np.inf, -np.inf], np.nan).dropna().to_numpy(dtype=float) for r in regs]
        log = m in _LOG_PLOT_METRICS and all(len(d) and np.all(d > 0) for d in data)
        if log:
            data = [d[d > 0] for d in data]
        shown = [(r, d) for r, d in zip(regs, data) if len(d)]
        if not shown:
            continue
        fig, ax = hs.new_figure()
        pos = np.arange(len(shown))
        bp = ax.boxplot([d for _, d in shown], positions=pos, widths=0.55, whis=(5, 95), showfliers=False,
                        patch_artist=True, medianprops=dict(color="black", lw=hs.OUTLINE_PT),
                        whiskerprops=dict(color="black", lw=2.2), capprops=dict(color="black", lw=2.2),
                        boxprops=dict(edgecolor="black", lw=2.2))
        for patch, (r, _) in zip(bp["boxes"], shown):
            patch.set_facecolor(_regime_colour(r))
        lo = min(np.percentile(d, 5) for _, d in shown)
        hi = max(np.percentile(d, 95) for _, d in shown)
        if log:
            hs.set_log_y(ax, [lo, hi], pad_decades=0.3, frac=0.08)
            log = ax.get_yscale() == "log"          # values within a factor of 1.5 get a linear axis
        elif m == "theta":
            ax.set_ylim(-0.04, 1.08)
        else:
            hs.set_linear_y(ax, [lo, hi], frac=0.12)
        for x, (r, d) in zip(pos, shown):          # each median written above its box's upper whisker
            top = np.percentile(d, 95)
            ax.annotate(_bold_num(np.median(d)), (x, top), xytext=(0, 6), textcoords="offset points",
                        ha="center", va="bottom", fontsize=hs.ANNOT_PT, fontweight="bold", color="black", zorder=6)
        y0, y1 = ax.get_ylim()                     # room above the tallest median label
        if log:
            ax.set_ylim(y0, 10 ** (np.log10(y1) + 0.12 * (np.log10(y1) - np.log10(y0))))
            hs.log_ticks(ax.yaxis, *ax.get_ylim())
        else:
            ax.set_ylim(y0, y1 + 0.1 * (y1 - y0))
        ax.set_xlim(-0.6, len(shown) - 0.4)
        ax.set_xticks(pos, [_regime_name(r) for r, _ in shown])
        ax.tick_params(axis="x", which="both", length=0)
        ax.set_ylabel(METRIC_LABELS.get(m, m))
        med = hs.tex_join([f"{_regime_name(r).lower()} {_tnum(np.median(d), 3)}" for r, d in shown])
        caption = (rf"The {METRIC_WORDS.get(m, m)} of every sample in each regime cluster, for {wall}{_at(temperature)}. "
                   r"Boxes span the 25th to 75th percentile with the median as a thick line, written above the box; "
                   rf"whiskers span the 5th to 95th percentile; points beyond them are not drawn. Medians: {med}. "
                   rf"Samples per regime: {_counts_text(counts)}.")
        panels.append(Panel(m, fig, ax, caption))
    _show(show)

    # Agreement check: our argmax label vs the solver's own categorical verdict.
    # L5L6 calls that 'system_rate_limiting'; L5 calls it 'regime_hierarchy'.
    if scan_df is not None:
        col = next((c for c in (cross_col, 'system_rate_limiting', 'regime_hierarchy')
                    if c and c in scan_df.columns), None)
        if col:
            valid = scan_df[scan_df['regime'] != 'undefined']
            print(f"\n  regime (argmax)  ×  {col} (solver):")
            print(pd.crosstab(valid['regime'], valid[col]).to_string())

    return panels



# Rows wanted in each regime cluster. The dummy-parameter floor of PAWN falls
# roughly as 1/sqrt(n) -- 0.13 at n=500, 0.075 at 1500, 0.036 at 6000 on a
# synthetic test -- while delta's barely moves (0.13, 0.08, 0.07: its KDE bias
# does not shrink). At 1500 both floors sit near 0.08; 5000 roughly halves the
# PAWN floor. The model evaluations it costs are cheap (well under 1 ms per
# draw), and the indices parallelise.
TARGET_CLUSTER_SIZE = 5000


def size_draws_for_target(presets, regimes, target_cluster=TARGET_CLUSTER_SIZE,
                          probe_n=250, seed=42, safety=1.15, n_max=200_000,
                          wrapper=None, verbose=True, **scan_kw):
    """
    Choose a draw count per regime by MEASURING each preset's yield first.

    The draw count you want is ``target / yield``, but the yield is only knowable by
    running the preset -- so it used to be measured once by hand and pasted into the
    config as MEASURED_YIELDS_*. That cache goes stale silently: edit any range or
    preset block and the numbers still look authoritative while the clusters come
    out unbalanced, which makes a cross-regime comparison partly a comparison of
    estimator noise rather than of sensitivity.

    This breaks the circularity with a cheap probe instead. Cost is ``probe_n`` draws
    per regime against the thousands the real scan needs -- roughly 15% -- and it is
    correct for whatever study, material, temperature and preset are active.

    safety : the probe yield is a binomial estimate. At the hardest preset observed
        (surface, p ~ 0.23) a 250-draw probe has se ~ 0.027, about 12% relative, so
        without a margin the cluster lands short about half the time.
    n_max : refuse to size a run larger than this, and say why. A preset that
        targets an unreachable regime otherwise asks for a silently impossible scan.

    The probe is its own LHS and is discarded -- the analysis then runs one clean,
    correctly sized design rather than concatenated batches.

    Returns {regime: n_draws}.
    """
    sized = {}
    for r in regimes:
        df, _ = run_global_lhs_scan(presets[r], probe_n, seed=seed, wrapper=wrapper,
                                    save_path=None, verbose=False, **scan_kw)
        hits = int((df['regime'] == r).sum()) if len(df) else 0
        y = hits / len(df) if len(df) else 0.0

        if y <= 0:
            raise ValueError(
                f"preset {r!r} produced no in-regime rows in {probe_n} probe draws, "
                f"so no draw count can reach a {target_cluster}-row cluster. The "
                f"preset is not targeting the regime it claims -- widen it, or drop "
                f"{r!r} from `regimes`."
            )

        n = int(np.ceil(target_cluster * safety / y))
        if n > n_max:
            raise ValueError(
                f"preset {r!r} yielded {y*100:.1f}% in {probe_n} probe draws; "
                f"reaching a {target_cluster}-row cluster needs ~{n:,} draws, over "
                f"the n_max={n_max:,} guard. Loosen the preset, lower "
                f"target_cluster, or raise n_max deliberately."
            )
        sized[r] = n
        if verbose:
            print(f"  probe {r:8s}: {hits}/{probe_n} in-regime ({y*100:.1f}%) "
                  f"-> N={n:,}")
    return sized


def run_targeted_regime_scans(N_per_regime=None, regimes=('metal', 'surface', 'oxide'),
                              seed=42, wrapper=None, save_dir=None,
                              presets=None, min_cluster=300, verbose=True,
                              target_cluster=None, probe_n=250, **scan_kw):
    """
    Phase 1: one LHS scan per regime over its targeted preset, keeping
    the in-regime rows (argmax label). Feeds Route B (given-data).

    Parameters
    ----------
    presets : {regime: {param: [lo, hi]}}, optional
        Targeted ranges per regime. Defaults to REGIME_PRESETS (L5L6); pass
        REGIME_PRESETS_L5 together with regimes=REGIME_LABELS_L5 and
        wrapper=level5_model_wrapper to run the no-surface model instead.
    **scan_kw
        Forwarded to run_global_lhs_scan — e.g. output_fields / label_fields,
        which differ between the two model levels.

    Returns
    -------
    clusters : {regime: cluster_df}   in-regime rows only (regime == target preset)
    scans    : {regime: full_scan_df} every draw from that preset (for yield diagnostics)
    master   : DataFrame              all clusters concatenated (+ 'target_preset' col)
    yields   : {regime: in_regime_fraction}
    """
    if presets is None:
        presets = REGIME_PRESETS
    if N_per_regime is None:
        # Measure each preset's yield, then size the run from it. Prefer this to a
        # hardcoded table: it stays correct when ranges, presets, material or
        # temperature change, none of which a cached yield notices.
        if target_cluster is None:
            target_cluster = TARGET_CLUSTER_SIZE
        if verbose:
            print(f"--- sizing probe ({probe_n} draws/regime, "
                  f"target {target_cluster} per cluster) ---")
        N_per_regime = size_draws_for_target(
            presets, regimes, target_cluster=target_cluster, probe_n=probe_n,
            seed=seed, wrapper=wrapper, verbose=verbose, **scan_kw)
    elif isinstance(N_per_regime, int):
        N_per_regime = {r: N_per_regime for r in regimes}

    missing = [r for r in regimes if r not in presets]
    if missing:
        raise KeyError(f"no preset for regime(s) {missing}; presets has {list(presets)}")

    clusters, scans, yields = {}, {}, {}
    for i, r in enumerate(regimes):
        if verbose:
            print(f"\n--- targeted scan: {r} (N={N_per_regime[r]}) ---")
        df, _ = run_global_lhs_scan(presets[r], N_per_regime[r], seed=seed,
                                    wrapper=wrapper, verbose=False, **scan_kw)
        if save_dir:
            # The stamp claims SCAN_VERSION only once the last scan is written,
            # so an interrupted batch never passes a notebook's cache check.
            _save_scan(df, os.path.join(save_dir, f"scan_{r}.csv"),
                       complete=(i == len(regimes) - 1))
        df['target_preset'] = r
        cluster = df[df['regime'] == r].reset_index(drop=True)
        clusters[r], scans[r] = cluster, df
        yields[r] = len(cluster) / len(df) if len(df) else 0.0
        if verbose:
            print(f"  yield: {len(cluster)}/{len(df)} in-regime ({yields[r]*100:.1f}%)")
            if len(cluster) < min_cluster:
                print(f"  ⚠ '{r}' cluster {len(cluster)} < {min_cluster} — raise N_per_regime['{r}'].")

    master = pd.concat([clusters[r] for r in regimes], ignore_index=True)
    return clusters, scans, master, yields


def load_regime_scans(save_dir, regimes=('metal', 'surface', 'oxide')):
    """
    Reload scans saved by run_targeted_regime_scans(save_dir=...) and rebuild the
    clusters/master structures — so an analysis can reuse cached model evaluations
    instead of re-running the (expensive) scans.

    Returns (clusters, scans, master) matching run_targeted_regime_scans' first three.
    """
    scans, clusters = {}, {}
    for r in regimes:
        path = os.path.join(save_dir, f'scan_{r}.csv')
        df = pd.read_csv(path)
        # '' round-trips through CSV as NaN; scans older than the column lack it
        df['error'] = df['error'].fillna('') if 'error' in df else ''
        scans[r] = df
        clusters[r] = df[df['regime'] == r].reset_index(drop=True)
    master = pd.concat([clusters[r] for r in regimes], ignore_index=True)
    return clusters, scans, master


# -----------------------------------------------------------------------------
# Phase 2 Route B — given-data sensitivity on the true clusters (PAWN + delta)
# -----------------------------------------------------------------------------

def _givendata_problem(X, names):
    """Problem dict for given-data analyzers; bounds from the data (epsilon-guarded)."""
    lo, hi = X.min(axis=0), X.max(axis=0)
    bounds = []
    for j in range(len(names)):
        a, b = float(lo[j]), float(hi[j])
        if b <= a:
            b = a + (abs(a) if a != 0 else 1.0) * 1e-9
        bounds.append([a, b])
    return {'num_vars': len(names), 'names': list(names), 'bounds': bounds}


def givendata_sensitivity_by_regime(clusters, param_names, output_metrics=REGIME_SA_METRICS,
                                    methods=('pawn', 'delta'), pawn_S=10,
                                    delta_resamples=100, seed=42,
                                    log_metrics=LOG_METRICS_DEFAULT, n_dummy=20,
                                    verbose=True, n_jobs=None,
                                    logit_metrics=LOGIT_METRICS_DEFAULT):
    """
    Route B (primary): for each (regime, metric), run PAWN and Borgonovo-delta on the
    TRUE in-regime cluster — valid on arbitrary scattered points, zero new model evals.

    n_dummy : int
        Number of DUMMY inputs (uniform random columns the model never saw) appended
        to X purely to measure each estimator's noise floor. delta is biased positive
        for an irrelevant input, and that bias barely shrinks with n (~0.08 at
        n=1500, ~0.07 at n=6000), so without this an entire table of noise reads as
        a ranking. PAWN's floor does shrink, roughly as 1/sqrt(n). Each entry gains
        'floor' (max dummy delta) and 'floor_pawn' (max dummy PAWN median); treat a
        parameter not clearly above both as unresolved. The floor is a maximum over
        the dummies, so it rises with n_dummy: compare floors only between runs
        that used the same n_dummy. Default 20. Set 0 to disable.
    log_metrics, logit_metrics : sequences of metric names
        Analysed as log10(Y) and log10(Y / (1 - Y)) respectively; any other metric
        is analysed as it is. A metric spanning decades must be transformed: δ
        integrates a KDE of Y on a 100-point grid, and a density spike narrower
        than one grid step makes the integral, and δ, far exceed 1. An entry
        whose δ still leaves [0, 1] gets NaN indices and a warning.

    Notes
    -----
    These indices are REGIONAL. Each cluster is the set of draws, from one
    regime's preset ranges, that the model put in that regime, so an index
    answers "within this regime, under this preset, how much does the output
    depend on this input?" It is conditional on the preset ranges (a pinned or
    narrowed input has little room to matter) and on a selection made on the
    model's output, which also makes the inputs within a cluster statistically
    dependent, whereas the LHS drew them independently. Pass the full preset
    scans (``scans`` from run_targeted_regime_scans) to the same function to get
    the preset-wide indices without that selection, for comparison.

    Returns
    -------
    dict
        Nested as ``{regime: {metric: {'n': int, 'floor': float, 'pawn': Si_pawn,
        'delta': Si_delta}}}``. An entry carries ``'skipped'`` instead of indices
        if the cluster is too small or degenerate.
    """
    param_names = list(param_names)
    dummy_names = [f'_dummy_{i}' for i in range(n_dummy)]
    results, jobs = {}, []
    for reg, cdf in clusters.items():
        X = cdf[param_names].to_numpy(dtype=float)
        if n_dummy:
            rng = np.random.default_rng(seed)
            X = np.column_stack([X, rng.uniform(0.0, 1.0, (len(X), n_dummy))])
        problem = _givendata_problem(X, param_names + dummy_names)
        results[reg] = {}
        for m in output_metrics:
            Y = cdf[m].to_numpy(dtype=float)
            use_log = m in log_metrics
            use_logit = m in logit_metrics and not use_log
            mask = np.isfinite(Y)
            if use_log:
                mask &= Y > 0
            elif use_logit:
                mask &= (Y > 0) & (Y < 1)
            Xv, Yv = X[mask], Y[mask]
            if use_log:
                Yv = np.log10(Yv)
            elif use_logit:
                Yv = np.log10(Yv / (1.0 - Yv))
            entry = {'n': int(mask.sum()), 'log': use_log, 'logit': use_logit}
            results[reg][m] = entry
            if entry['n'] < 10 or np.ptp(Yv) == 0:
                entry['skipped'] = 'insufficient or degenerate output'
                if verbose:
                    print(f"  [{reg}/{m}] skipped ({entry['n']} pts)")
                continue
            jobs.append((reg, m, (problem, Xv, Yv, tuple(methods), pawn_S,
                                  delta_resamples, seed)))

    # One SALib call per (regime, metric). Each seeds its own random state, so
    # running them in worker processes gives exactly the serial numbers.
    n_jobs = default_n_jobs() if n_jobs is None else max(1, int(n_jobs))
    n_jobs = min(n_jobs, len(jobs))
    if n_jobs <= 1:
        outs = [_analyze_entry(*a) for _, _, a in jobs]
    else:
        with _worker_pool(n_jobs) as pool:
            outs = list(pool.map(_analyze_entry, *zip(*[a for _, _, a in jobs])))

    for (reg, m, _), out in zip(jobs, outs):
        entry = results[reg][m]
        entry.update(out)
        # δ is half an L1 distance between densities, so it lies in [0, 1]. Outside
        # that, the KDE integration has failed (see logit_metrics) and every δ in
        # the entry, the floor included, is unreliable: blank them, don't rank them.
        if 'delta' in entry and np.nanmax(entry['delta']['delta']) > 1.0:
            import warnings
            warnings.warn(f"[{reg}/{m}] delta reached "
                          f"{np.nanmax(entry['delta']['delta']):.3g} > 1: the density "
                          f"estimate failed; delta set to NaN. Transform the metric "
                          f"(log_metrics / logit_metrics).", RuntimeWarning)
            for k in ('delta', 'delta_conf'):
                entry['delta'][k] = np.full(len(entry['delta'][k]), np.nan)
        # Noise floor = the best score any dummy achieved. Indices for the real
        # parameters are trimmed back to param_names so every downstream
        # consumer still sees exactly the parameters it asked for.
        if n_dummy and 'delta' in entry:
            d_all = np.asarray(entry['delta']['delta'])
            entry['floor'] = float(np.max(d_all[len(param_names):]))
        if n_dummy and 'pawn' in entry:
            p_all = np.asarray(entry['pawn']['median'])
            entry['floor_pawn'] = float(np.max(p_all[len(param_names):]))
        for meth, keys in (('pawn', ('median', 'mean', 'minimum', 'maximum', 'CV')),
                           ('delta', ('delta', 'delta_conf', 'S1', 'S1_conf'))):
            if n_dummy and meth in entry:
                for k in keys:
                    if k in entry[meth]:
                        entry[meth][k] = np.asarray(entry[meth][k])[:len(param_names)]
                entry[meth]['names'] = list(param_names)
        if verbose:
            top, floor = '', entry.get('floor', np.nan)
            if 'delta' in entry:
                d = np.asarray(entry['delta']['delta'])
                top = f"{param_names[int(np.argmax(d))]} ({np.max(d):.3f})"
            print(f"  [{reg}/{m}] n={entry['n']:5d}  floor δ={floor:.3f} "
                  f"PAWN={entry.get('floor_pawn', np.nan):.3f}  top-δ: {top}")
    return results


def _analyze_entry(problem, X, Y, methods, pawn_S, delta_resamples, seed):
    """PAWN and/or delta for one (regime, metric); the unit of parallel work."""
    out = {}
    if 'pawn' in methods:
        out['pawn'] = pawn_analyzer.analyze(problem, X, Y, S=pawn_S, seed=seed)
    if 'delta' in methods:
        out['delta'] = delta_analyzer.analyze(problem, X, Y,
                                              num_resamples=delta_resamples,
                                              conf_level=0.95, seed=seed,
                                              print_to_console=False)
    return out


def summarize_givendata(results, param_names):
    """Flatten Route-B results into a tidy long DataFrame for tables/heatmaps."""
    param_names = list(param_names)
    rows = []
    for reg, by_m in results.items():
        for m, entry in by_m.items():
            if 'skipped' in entry:
                continue
            pawn_med = (np.asarray(entry['pawn']['median']) if 'pawn' in entry
                        else np.full(len(param_names), np.nan))
            delta = (np.asarray(entry['delta']['delta']) if 'delta' in entry
                     else np.full(len(param_names), np.nan))
            s1 = (np.asarray(entry['delta']['S1']) if 'delta' in entry
                  else np.full(len(param_names), np.nan))
            floor = entry.get('floor', np.nan)
            floor_p = entry.get('floor_pawn', np.nan)
            for j, p in enumerate(param_names):
                rows.append({'regime': reg, 'metric': m, 'parameter': p,
                             'pawn_median': pawn_med[j], 'delta': delta[j],
                             'S1_givendata': s1[j], 'n': entry['n'],
                             # dummy-parameter noise floor and this parameter's
                             # margin over it — <=1 means "not resolved"
                             'floor': floor,
                             'delta_over_floor': (delta[j] / floor
                                                  if floor and np.isfinite(floor)
                                                  else np.nan),
                             'floor_pawn': floor_p,
                             'pawn_over_floor': (pawn_med[j] / floor_p
                                                 if floor_p and np.isfinite(floor_p)
                                                 else np.nan)})
    return pd.DataFrame(rows)


def plot_givendata_results(results, regime, output_metric, param_names, top_n=15, show=True,
                           temperature=None):
    """Bars of Borgonovo delta (with its 95 % confidence interval) and of the PAWN median for one
    regime and metric, the top_n parameters by delta, each value written at its bar's end.

    Returns a list of calculations.figures.Panel: 'delta' and 'pawn' (whichever were computed);
    an empty list for a skipped regime. temperature: the scan temperature, for the captions.

    An undefined index (NaN: not computed, or a delta outside [0, 1], which
    givendata_sensitivity_by_regime blanks) is not a zero: it is left out of the ranking and the
    bars, and the caption says how many were. A panel with no defined value is not drawn.
    """
    from calculations import house_style as hs
    from calculations.figures import Panel
    entry = results[regime][output_metric]
    if 'skipped' in entry:
        print(f"[{regime}/{output_metric}] skipped: {entry['skipped']}")
        return []
    names = list(param_names)
    pawn_med = np.asarray(entry['pawn']['median'], dtype=float) if 'pawn' in entry else None
    delta = np.asarray(entry['delta']['delta'], dtype=float) if 'delta' in entry else None
    delta_conf = np.asarray(entry['delta']['delta_conf'], dtype=float) if 'delta' in entry else None
    rank, by = (delta, r"$\delta$") if delta is not None else (pawn_med, "the PAWN median")
    if pawn_med is not None and not np.isfinite(rank).any():
        rank, by = pawn_med, r"the PAWN median ($\delta$ is undefined for every parameter)"
    defined = np.flatnonzero(np.isfinite(rank))         # NaN would sort as the largest
    order = defined[np.argsort(rank[defined])[::-1]][:top_n]
    colour = _regime_colour(regime)
    quantity = (rf"$\log_{{10}}$ of the {METRIC_WORDS.get(output_metric, output_metric)}" if entry.get('log')
                else f"the {METRIC_WORDS.get(output_metric, output_metric)}")
    wall = _wall(results.keys())                         # the regimes present tell the level
    where = (f"{wall}, for the {_regime_name(regime).lower()} samples ($n$ = {_count(entry['n'])})"
             f"{_at(temperature)}")
    panels = []
    for name, values, err, xlabel, words in (
            ('delta', delta, delta_conf, r"Borgonovo $\delta$", r"Borgonovo moment-independent $\delta$"),
            ('pawn', pawn_med, None, "PAWN median", "PAWN median (Kolmogorov--Smirnov statistic)")):
        if values is None:
            continue
        rows = np.array([i for i in order if np.isfinite(values[i])], dtype=int)[::-1]   # largest at the top
        if not len(rows):
            print(f"[{regime}/{output_metric}] {name}: no defined value, not drawn")
            continue
        n_undefined = int((~np.isfinite(values)).sum())
        fig, ax = hs.new_figure()
        y = np.arange(len(rows))
        ax.barh(y, values[rows], height=0.65, color=colour, edgecolor="black", linewidth=1.5, zorder=3,
                xerr=err[rows] if err is not None else None,
                error_kw=dict(ecolor="black", elinewidth=2.2, capsize=5, capthick=2.2))
        ends = values[rows] + (np.nan_to_num(err[rows]) if err is not None else 0)
        for yi, v, e in zip(y, values[rows], ends):
            ax.annotate(f"{v:.3f}", (e, yi), xytext=(6, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=hs.ANNOT_PT, fontweight="bold", color="black", zorder=6)
        ax.set_yticks(y, [param_label(names[i]) for i in rows])
        ax.tick_params(axis="y", which="both", length=0)
        ax.set_ylim(-0.6, len(rows) - 0.4)
        ax.set_xlim(0, np.nanmax(ends) * 1.28)
        ax.set_xlabel(xlabel)
        conf = (r" Error bars: the 95~\% confidence interval of $\delta$ from bootstrap resampling."
                if err is not None else "")
        top = names[rows[-1]]
        caption = (rf"{words} of {quantity} through {where}: the {len(rows)} largest of {len(names)} parameters, "
                   rf"ranked by {by}, each value at the end of its bar. The largest is {param_label(top)} "
                   rf"({values[rows[-1]]:.3f}).{conf}"
                   + (f" {n_undefined} of the {len(names)} parameters have no defined value and are not ranked."
                      if n_undefined else ""))
        panels.append(Panel(name, fig, ax, caption))
    _show(show)
    return panels


# -----------------------------------------------------------------------------
# Phase 3 — cross-regime comparison reporting
# -----------------------------------------------------------------------------

def _column_normalize(mat):
    """
    Divide every column of ``mat`` by its own maximum, so each column peaks at 1.0.

    Columns whose max is non-finite or <= 0 are left untouched — max-division is
    meaningless there (relevant for 'S1_givendata', which can come out slightly
    negative on scattered data).
    """
    out = mat.astype(float).copy()
    for c in out.columns:
        col = out[c].to_numpy(dtype=float)
        mx = np.nanmax(col) if np.isfinite(col).any() else np.nan
        if np.isfinite(mx) and mx > 0:
            out[c] = out[c] / mx
    return out


def regime_comparison_matrix(givendata_results, output_metric, param_names,
                             index='delta', top_union=12, normalize=None):
    """
    Build a (parameter × regime) matrix of a chosen Route-B index for one metric,
    restricted to the union of each regime's top-``top_union`` parameters.

    index : 'delta' | 'pawn_median' | 'S1_givendata'

    normalize : None (raw values) | 'column' (divide each column by its own max,
        so every regime peaks at 1.0 and rows read as *relative* importance
        within that regime). The top-``top_union`` selection always uses the raw
        values, so the same parameters appear either way; only the row ordering
        (by row mean) shifts, since it is computed on whatever is returned.

    Returns the DataFrame (params as rows, regimes as columns).
    """
    df = summarize_givendata(givendata_results, param_names)
    df = df[df['metric'] == output_metric]
    if df.empty:
        return df

    union = set()
    for reg, sub in df.groupby('regime'):
        union |= set(sub.nlargest(top_union, index)['parameter'])

    mat = (df[df['parameter'].isin(union)]
           .pivot(index='parameter', columns='regime', values=index))
    if normalize == 'column':
        mat = _column_normalize(mat)
    elif normalize not in (None, False):
        raise ValueError(f"normalize must be None or 'column', got {normalize!r}")
    # order rows by overall importance (row mean)
    mat = mat.reindex(mat.mean(axis=1).sort_values(ascending=False).index)
    return mat


def plot_regime_comparison_heatmap(givendata_results, output_metric, param_names,
                                   index='delta', top_union=12, normalize='column',
                                   show_raw=True, show=True, temperature=None):
    """
    Heatmap of a Route-B index across regimes (rows = parameters, columns = regimes), shaded white
    to blue.

    normalize : 'column' (default) shades each cell, and writes it as the large number, by its
        column-normalized value, so every regime spans a full 0->1 scale and within-regime contrast
        is visible. Without this, the dominant parameter (usually ``temperature``) saturates the
        single global scale and everything else reads white. Pass None for the raw values.
    show_raw : when normalizing, also write the raw value small in each cell's upper-right corner,
        so absolute magnitude is not lost.

    Returns a list with one calculations.figures.Panel, named after the metric; an empty list
    when there is nothing to draw. temperature: the scan temperature, for the caption.
    """
    from matplotlib.colors import LinearSegmentedColormap
    from calculations import house_style as hs
    from calculations.figures import Panel
    raw = regime_comparison_matrix(givendata_results, output_metric, param_names,
                                   index=index, top_union=top_union)
    if raw.empty:
        print(f"No data for metric '{output_metric}'.")
        return []
    regs = _regime_order(raw.columns) + [r for r in raw.columns if r not in _regime_order(raw.columns)]
    raw = raw[regs]
    normalized = (normalize == 'column')
    if normalized:
        colour_mat = _column_normalize(raw)
        # re-order rows on the normalized values, then keep raw in lockstep
        colour_mat = colour_mat.reindex(colour_mat.mean(axis=1).sort_values(ascending=False).index)
        raw = raw.reindex(colour_mat.index)
        shade = colour_mat.values
    else:
        colour_mat = raw
        top = np.nanmax(raw.values)
        shade = raw.values / top if np.isfinite(top) and top > 0 else raw.values
        show_raw = False
    heat = LinearSegmentedColormap.from_list("white_to_blue", ["#FFFFFF", hs.COLOURS["sky"], hs.COLOURS["blue"]])
    n_rows = colour_mat.shape[0]
    hs.use_style()
    fig, ax = plt.subplots(figsize=(180 * hs.MM, max(110, 22 + 13 * n_rows) * hs.MM))
    ax.imshow(shade, cmap=heat, vmin=0, vmax=1, aspect="auto")
    for i in range(n_rows):
        for j in range(len(regs)):
            v = colour_mat.values[i, j]
            if not np.isfinite(v):
                continue
            ax.text(j - (0.04 if show_raw else 0), i + (0.08 if show_raw else 0), f"{v:.2f}" if normalized else f"{v:.3f}",
                    ha="center", va="center", fontsize=hs.ANNOT_PT, fontweight="bold", color="black")
            if show_raw and np.isfinite(raw.values[i, j]):
                ax.text(j + 0.46, i - 0.44, f"{raw.values[i, j]:.3f}", ha="right", va="top", fontsize=14,
                        color="black")
    ax.set_xticks(range(len(regs)), [str(r).capitalize() for r in regs])   # short: the columns are narrow
    ax.set_xlabel("Regime cluster")
    ax.set_yticks(range(n_rows), [param_label(p) for p in colour_mat.index])
    ax.tick_params(which="both", length=0)
    ax.minorticks_off()
    for k in range(n_rows + 1):
        ax.axhline(k - 0.5, color="white", lw=2.2)
    for k in range(len(regs) + 1):
        ax.axvline(k - 0.5, color="white", lw=2.2)
    words = {'delta': r"Borgonovo moment-independent sensitivity $\delta$",
             'pawn_median': "PAWN median (Kolmogorov--Smirnov statistic)",
             'S1_givendata': r"first-order index $S_1$ (given data)"}.get(index, index)
    logged = any(givendata_results.get(r, {}).get(output_metric, {}).get('log') for r in regs)
    quantity = (rf"$\log_{{10}}$ of the {METRIC_WORDS.get(output_metric, output_metric)}" if logged
                else f"the {METRIC_WORDS.get(output_metric, output_metric)}")
    counts = {r: givendata_results[r][output_metric]['n'] for r in regs
              if 'n' in givendata_results.get(r, {}).get(output_metric, {})}
    if normalized:
        how = ("Large numbers and shading: the index as a fraction of the largest in the same regime (column), "
               "so the strongest parameter of each regime reads 1.00"
               + ("; small numbers in the corner: the index itself" if show_raw else "") + ".")
    else:
        how = "Numbers: the index itself; shading: the index as a fraction of the largest in the figure."
    caption = (rf"{words} of {quantity} through {_wall(regs)}{_at(temperature)}, for the {n_rows} parameters among "
               rf"the top {top_union} of any regime. {how} Columns: "
               + hs.tex_join([f"{r} ({_regime_name(r).lower()})" for r in regs]) + "."
               + (f" Samples per regime: {_counts_text(counts)}." if counts else ""))
    _show(show)
    return [Panel(output_metric, fig, ax, caption)]


# =============================================================================
# PARALLEL-COORDINATES PLOTS (Plotly) — interactive views of the regime data
# Plotly is imported lazily so the module never hard-requires it.
# =============================================================================

# Canonical ordering/colour per regime across BOTH model levels: 'surface' only
# occurs at L5L6, 'defect' only at L5.
REGIME_COLOR_CODE   = {'surface': 0, 'oxide': 1, 'metal': 2, 'defect': 3}
_REGIME_BAND_COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']


def _regime_colorbar(labels):
    """Discrete colorscale + colorbar ticks for exactly the regimes present.

    Codes are compacted to 0..n-1 rather than reusing REGIME_COLOR_CODE's absolute
    codes: an L5 run ('oxide','metal','defect' -> 1,2,3) would otherwise leave an
    empty band at 0 and shift every colour off its label.

    Returns (code_map, colorscale, tickvals, ticktext); pair with
    cmin=-0.5, cmax=len(tickvals)-0.5 so each code centres in its band.
    """
    present = [r for r in REGIME_COLOR_CODE if r in set(labels)]
    n = max(len(present), 1)
    code, scale = {}, []
    for i, r in enumerate(present):
        code[r] = i
        c = _REGIME_BAND_COLORS[REGIME_COLOR_CODE[r] % len(_REGIME_BAND_COLORS)]
        scale += [[i / n, c], [(i + 1) / n - 1e-9, c]]
    if scale:
        scale[-1][0] = 1.0
    return code, scale, list(range(n)), present


def top_drivers(routeB_df, regime, metric='flux', k=6, by='delta'):
    """Pick a regime's top-k driver parameters from the Route-B tidy table."""
    sub = routeB_df[(routeB_df['regime'] == regime) & (routeB_df['metric'] == metric)]
    return sub.nlargest(k, by)['parameter'].tolist()


def _pcp_axis(df, col, log_dims):
    """Return (values, label) for one PCP axis; log10-transform if col in log_dims."""
    v = df[col].to_numpy(dtype=float)
    if col in log_dims:
        pos = v > 0
        lv = np.full_like(v, np.nan)
        lv[pos] = np.log10(v[pos])
        if not pos.all():
            lv[~pos] = np.nanmin(lv) if pos.any() else 0.0
        return lv, f'log10({col})'
    return v, col


def parallel_coordinates_samples(df, dimensions, color_by='regime', log_dims=(),
                                 title='', save_html=None,
                                 width=None, height=520, labelangle=30):
    """
    Per-sample parallel-coordinates plot (covers views A/B/D).

    dimensions : list of column names → one axis each (heavy-tailed ones listed in
                 ``log_dims`` are shown as log10).

    color_by   : 'regime' → discrete colouring (surface/oxide/metal); otherwise a
                 numeric column ('flux'/'permeability' are coloured on log10).

    save_html  : optional path to write a standalone interactive HTML.

    width      : figure width in px; default scales with the number of axes so the
                 axis titles don't overlap. height/labelangle tune layout.
    """
    import plotly.graph_objects as go

    log_dims = set(log_dims)
    dims = [dict(label=lbl, values=vals)
            for vals, lbl in (_pcp_axis(df, d, log_dims) for d in dimensions)]

    if color_by == 'regime':
        cmap, cscale, tickvals, ticktext = _regime_colorbar(df['regime'])
        codes = df['regime'].map(cmap).to_numpy(dtype=float)
        line = dict(color=codes, colorscale=cscale,
                    cmin=-0.5, cmax=len(tickvals) - 0.5, showscale=True,
                    colorbar=dict(title='regime', tickvals=tickvals,
                                  ticktext=ticktext))
    else:
        clog = {color_by} if color_by in ('flux', 'permeability') else set()
        cvals, clbl = _pcp_axis(df, color_by, clog)
        line = dict(color=cvals, colorscale='Viridis', showscale=True,
                    colorbar=dict(title=clbl))

    # Only pin an explicit (wide) width when there are MANY axes (else the titles
    # collide). With few axes, leave width unset so the figure stays responsive and
    # fills the cell/page like before.
    if width is None and len(dims) > 7:
        width = 135 * len(dims)
    fig = go.Figure(data=go.Parcoords(
        line=line, dimensions=dims,
        labelangle=labelangle, labelside='top',
        labelfont=dict(size=11), tickfont=dict(size=9), rangefont=dict(size=9)))
    layout = dict(title=title, font=dict(size=12), margin=dict(l=100, r=120, t=110, b=40))
    if width is not None:
        layout['width'] = width
        layout['height'] = height
    fig.update_layout(**layout)
    if save_html:
        fig.write_html(save_html)
    return fig


def parallel_coordinates_sensitivity(matrix_df, regimes=('metal', 'oxide', 'surface'),
                                     param_col='parameter', title='', save_html=None,
                                     top_n=None):
    """
    Sensitivity-shift PCP (view C): one line per PARAMETER, one axis per regime,
    axis value = the index in ``matrix_df`` (e.g. δ from compare_delta_flux.csv).

    A leftmost categorical axis labels each line with its parameter name (sorted by
    mean importance, highest at top) so individual lines are identifiable —
    go.Parcoords has no per-line legend/hover. Line colour = mean importance.
    ``top_n`` keeps only the most important N parameters to reduce clutter.
    """
    import plotly.graph_objects as go

    regs = [r for r in regimes if r in matrix_df.columns]
    df = matrix_df.copy()
    df['_imp'] = df[regs].mean(axis=1)
    df = df.sort_values('_imp', ascending=False)
    if top_n:
        df = df.head(top_n)

    params = df[param_col].astype(str).tolist()
    n = len(params)
    M = df[regs].to_numpy(dtype=float)
    lo, hi = float(np.nanmin(M)), float(np.nanmax(M))

    # Leftmost axis = parameter name (rank position; highest importance at the top),
    # so every line can be traced back to which parameter it is.
    rank = np.arange(n)[::-1]
    param_axis = dict(label=param_col, values=rank,
                      tickvals=list(rank), ticktext=params, range=[-0.5, n - 0.5])
    dims = [param_axis] + [dict(label=r, values=df[r].to_numpy(dtype=float),
                                range=[lo, hi]) for r in regs]
    line = dict(color=df['_imp'].to_numpy(dtype=float), colorscale='YlOrRd',
                showscale=True, colorbar=dict(title='mean<br>importance'))

    fig = go.Figure(data=go.Parcoords(
        line=line, dimensions=dims,
        labelangle=0, labelside='top',
        labelfont=dict(size=12), tickfont=dict(size=9), rangefont=dict(size=9)))
    fig.update_layout(title=title, font=dict(size=12),
                      height=max(500, 26 * n + 150),
                      margin=dict(l=175, r=120, t=80, b=40))
    if save_html:
        fig.write_html(save_html)
    return fig


# =============================================================================
# CONDITIONAL SWEEP — mechanistic complement to the given-data indices
#
# delta/PAWN answer "how much of the output spread does this input account for
# while everything else also varies". They cannot answer "if I increase this one
# parameter, does the output move, and by how much" — and Puy, Lo Piano & Saltelli
# (2020) show PAWN in particular cannot separate an input whose effect is purely
# interactive from a genuinely inert one. The conditional sweep answers the second
# question directly, so a below-floor index can be checked rather than assumed.
#
# Baselines are drawn FROM the regime cluster, not from one nominal point: a single
# one-at-a-time sweep explores a vanishing fraction of the space (Saltelli & Annoni
# 2010). The SPREAD of the response across baselines is the informative part — a
# wide spread IS the interaction, made visible.
#
# This is conditional, not a global index. Never report it as a sensitivity index.
# =============================================================================

def _sweep_grid(lo, hi, n):
    """Log grid when the range spans a decade or more, linear otherwise."""
    lo, hi = float(lo), float(hi)
    if lo > 0 and hi / lo >= 10.0:
        return np.logspace(np.log10(lo), np.log10(hi), n)
    return np.linspace(lo, hi, n)


# =============================================================================
# REGIME GEOMETRY PLOT — cluster projection in parameter space
# =============================================================================

def plot_regime_geometry(clusters, *, axes, log_x=False, log_y=False, drivers_of=None,
                         temperature=None, show=True):
    """Project the Phase 1 regime clusters onto two parameters.

    Every regime's points are scattered in its colour (rasterized: there are thousands) and
    outlined by a dashed box spanning the 10th to 90th percentile of the two plotted
    parameters, so cluster overlap (and the curvature of the true regime boundary) shows. The
    label next to each cluster (or a key below the plot) names each regime with its sample count.

    Parameters
    ----------
    clusters : dict[str, pd.DataFrame]
        {regime: cluster_df} from run_targeted_regime_scans / load_regime_scans.
    axes : (str, str)
        Two parameter names to project on.
    log_x, log_y : bool
        Log-scale the corresponding axis.
    drivers_of : str, optional
        The regime whose top-two delta drivers ``axes`` are, for the caption.
    temperature : float, optional
        The scan temperature, for the caption; read from the clusters when pinned.

    Returns a list with one calculations.figures.Panel, named 'clusters'.

    Examples
    --------
    >>> plot_regime_geometry(clusters, axes=('k_diss_ref', 'P_upstream'), log_x=True)
    >>> plot_regime_geometry(clusters, axes=regime_topk('metal')[:2], drivers_of='metal')
    """
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    from calculations import house_style as hs
    from calculations.figures import Panel
    # 'surface' only occurs at L5L6, 'defect' only at L5; regimes absent from `clusters` are skipped.
    regs = _regime_order(clusters) + [r for r in clusters if r not in _regime_order(clusters)]
    P1, P2 = axes
    if temperature is None:
        temperature = _pinned_temperature(clusters.values())
    fig, ax = hs.new_figure()
    handles, labels, colours, xs, ys = [], [], [], [], []
    for r in regs:
        sub = clusters[r]
        colour = _regime_colour(r)
        ax.scatter(sub[P1], sub[P2], s=10, color=colour, alpha=0.35, linewidths=0, rasterized=True, zorder=2)
        lo1, hi1 = sub[P1].quantile(0.10), sub[P1].quantile(0.90)
        lo2, hi2 = sub[P2].quantile(0.10), sub[P2].quantile(0.90)
        ax.add_patch(Rectangle((lo1, lo2), hi1 - lo1, hi2 - lo2, fill=False, edgecolor=colour, ls="--",
                               lw=3.0, zorder=4))
        handles.append(Line2D([], [], color=colour, ls="--", lw=3.0, marker="o", ms=9, mec=colour))
        labels.append(f"{_regime_name(r)}, $n$ = {len(sub):,}")
        colours.append(colour)
        xs.append(sub[P1].to_numpy(dtype=float))
        ys.append(sub[P2].to_numpy(dtype=float))
    x, y = np.concatenate(xs), np.concatenate(ys)
    # room around the data, so a box edge on a sampled range's end never hides under the frame
    if log_x and np.all(x[np.isfinite(x)] > 0):
        hs.set_log_x(ax, x, pad_decades=0.15, frac=0.06)
    else:
        span = np.nanmax(x) - np.nanmin(x) or 1.0
        ax.set_xlim(np.nanmin(x) - 0.06 * span, np.nanmax(x) + 0.06 * span)
    if log_y and np.all(y[np.isfinite(y)] > 0):
        hs.set_log_y(ax, y, pad_decades=0.15, frac=0.06)
    else:
        hs.set_linear_y(ax, y, frac=0.06)
    ax.set_xlabel(param_label(P1, unit=True))
    ax.set_ylabel(param_label(P2, unit=True))
    hs.labels_or_key(fig, ax, handles, labels, ncol=len(labels), colours=colours)
    whose = (f", the two parameters with the largest $\\delta$ for the flux of the "
             f"{_regime_name(drivers_of).lower()} samples" if drivers_of else "")
    units_note = ("" if (P1 in PARAM_UNITS and P2 in PARAM_UNITS) else
                  r" Axes without a unit are in the units of the study's study\_config.py.")
    caption = (rf"Every sample for {_wall(regs)}{_at(temperature)}, on {param_label(P1)} and {param_label(P2)}"
               rf"{whose}. Points are coloured by regime cluster; each dashed box spans the 10th to 90th percentile "
               rf"of its cluster on both parameters, so overlap between clusters shows. Samples per regime: "
               rf"{_counts_text({r: len(clusters[r]) for r in regs})}.{units_note}")
    _show(show)
    return [Panel("clusters", fig, ax, caption, x, y, keyed=True)]
