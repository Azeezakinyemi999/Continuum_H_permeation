"""The two-sided wall (calculations/two_sided.py) and its SA wrapper.

Every limit in which the two-sided wall is an existing level must reproduce that level:
no downstream oxide is Level 2b / 3 / 5 (Model 1) and L2b+L6 / L3+L6 / L5L6 (Model 2,
with instant downstream recombination); no oxide at all is Level 1. Beyond the limits:
reciprocity (reversed flow solves the original wall's own equations; near equilibrium
the wall conducts the same both ways), the columns <= mixed order in Model 1 and a Model 2
wall where it fails, the pinhole-overlap ordering, and degrees of rate control that sum to
1 and match d ln J / d ln k by finite differences.
"""
import math

import numpy as np
import pytest

from calculations.two_sided import (
    FacePath, LAYERS, column_weights, solve_columns, solve_mixed,
    solve_stack, solve_two_sided_wall, face_paths,
)
from calculations.interface_solver import calculate_oxide_metal_system
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
from calculations.permeation_calc import calculate_simple_metal_flux
from calculations.surface_kinetics import (
    solve_steady_state_flux_direct, calculate_full_model_flux_L346_v2,
    solve_steady_state_flux_L1L6,
)

METAL = {'D_metal': 1e-10, 'K_s_metal': 0.5, 'thickness': 1e-3}
OX = {'D_ox': 1e-18, 'K_ox': 0.2, 'thickness': 1e-6}
OX_THIN = {'D_ox': 1e-16, 'K_ox': 0.2, 'thickness': 1e-8}
KIN = {'k_diss': 1e-8, 'K_eq': 1e-3}
MKIN = {'k_diss': 3e-9, 'K_eq': 1e-2}
DEFECTS = {'pinhole': 0.01, 'crack': 0.005, 'grain_boundary': 0.005,
           'thickness_factor': 0.1, 'diffusivity_factor': 10.0}
PRESSURES = [1e-6, 1e-2, 1e2, 1e5, 1e7]
BARE_DN = {}   # no oxide; in Model 2 also no kinetics = instant recombination


def gas(P):
    return {'P_H2': P}


def metal_props():
    return {'D_metal': METAL['D_metal'], 'K_s_metal': METAL['K_s_metal'],
            'thickness': METAL['thickness']}


# ---------------------------------------------------------------------------------
# Limits: the existing levels
# ---------------------------------------------------------------------------------

@pytest.mark.parametrize("P", PRESSURES)
def test_no_oxide_is_level1(P):
    ref = calculate_simple_metal_flux(METAL['D_metal'], METAL['K_s_metal'],
                                      METAL['thickness'], P, 0.0)['flux']
    for model in (1, 2):
        for combine in ('columns', 'mixed'):
            r = solve_two_sided_wall(gas(P), gas(0.0), {}, {}, METAL, model, combine)
            assert r['flux'] == pytest.approx(ref, rel=1e-12)


@pytest.mark.parametrize("P", PRESSURES)
def test_upstream_oxide_only_is_level2b(P):
    ref = calculate_oxide_metal_system(P, 0.0, OX, metal_props())['flux']
    for combine in ('columns', 'mixed'):
        r = solve_two_sided_wall(gas(P), gas(0.0), {'oxide': OX}, BARE_DN, METAL, 1, combine)
        assert r['flux'] == pytest.approx(ref, rel=1e-9)


@pytest.mark.parametrize("P", [1e-3, 1e2, 1e5])
def test_columns_with_upstream_defects_is_level3(P):
    ref = calculate_parallel_path_flux(
        P, 0.0, OX, metal_props(),
        {'area_fraction': 0.02, 'type': 'mixed', 'thickness_factor': 0.1,
         'diffusivity_factor': 10.0,
         'components': {'pinholes': 0.01, 'cracks': 0.005, 'grain_boundaries': 0.005}},
    )['flux_total']
    r = solve_columns(gas(P), gas(0.0), {'oxide': OX, 'defects': DEFECTS}, BARE_DN, METAL, 1)
    assert r['flux'] == pytest.approx(ref, rel=1e-9)


@pytest.mark.parametrize("P", [1e-4, 1.0, 1e5])
def test_model2_upstream_oxide_only_is_L2bL6(P):
    ref = solve_steady_state_flux_direct(P, 0.0, METAL['thickness'], KIN['k_diss'],
                                         KIN['K_eq'], OX['D_ox'], OX['K_ox'],
                                         OX['thickness'], METAL['D_metal'],
                                         METAL['K_s_metal'])
    for combine in ('columns', 'mixed'):
        r = solve_two_sided_wall(gas(P), gas(0.0), {'oxide': OX, 'kinetics': KIN},
                                 BARE_DN, METAL, 2, combine)
        assert r['flux'] == pytest.approx(ref['J_ss'], rel=1e-9)
    r = solve_columns(gas(P), gas(0.0), {'oxide': OX, 'kinetics': KIN}, BARE_DN, METAL, 2)
    assert r['X']['surface_up'] == pytest.approx(ref['resistances']['fraction_surface'],
                                                 rel=1e-9)
    assert r['X']['oxide_up'] == pytest.approx(ref['resistances']['fraction_oxide'], rel=1e-9)


@pytest.mark.parametrize("P", [1e-4, 1.0, 1e5])
def test_model2_bare_metal_is_L1L6(P):
    ref = solve_steady_state_flux_L1L6(P, 0.0, METAL['thickness'], MKIN['k_diss'],
                                       MKIN['K_eq'], METAL['D_metal'], METAL['K_s_metal'])
    r = solve_columns(gas(P), gas(0.0), {'metal_kinetics': MKIN}, BARE_DN, METAL, 2)
    assert r['flux'] == pytest.approx(ref['J_ss'], rel=1e-9)


@pytest.mark.parametrize("P", [1e-4, 1.0, 1e5])
def test_model2_columns_with_defects_is_L3L6(P):
    ref = calculate_full_model_flux_L346_v2(
        P, 0.0, METAL['thickness'], 873.0, KIN['k_diss'], KIN['K_eq'],
        OX['D_ox'], OX['K_ox'], OX['thickness'], METAL['D_metal'], METAL['K_s_metal'],
        {'grain_size': 1e-4, 'gb_type': 'LAGB'},
        {'pinhole': {'area_fraction': 0.01},
         'crack': {'area_fraction': 0.005, 'thickness_factor': 0.1},
         'grain_boundary': {'area_fraction': 0.005, 'diffusivity_factor': 10.0}},
        enable_gb_enhancement=False, k_diss_metal=MKIN['k_diss'], K_eq_metal=MKIN['K_eq'])
    face = {'oxide': OX, 'kinetics': KIN, 'metal_kinetics': MKIN, 'defects': DEFECTS}
    r = solve_columns(gas(P), gas(0.0), face, BARE_DN, METAL, 2)
    assert r['flux'] == pytest.approx(ref['J_total'], rel=1e-9)


def test_wrappers_reproduce_L5_and_L5L6_without_a_downstream_oxide():
    from calculations.sensitivity import (two_sided_model_wrapper, level5_model_wrapper,
                                          level5L6_model_wrapper)
    for pt in ({}, {'P_upstream': 1e-3}, {'temperature': 600.0, 'oxide_thickness': 1e-7}):
        assert (two_sided_model_wrapper({**pt, 'oxide_thickness_dn': 0.0}, model=1)['flux']
                == pytest.approx(level5_model_wrapper(pt)['flux'], rel=1e-9))
        assert (two_sided_model_wrapper({**pt, 'oxide_thickness_dn': 0.0,
                                         'downstream_recombination': 'instant'},
                                        model=2)['flux']
                == pytest.approx(level5L6_model_wrapper(pt)['flux'], rel=1e-9))


# ---------------------------------------------------------------------------------
# Two-sided physics
# ---------------------------------------------------------------------------------

def test_fast_metal_gives_two_henry_layers_in_series():
    fast = {'D_metal': 1.0, 'K_s_metal': 1.0, 'thickness': 1e-3}
    A = OX['D_ox'] * OX['K_ox'] / OX['thickness']
    A2 = OX_THIN['D_ox'] * OX_THIN['K_ox'] / OX_THIN['thickness']
    for P in (1e-2, 1e5):
        r = solve_columns(gas(P), gas(0.0), {'oxide': OX}, {'oxide': OX_THIN}, fast, 1)
        assert r['flux'] == pytest.approx(P / (1 / A + 1 / A2), rel=1e-6)


RECIP_UP = {'oxide': OX, 'kinetics': KIN, 'metal_kinetics': MKIN, 'defects': DEFECTS}
RECIP_DN = {'oxide': OX_THIN, 'kinetics': {'k_diss': 1e-9, 'K_eq': 1e-2},
            'metal_kinetics': MKIN, 'defects': {'pinhole': 0.003}}


def _balance_errors(J, s_up, s_dn, paths_up, paths_dn, b):
    """Relative misfit of J against each of the wall's three balance equations.

    ``paths_*`` are ``[(fraction, FacePath)]`` of the ORIGINAL wall. A pinned face
    (Model 1 pinhole) has no J(s); it must sit at sqrt(P) instead.
    """
    err = [abs(b * (s_up - s_dn) / J - 1)]
    for paths, s, sign in ((paths_up, s_up, 1.0), (paths_dn, s_dn, -1.0)):
        pinned = [p for _, p in paths if p.pinned]
        if pinned:
            err.append(abs(s - pinned[0].sqrtP) / pinned[0].sqrtP)
        else:
            err.append(abs(sign * sum(f * p.J_of_s(s) for f, p in paths) / J - 1))
    return err


@pytest.mark.parametrize("model", [1, 2])
def test_reversed_flow_solves_the_original_walls_equations(model):
    """Flow from the downstream gas to the upstream one is solved as the mirror image.

    The mirror is checked against the ORIGINAL wall's face functions, not against a
    second call of the same mirror: every column, and the mixed wall, must satisfy
    J = j_up(s_up) = b (s_up - s_dn) = -j_dn(s_dn) with J < 0.
    """
    from calculations.two_sided import _metal_permeance
    g_up, g_dn = gas(10.0), gas(1e5)
    b = _metal_permeance(METAL)
    pu = face_paths(RECIP_UP, g_up, model)
    pd = face_paths(RECIP_DN, g_dn, model)
    by_u = {k: p for k, _, p in pu}
    by_d = {k: p for k, _, p in pd}

    c = solve_columns(g_up, g_dn, RECIP_UP, RECIP_DN, METAL, model)
    assert c['flux'] < 0
    for col in c['columns']:
        J = col['flux_per_area']
        assert J < 0
        err = _balance_errors(J, col['s_up'], col['s_dn'], [(1.0, by_u[col['up']])],
                              [(1.0, by_d[col['dn']])], b)
        assert max(err) < 1e-8, (col['up'], col['dn'], err)

    m = solve_mixed(g_up, g_dn, RECIP_UP, RECIP_DN, METAL, model)
    assert m['flux'] < 0
    err = _balance_errors(m['flux'], m['s_up'], m['s_dn'], [(f, p) for _, f, p in pu],
                          [(f, p) for _, f, p in pd], b)
    assert max(err) < 1e-8, err


@pytest.mark.parametrize("model", [1, 2])
@pytest.mark.parametrize("combine", ['columns', 'mixed'])
@pytest.mark.parametrize("P", [1e-2, 1e2, 1e5])
def test_near_equilibrium_the_wall_conducts_the_same_both_ways(model, combine, P):
    """Detailed balance: a small pressure difference either way gives equal and opposite
    fluxes, linear in the difference, and exactly zero at equal pressures.

    The reversed case goes through the mirror with the faces swapped, so this compares
    two different solves. A face function that breaks detailed balance at equilibrium,
    or a sign slip, shows up as an O(1) error; the true deviation is O(eps).
    """
    eps = 1e-5
    def J(P_dn):
        return solve_two_sided_wall(gas(P), gas(P_dn), RECIP_UP, RECIP_DN, METAL,
                                    model, combine)['flux']
    fwd, rev, fwd2 = J(P * (1 - eps)), J(P * (1 + eps)), J(P * (1 - 2 * eps))
    assert fwd > 0 > rev
    assert rev / fwd == pytest.approx(-1.0, abs=1e-3)
    assert fwd2 / fwd == pytest.approx(2.0, abs=1e-3)
    assert J(P) == 0.0


def test_model1_columns_never_exceed_mixed():
    """In Model 1 no wall has been found with J_mixed < J_columns (none of 16,000 random
    walls; this samples 200). Not a theorem: Rayleigh monotonicity is for linear
    networks, and the Henry oxide is quadratic in s. Model 2 does break it; see below."""
    model = 1
    rng = np.random.default_rng(1)
    for _ in range(200):
        def face():
            f = rng.uniform(0, 0.3, 3) * (rng.uniform(size=3) < 0.7)
            return {'oxide': {'D_ox': 10 ** rng.uniform(-20, -15), 'K_ox': 0.2,
                              'thickness': 10 ** rng.uniform(-8, -5)},
                    'defects': {'pinhole': f[0], 'crack': f[1], 'grain_boundary': f[2]},
                    'kinetics': {'k_diss': 10 ** rng.uniform(-12, -6), 'K_eq': 10 ** rng.uniform(-5, -1)},
                    'metal_kinetics': {'k_diss': 10 ** rng.uniform(-12, -6), 'K_eq': 10 ** rng.uniform(-5, -1)}}
        P = 10 ** rng.uniform(-4, 7)
        r = solve_two_sided_wall(gas(P), gas(0.0), face(), face(), METAL, model, 'both')
        assert r['flux'] > 0
        assert r['flux_mixed'] >= r['flux'] * (1 - 1e-9)


def test_model2_mixed_can_fall_below_columns():
    """Columns and mixed are limits, not bounds. This Model 2 wall (the worst of 16,000
    random ones) has J_mixed 4% below J_columns, while its mixed solution satisfies the
    three balance equations to better than 1e-10, so it is the model and not round-off.
    The shipped 316L study shows it too (pinhole map, effect-of-downstream-oxide.ipynb). If this
    starts failing, the order has changed and the docs' 'limits, not bounds' wording
    (docs/theory/two-sided-wall.md) needs revisiting."""
    from calculations.two_sided import _metal_permeance
    up = {'oxide': {'D_ox': 7.366e-17, 'K_ox': 0.2, 'thickness': 7.522e-8},
          'defects': {'crack': 0.2869},
          'kinetics': {'k_diss': 1.869e-12, 'K_eq': 0.02567},
          'metal_kinetics': {'k_diss': 2.288e-10, 'K_eq': 1.647e-5}}
    dn = {'oxide': {'D_ox': 3.039e-19, 'K_ox': 0.2, 'thickness': 4.248e-6},
          'defects': {'pinhole': 0.1148},
          'kinetics': {'k_diss': 6.894e-9, 'K_eq': 1.918e-4},
          'metal_kinetics': {'k_diss': 8.932e-12, 'K_eq': 0.04162}}
    g_up, g_dn = gas(4.136e6), gas(0.0)
    r = solve_two_sided_wall(g_up, g_dn, up, dn, METAL, 2, 'both')
    assert r['spread_ratio'] == pytest.approx(0.95989, rel=1e-4)
    m = solve_mixed(g_up, g_dn, up, dn, METAL, 2)
    err = _balance_errors(m['flux'], m['s_up'], m['s_dn'],
                          [(f, p) for _, f, p in face_paths(up, g_up, 2)],
                          [(f, p) for _, f, p in face_paths(dn, g_dn, 2)],
                          _metal_permeance(METAL))
    assert max(err) < 1e-9, err


def test_columns_equal_mixed_without_defects():
    for model in (1, 2):
        up = {'oxide': OX, 'kinetics': KIN}
        dn = {'oxide': OX_THIN, 'kinetics': KIN, 'metal_kinetics': MKIN}
        r = solve_two_sided_wall(gas(1e3), gas(0.0), up, dn, METAL, model, 'both')
        assert r['flux_mixed'] == pytest.approx(r['flux'], rel=1e-9)


def test_model1_pinhole_short_circuits_its_face_in_the_mixed_limit():
    with_pin = {'oxide': OX, 'defects': {'pinhole': 1e-6}}
    r = solve_mixed(gas(1e5), gas(0.0), with_pin, {'oxide': OX}, METAL, 1)
    assert r['pinned_up'] and r['s_up'] == math.sqrt(1e5)
    bare_up = solve_mixed(gas(1e5), gas(0.0), {}, {'oxide': OX}, METAL, 1)
    assert r['flux'] == pytest.approx(bare_up['flux'], rel=1e-12)


def test_pinhole_overlap_ordering():
    up = {'oxide': OX, 'defects': {'pinhole': 0.2}}
    dn = {'oxide': OX, 'defects': {'pinhole': 0.3}}
    J = {ov: solve_columns(gas(1e5), gas(0.0), up, dn, METAL, 1, ov)['flux']
         for ov in ('never', 'independent', 'aligned')}
    assert J['never'] < J['independent'] < J['aligned']


@pytest.mark.parametrize("overlap", ['independent', 'never', 'aligned'])
def test_column_weights_keep_both_faces_marginals(overlap):
    fu = {'intact': 0.7, 'crack': 0.1, 'pinhole': 0.2}
    fd = {'intact': 0.6, 'grain_boundary': 0.1, 'pinhole': 0.3}
    w = column_weights(fu, fd, overlap)
    assert all(v >= 0 for v in w.values())
    for u, f in fu.items():
        assert sum(v for (a, _), v in w.items() if a == u) == pytest.approx(f)
    for d, f in fd.items():
        assert sum(v for (_, b), v in w.items() if b == d) == pytest.approx(f)


def test_downstream_oxide_matters_and_independent_faces_differ():
    """The sponsor's question in one test: oxide position and asymmetry change the flux."""
    up_only = solve_columns(gas(1e5), gas(0.0), {'oxide': OX}, {}, METAL, 1)['flux']
    both = solve_columns(gas(1e5), gas(0.0), {'oxide': OX}, {'oxide': OX}, METAL, 1)['flux']
    dn_only = solve_columns(gas(1e5), gas(0.0), {}, {'oxide': OX}, METAL, 1)['flux']
    assert both < min(up_only, dn_only)
    assert dn_only != pytest.approx(up_only, rel=1e-3)


# ---------------------------------------------------------------------------------
# Degrees of rate control
# ---------------------------------------------------------------------------------

def _scaled(base, step, lam):
    """The same wall with one series step's rate scaled by lam."""
    up, dn, metal = (dict(base[0]), dict(base[1]), dict(base[2]))
    if step == 'metal':
        metal['D_metal'] *= lam
    side = up if step.endswith('_up') else dn
    if step.startswith('oxide'):
        side['oxide'] = {**side['oxide'], 'D_ox': side['oxide']['D_ox'] * lam}
    if step.startswith('surface'):
        side['kinetics'] = {**side['kinetics'], 'k_diss': side['kinetics']['k_diss'] * lam}
        side['metal_kinetics'] = {**side['metal_kinetics'],
                                  'k_diss': side['metal_kinetics']['k_diss'] * lam}
    return up, dn, metal


@pytest.mark.parametrize("model", [1, 2])
@pytest.mark.parametrize("P", [1e-2, 1e5])
def test_rate_control_sums_to_one_and_matches_finite_differences(model, P):
    up = {'oxide': OX, 'kinetics': KIN, 'metal_kinetics': MKIN, 'defects': DEFECTS}
    dn = {'oxide': {**OX, 'thickness': 3e-7}, 'kinetics': {'k_diss': 3e-10, 'K_eq': 1e-2},
          'metal_kinetics': MKIN, 'defects': {'crack': 0.02, 'pinhole': 0.01}}
    base = (up, dn, METAL)
    r = solve_columns(gas(P), gas(0.0), up, dn, METAL, model)
    assert sum(r['X'].values()) == pytest.approx(1.0, rel=1e-12)
    h = 1e-6
    for step in LAYERS:
        if model == 1 and step.startswith('surface'):
            assert r['X'][step] == 0.0
            continue
        Jp = solve_columns(gas(P), gas(0.0), *_scaled(base, step, 1 + h), model)['flux']
        Jm = solve_columns(gas(P), gas(0.0), *_scaled(base, step, 1 - h), model)['flux']
        fd = (math.log(Jp) - math.log(Jm)) / (math.log(1 + h) - math.log(1 - h))
        assert r['X'][step] == pytest.approx(fd, abs=1e-6)


def test_regime_follows_the_slow_step():
    slow_dn = {'oxide': {'D_ox': 1e-22, 'K_ox': 0.2, 'thickness': 1e-5}}
    r = solve_columns(gas(1e5), gas(0.0), {'oxide': OX_THIN}, slow_dn, METAL, 1)
    assert r['regime'] == 'oxide_dn'


# ---------------------------------------------------------------------------------
# Inputs and failures
# ---------------------------------------------------------------------------------

def test_bad_defect_inputs_raise():
    with pytest.raises(ValueError, match="sum"):
        face_paths({'oxide': OX, 'defects': {'pinhole': 0.7, 'crack': 0.5}}, gas(1.0), 1)
    with pytest.raises(ValueError, match="unknown"):
        face_paths({'oxide': OX, 'defects': {'pinholes': 0.1}}, gas(1.0), 1)


def test_wrapper_rejects_unknown_parameters():
    from calculations.sensitivity import two_sided_model_wrapper
    with pytest.raises(ValueError, match="not two-sided"):
        two_sided_model_wrapper({'oxide_thicknes_dn': 1e-6})


def test_other_gases_are_not_modelled():
    # Gases other than H2 were taken out (2026-11-29) until the Cantera microkinetic
    # results can be coupled in; a co-adsorbate pressure must not be silently ignored.
    from calculations.sensitivity import two_sided_model_wrapper
    with pytest.raises(ValueError, match="not two-sided"):
        two_sided_model_wrapper({'P_H2O_up': 1e3})


@pytest.mark.parametrize("model", [1, 2])
def test_wrapper_failure_returns_nan_and_undefined(model):
    from calculations.sensitivity import two_sided_model_wrapper
    with pytest.warns(RuntimeWarning, match="failed"):
        rec = two_sided_model_wrapper({'oxide_thickness_dn': 1e-6, 'f_pinhole_dn': 0.6,
                                       'f_crack_dn': 0.6}, return_full_record=True,
                                      model=model)
    assert np.isnan(rec['flux']) and np.isnan(rec['PRF'])
    assert rec['regime'] == 'undefined' and rec['error']
    assert rec['dominant_column'] == 'error'


def test_wrapper_record_is_complete_and_consistent():
    from calculations.sensitivity import (two_sided_model_wrapper,
                                          SCAN_OUTPUT_FIELDS_TWO_SIDED)
    rec = two_sided_model_wrapper({'oxide_thickness_dn': 1e-6},
                                  return_full_record=True, model=2)
    for k in SCAN_OUTPUT_FIELDS_TWO_SIDED:
        assert np.isfinite(rec[k]), k
    assert sum(rec[f'frac_{k}'] for k in LAYERS) == pytest.approx(1.0)
    assert rec['spread_ratio'] == pytest.approx(rec['flux_mixed'] / rec['flux'], rel=1e-12)
    assert rec['PRF'] == pytest.approx(rec['flux_bare_metal'] / rec['flux'])
    assert '/' in rec['dominant_column']


def test_solve_stack_flux_is_bounded_by_the_metal_alone():
    b = METAL['D_metal'] * METAL['K_s_metal'] / METAL['thickness']
    p_up = FacePath('oxide', 1e5, 2, conductance=1e-9, kinetics=KIN)
    p_dn = FacePath('bare', 0.0, 2, kinetics=MKIN)
    r = solve_stack(p_up, p_dn, b)
    assert 0 < r['flux'] < b * math.sqrt(1e5)
