"""Removing Levels 4-5 changed nothing but the metal microstructure.

``tests/baselines/phase6_gb_off.json`` was written by ``tests/baselines/make_phase6_baseline.py``
on the code before Levels 4-5 were removed (see its ``generated_at_commit``). Every input is in the
file, so this test does not depend on the active study's values.

* Levels 1, 2a, 2b, 3 and their Level 6 variants give the same permeability row and wall label.
* The Level 3 and Level 3+L6 SA wrappers, and the two two-sided wrappers, reproduce the old Level 5
  wrappers run with ``enable_gb_enhancement=False`` on every pinned row: every number to a relative
  1e-12 and every label exactly. A row that failed still fails, with the same NaN record; only the
  message may differ. The only fields not compared are the ones that described the grain-boundary
  enhancement (:data:`MICROSTRUCTURE_FIELDS`).

The 1e-12 holds on the pinned rows, not everywhere. The Level 3+L6 coverage is now solved by
``solve_coverage`` with its bracket ending at 1 - 1e-10; the old Level 5+L6 path ended it at
1 - 1e-12. Over 3,621 random draws the two agreed to 1e-12 except at the P_up = 1e7 Pa,
T = 1273 K corner, where they differ by up to 5e-12 relative (2026-12-26 review).
"""
import json
import math
import pathlib

import pytest

from calculations import permeability as perm
from calculations import sensitivity as sa
from calculations.interface_solver import calculate_oxide_metal_system
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
from calculations.surface_kinetics import (
    calculate_mixed_defect_flux_L6, solve_steady_state_flux_direct,
    solve_steady_state_flux_L1L6, solve_steady_state_flux_L2aL6)
from calculations.wall_labels import wall_model1, wall_model2

BASELINE = json.loads(
    (pathlib.Path(__file__).parent / 'baselines' / 'phase6_gb_off.json').read_text())

RTOL = 1e-12

#: Record fields that described the grain-boundary enhancement of the metal. With it off they
#: were D_lattice and 1.0; the Level 3 records no longer carry them.
MICROSTRUCTURE_FIELDS = frozenset({'D_eff', 'D_modification', 'modification_factor'})

#: Old wrapper (pinned) -> the wrapper that must reproduce it, and anything it must be given.
WRAPPERS = {
    'L5_as_L3': (sa.level3_model_wrapper, {}),
    'L5L6_as_L3L6': (sa.level3L6_model_wrapper, {}),
    'two_sided_L5_as_L3': (sa.two_sided_L3_wrapper, {}),
    'two_sided_L5L6_as_L3L6': (sa.two_sided_L3L6_wrapper, {}),
}


def same(a, b):
    """Equal to RTOL, with NaN equal to NaN and infinities equal only to themselves."""
    if isinstance(a, str) or isinstance(b, str) or a is None or b is None:
        return a == b
    if isinstance(a, bool) or isinstance(b, bool):
        return a == b
    a, b = float(a), float(b)
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    if math.isinf(a) or math.isinf(b):
        return a == b
    return a == b or abs(a - b) <= RTOL * max(abs(a), abs(b))


def differences(pinned, new, skip=()):
    """Fields of ``pinned`` that ``new`` lacks or gives differently, recursing into dicts."""
    out = []
    for k, v in pinned.items():
        if k in skip:
            continue
        if k not in new:
            out.append(f'{k}: missing')
        elif isinstance(v, dict):
            out += [f'{k}.{d}' for d in differences(v, new[k])]
        elif isinstance(v, list):
            if len(v) != len(new[k]) or not all(same(x, y) for x, y in zip(v, new[k])):
                out.append(f'{k}: {v!r} -> {new[k]!r}')
        elif not same(v, new[k]):
            out.append(f'{k}: {v!r} -> {new[k]!r}')
    return out


# ---------------------------------------------------------------------------------------------
# Levels 1-3 and their Level 6 variants
# ---------------------------------------------------------------------------------------------

def levels_now(w):
    """The same rows and wall records the baseline script computed, from the current code."""
    T, P_up, P_down = w['T'], w['P_up'], w['P_down']
    ox1 = {'D_ox': w['D_ox'], 'K_ox': w['K_ox_henry'], 'thickness': w['L_ox']}
    me = {'D_metal': w['D_m'], 'K_s_metal': w['K_s'], 'thickness': w['L_m']}
    d1 = {'area_fraction': w['f_pinhole'] + w['f_crack'] + w['f_gb'], 'type': 'mixed',
          'components': {'pinholes': w['f_pinhole'], 'cracks': w['f_crack'],
                         'grain_boundaries': w['f_gb']},
          'thickness_factor': w['thickness_factor'],
          'diffusivity_factor': w['diffusivity_factor']}
    d2 = {'pinhole': {'area_fraction': w['f_pinhole']},
          'crack': {'area_fraction': w['f_crack'], 'thickness_factor': w['thickness_factor']},
          'grain_boundary': {'area_fraction': w['f_gb'],
                             'diffusivity_factor': w['diffusivity_factor']}}
    m2 = dict(k_diss=w['k_diss'], K_eq=w['K_eq'], D_ox=w['D_ox'], K_ox=w['K_ox_sieverts'],
              L_ox=w['L_ox'])
    args = (w['L_m'], w['k_diss'], w['K_eq'], w['D_ox'], w['K_ox_sieverts'], w['L_ox'],
            w['D_m'], w['K_s'])
    kin = dict(k_diss_metal=w['k_diss_metal'], K_eq_metal=w['K_eq_metal'])
    return {
        'L1': (perm.level1(w['D_m'], w['K_s'], w['L_m'], P_up, P_down, T), wall_model1('L1')),
        'L2a': (perm.level2a(w['D_ox'], w['K_ox_henry'], w['L_ox'], P_up, P_down, T),
                wall_model1('L2a')),
        'L2b': (perm.level2b(ox1, me, P_up, P_down, T),
                wall_model1('L2b', calculate_oxide_metal_system(P_up, P_down, ox1, me))),
        'L3': (perm.level3(ox1, me, d1, P_up, P_down, T),
               wall_model1('L3', calculate_parallel_path_flux(P_up, P_down, ox1, me, d1),
                           P_up, P_down, ox1, me, d1)),
        'L1L6': (perm.level1_L6(P_up, P_down, w['L_m'], w['k_diss_metal'], w['K_eq_metal'],
                                w['D_m'], w['K_s'], T),
                 wall_model2('L1L6', solve_steady_state_flux_L1L6(
                     P_up, P_down, w['L_m'], w['k_diss_metal'], w['K_eq_metal'],
                     w['D_m'], w['K_s']))),
        'L2aL6': (perm.level2a_L6(P_up, P_down, **m2, temperature=T),
                  wall_model2('L2aL6', solve_steady_state_flux_L2aL6(P_up, P_down, **m2))),
        'L2bL6': (perm.level2b_L6(P_up, P_down, *args, temperature=T),
                  wall_model2('L2bL6', solve_steady_state_flux_direct(P_up, P_down, *args))),
        'L3L6': (perm.level3_L6(P_up, P_down, *args, d2, **kin, temperature=T),
                 wall_model2('L3L6', calculate_mixed_defect_flux_L6(P_up, P_down, *args, d2,
                                                                    **kin), d2)),
    }


WALLS = BASELINE['levels']


@pytest.mark.parametrize('i', range(len(WALLS)),
                         ids=[f"T{w['inputs']['T']:g}-P{w['inputs']['P_up']:g}"
                              f"-Pd{w['inputs']['P_down']:g}" for w in WALLS])
def test_levels_1_to_3_unchanged(i):
    pinned = WALLS[i]
    now = levels_now(pinned['inputs'])
    assert set(now) == set(pinned['levels'])
    bad = {}
    for level, (row, wall) in now.items():
        d = (differences(pinned['levels'][level]['row'], row)
             + [f'wall.{x}' for x in differences(pinned['levels'][level]['wall'], wall)])
        if d:
            bad[level] = d
    assert not bad, bad


# ---------------------------------------------------------------------------------------------
# The SA wrappers
# ---------------------------------------------------------------------------------------------

SA_CASES = [(name, j) for name, block in BASELINE['sa'].items() for j in range(len(block['rows']))]


@pytest.mark.parametrize('name,j', SA_CASES, ids=[f'{n}-{j}' for n, j in SA_CASES])
def test_sa_wrapper_reproduces_old_level5_with_gb_off(name, j):
    block = BASELINE['sa'][name]
    row = block['rows'][j]
    wrapper, extra = WRAPPERS[name]
    new = wrapper({**block['defaults'], **row['sample'], **extra}, return_full_record=True)
    pinned = row['record']
    if 'error' in pinned:
        assert 'error' in new and new['regime'] == 'undefined', new
        bad = differences(pinned, new, skip=MICROSTRUCTURE_FIELDS | {'error'})
        assert not bad, bad
        return
    assert 'error' not in new, new['error']
    bad = differences(pinned, new, skip=MICROSTRUCTURE_FIELDS)
    assert not bad, bad


def test_baseline_covers_every_regime_and_a_failure():
    """The file is only as strong as its coverage: every regime label, and failed solves.

    Every block pins failures. The Level 3+L6 block also pins a sample whose intact path solves
    and whose pinhole path fails, so the wrapper must fail it from ``failed_paths`` alone.
    """
    regimes = {name: {r['record']['regime'] for r in b['rows']} for name, b in BASELINE['sa'].items()}
    assert {'oxide', 'metal', 'defect'} <= regimes['L5_as_L3']
    assert {'surface', 'oxide', 'metal'} <= regimes['L5L6_as_L3L6']
    assert {'oxide_up', 'metal', 'oxide_dn'} <= regimes['two_sided_L5_as_L3']
    assert set(sa.REGIME_LABELS_TWO_SIDED) <= regimes['two_sided_L5L6_as_L3L6']
    for name, block in BASELINE['sa'].items():
        assert sum('error' in r['record'] for r in block['rows']) >= 4, name
    assert any(r['record'].get('error', '').endswith("failed path(s): ['pinhole']")
               for r in BASELINE['sa']['L5L6_as_L3L6']['rows'])
