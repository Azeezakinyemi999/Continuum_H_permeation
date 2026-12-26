"""Write tests/baselines/phase6_gb_off.json: the numbers the removal of Levels 4-5 must not change.

Run once, on the code BEFORE Levels 4-5 were removed (your repo's main at 83e1251), from the
repository root:

    PERMEATION_STUDY=Guo_etal_2025/study_config.py python tests/baselines/make_phase6_baseline.py

It pins two things, with every input written out so the file does not depend on any study:

* Levels 1, 2a, 2b, 3 and their Level 6 variants: each level's permeability row and its wall
  label, at Guo's operating point and on a temperature x pressure grid.
* The SA records of the old Level 5 wrappers with ``enable_gb_enhancement=False``, at sampled
  points: ``level5_model_wrapper``, ``level5L6_model_wrapper`` and both two-sided wrappers. With
  the grain-boundary enhancement off these ARE Level 3 and Level 3+L6, so the new L3 wrappers
  must reproduce them.

``tests/test_phase6_regression.py`` reads the file. This script imports the Level 5 code, so it
cannot run after the removal; it is kept to show how the file was made.
"""
import json
import pathlib
import subprocess

import numpy as np

import calculations.config.model_config as mc
from calculations import permeability as perm
from calculations import sensitivity as sa
from calculations.interface_solver import calculate_oxide_metal_system
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
from calculations.surface_kinetics import (
    calculate_mixed_defect_flux_L6, solve_steady_state_flux_direct,
    solve_steady_state_flux_L1L6, solve_steady_state_flux_L2aL6)
from calculations.wall_labels import wall_model1, wall_model2

OUT = pathlib.Path(__file__).with_name('phase6_gb_off.json')
R = 8.314
MICRO_KEYS = ('grain_size', 'grain_shape', 'gb_type', 'gb_thickness', 'enable_gb_enhancement')


def arr(ref, E, T, T_ref):
    return ref * np.exp((-E / R) * (1.0 / T - 1.0 / T_ref))


def clean(v):
    """JSON-safe copy: numpy scalars to Python, dict/list recursed."""
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, (np.floating, float)):
        return float(v)
    if isinstance(v, (np.integer, int)) and not isinstance(v, bool):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    return v


# ---------------------------------------------------------------------------------------------
# Levels 1-3 and their Level 6 variants
# ---------------------------------------------------------------------------------------------

def wall_inputs(T, P_up, P_down):
    """Every physical input of one wall at (T, P_up, P_down), from Guo's defaults."""
    p = mc.DEFAULT_PARAMS_LEVEL5L6
    h = mc.DEFAULT_PARAMS_LEVEL5
    dc = mc.OXIDE_DEFECTS
    return {
        'T': T, 'P_up': P_up, 'P_down': P_down,
        'D_m': arr(p['D_ref'], p['E_D'], T, p['T_ref_metal']),
        'K_s': arr(p['K_s_ref'], p['H_s'], T, p['T_ref_metal']),
        'L_m': p['metal_thickness'],
        'D_ox': arr(p['D_ox_ref'], p['E_D_ox'], T, p['T_ref_oxide']),
        'K_ox_henry': arr(h['K_ox_henry_ref'], h['H_sol_ox_henry'], T, h['T_ref_oxide']),
        'K_ox_sieverts': arr(p['K_ox_ref'], p['H_sol_ox'], T, p['T_ref_oxide']),
        'L_ox': p['oxide_thickness'],
        'k_diss': arr(p['k_diss_ref'], p['E_diss'], T, p['T_ref_surface']),
        'K_eq': arr(p['K_eq_ref'], p['H_eq'], T, p['T_ref_surface']),
        'k_diss_metal': arr(p['k_diss_metal_ref'], p['E_diss_metal'], T, p['T_ref_surface_metal']),
        'K_eq_metal': arr(p['K_eq_metal_ref'], p['H_eq_metal'], T, p['T_ref_surface_metal']),
        'f_pinhole': dc['components']['pinholes'],
        'f_crack': dc['components']['cracks'],
        'f_gb': dc['components']['grain_boundaries'],
        'thickness_factor': dc['thickness_factor'],
        'diffusivity_factor': dc['diffusivity_factor'],
    }


def model1_defects(w):
    f = w['f_pinhole'] + w['f_crack'] + w['f_gb']
    return {'area_fraction': f, 'type': 'mixed',
            'components': {'pinholes': w['f_pinhole'], 'cracks': w['f_crack'],
                           'grain_boundaries': w['f_gb']},
            'thickness_factor': w['thickness_factor'],
            'diffusivity_factor': w['diffusivity_factor']}


def model2_defects(w):
    return {'pinhole': {'area_fraction': w['f_pinhole']},
            'crack': {'area_fraction': w['f_crack'], 'thickness_factor': w['thickness_factor']},
            'grain_boundary': {'area_fraction': w['f_gb'],
                               'diffusivity_factor': w['diffusivity_factor']}}


def level_rows(w):
    """{level: {'row': permeability row, 'wall': wall-label record}} for one wall."""
    T, P_up, P_down = w['T'], w['P_up'], w['P_down']
    ox1 = {'D_ox': w['D_ox'], 'K_ox': w['K_ox_henry'], 'thickness': w['L_ox']}
    me = {'D_metal': w['D_m'], 'K_s_metal': w['K_s'], 'thickness': w['L_m']}
    d1, d2 = model1_defects(w), model2_defects(w)
    m2 = dict(k_diss=w['k_diss'], K_eq=w['K_eq'], D_ox=w['D_ox'], K_ox=w['K_ox_sieverts'],
              L_ox=w['L_ox'])
    out = {}
    out['L1'] = (perm.level1(w['D_m'], w['K_s'], w['L_m'], P_up, P_down, T), wall_model1('L1'))
    out['L2a'] = (perm.level2a(w['D_ox'], w['K_ox_henry'], w['L_ox'], P_up, P_down, T),
                  wall_model1('L2a'))
    out['L2b'] = (perm.level2b(ox1, me, P_up, P_down, T),
                  wall_model1('L2b', calculate_oxide_metal_system(P_up, P_down, ox1, me)))
    out['L3'] = (perm.level3(ox1, me, d1, P_up, P_down, T),
                 wall_model1('L3', calculate_parallel_path_flux(P_up, P_down, ox1, me, d1),
                             P_up, P_down, ox1, me, d1))
    out['L1L6'] = (perm.level1_L6(P_up, P_down, w['L_m'], w['k_diss_metal'], w['K_eq_metal'],
                                  w['D_m'], w['K_s'], T),
                   wall_model2('L1L6', solve_steady_state_flux_L1L6(
                       P_up, P_down, w['L_m'], w['k_diss_metal'], w['K_eq_metal'],
                       w['D_m'], w['K_s'])))
    out['L2aL6'] = (perm.level2a_L6(P_up, P_down, **m2, temperature=T),
                    wall_model2('L2aL6', solve_steady_state_flux_L2aL6(P_up, P_down, **m2)))
    args = (w['L_m'], w['k_diss'], w['K_eq'], w['D_ox'], w['K_ox_sieverts'], w['L_ox'],
            w['D_m'], w['K_s'])
    out['L2bL6'] = (perm.level2b_L6(P_up, P_down, *args, temperature=T),
                    wall_model2('L2bL6', solve_steady_state_flux_direct(P_up, P_down, *args)))
    kin = dict(k_diss_metal=w['k_diss_metal'], K_eq_metal=w['K_eq_metal'])
    out['L3L6'] = (perm.level3_L6(P_up, P_down, *args, d2, **kin, temperature=T),
                   wall_model2('L3L6', calculate_mixed_defect_flux_L6(P_up, P_down, *args, d2,
                                                                      **kin), d2))
    return {k: {'row': clean(row), 'wall': clean(wall)} for k, (row, wall) in out.items()}


def level_points():
    c = mc.CONDITIONS
    points = [(float(c['T_operating']), float(c['P_upstream']), float(c['P_downstream']))]
    for T in (673.0, 873.0, 1073.0, 1273.0):
        for P_up in (1e2, 1e4, 1e5, 1e6):
            points.append((T, P_up, 0.0))
    points.append((873.0, 1e5, 1e2))          # a non-zero downstream pressure
    return points


# ---------------------------------------------------------------------------------------------
# SA records of the old wrappers, grain-boundary enhancement off
# ---------------------------------------------------------------------------------------------

def sample(ranges, presets, n_global, n_preset, seed):
    """LHS rows over ``ranges`` and over each preset, without the microstructure parameters."""
    def draw(r, n, s):
        r = {k: v for k, v in r.items() if k not in MICRO_KEYS}
        X, _ = sa.lhs_sample(r, n, seed=s)
        return [{k: float(v) for k, v in zip(r, row)} for row in X]
    rows = draw(ranges, n_global, seed)
    for i, name in enumerate(sorted(presets)):
        rows += draw(presets[name], n_preset, seed + 1 + i)
    return rows


#: Edge rows: zero and equal pressures (no driving force; at zero the L5L6 solve fails, see
#: the xfail in test_wrapper_physics.py), a non-zero downstream pressure, and the corners of the
#: temperature and pressure ranges, so the file also pins how failures are reported.
EDGES = [{'P_upstream': 0.0, 'P_downstream': 0.0},
         {'P_upstream': 1e3, 'P_downstream': 1e3},
         {'P_upstream': 1e5, 'P_downstream': 1e2},
         {'P_upstream': 1e-7, 'temperature': 573.0},
         {'P_upstream': 1e7, 'temperature': 1273.0}]

#: Inputs that must fail, so every block pins a failure, Model 1 included (its in-range rows
#: never fail). ``k_diss_metal_ref = 0`` fails only the Level 3+L6 pinhole path: the intact path
#: still solves, so the sample must fail on that defect path alone. Some of these rows succeed
#: in some blocks (a Model 1 wall has no metal surface kinetics), which pins that too.
INVALID = [{'temperature': -10.0},
           {'k_diss_metal_ref': 0.0},
           {'f_pinhole': 0.6, 'f_crack': 0.6, 'f_gb_defect': 0.1},
           {'D_ref': 0.0},
           {'D_ox_ref': 0.0},
           {'metal_thickness': 0.0}]


def sa_block(wrapper, defaults, rows):
    base = {k: v for k, v in defaults.items() if k not in MICRO_KEYS}
    old_extra = {'enable_gb_enhancement': False}
    out = []
    for s in rows + EDGES + INVALID:
        rec = wrapper({**base, **s, **old_extra}, return_full_record=True)
        out.append({'sample': s, 'record': clean(rec)})
    return {'defaults': clean(base), 'rows': out}


def main():
    sha = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True,
                         cwd=pathlib.Path(__file__).parent).stdout.strip()
    data = {
        'about': ('Numbers the removal of Levels 4-5 must not change. Made by '
                  'tests/baselines/make_phase6_baseline.py on the code before the removal; '
                  'see that script and tests/test_phase6_regression.py.'),
        'generated_at_commit': sha,
        'study_used_for_inputs': mc.ACTIVE_STUDY_NAME,
        'levels': [], 'sa': {},
    }
    for T, P_up, P_down in level_points():
        w = wall_inputs(T, P_up, P_down)
        data['levels'].append({'inputs': clean(w), 'levels': level_rows(w)})

    data['sa']['L5_as_L3'] = sa_block(
        sa.level5_model_wrapper, mc.DEFAULT_PARAMS_LEVEL5,
        sample(mc.SUGGESTED_RANGES_LEVEL5, mc.REGIME_PRESETS_L5, 60, 20, 11))
    data['sa']['L5L6_as_L3L6'] = sa_block(
        sa.level5L6_model_wrapper, mc.DEFAULT_PARAMS_LEVEL5L6,
        sample(mc.SUGGESTED_RANGES_LEVEL5L6, mc.REGIME_PRESETS, 60, 20, 21))
    ts = mc.SUGGESTED_RANGES_TWO_SIDED
    tp = mc.REGIME_PRESETS_TWO_SIDED
    data['sa']['two_sided_L5_as_L3'] = sa_block(
        sa.two_sided_L5_wrapper, mc.DEFAULT_PARAMS_TWO_SIDED,
        [{k: v for k, v in s.items() if k not in ('K_ox_ref', 'H_sol_ox')}
         for s in sample(ts, tp, 30, 6, 31)])
    data['sa']['two_sided_L5L6_as_L3L6'] = sa_block(
        sa.two_sided_L5L6_wrapper, mc.DEFAULT_PARAMS_TWO_SIDED, sample(ts, tp, 30, 6, 41))
    OUT.write_text(json.dumps(data, sort_keys=True, separators=(',', ':')) + '\n')
    n = {k: len(v['rows']) for k, v in data['sa'].items()}
    print(f'wrote {OUT} ({OUT.stat().st_size / 1e6:.2f} MB): {len(data["levels"])} walls, SA rows {n}')


if __name__ == '__main__':
    main()
