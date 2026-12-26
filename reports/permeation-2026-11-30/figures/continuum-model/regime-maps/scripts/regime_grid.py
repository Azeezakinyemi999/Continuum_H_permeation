"""Regime map data: flux and limiting-step label on a (T, P) grid, for one level.
The solver calls are copied from incoloy802_cr2o3/effect-of-temperature.ipynb (solve, solve_m2).
Usage: PERMEATION_STUDY=<study_config.py> python regime_grid.py <repo> <level> <nT> <nP> <out.csv>
"""
import sys, time, csv
repo, level, nT, nP, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
sys.path.insert(0, repo)
import numpy as np
from calculations.config.model_config import CONDITIONS, MICROSTRUCTURE, OXIDE_DEFECTS, build_simulation_config, METALS, get_surface_kinetics_from_config
from calculations.oxide_permeation import get_oxide_properties_at_T, get_metal_properties_at_T
from calculations.interface_solver import calculate_oxide_metal_system
from calculations.permeation_calc import calculate_simple_metal_flux
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux
from calculations.surface_kinetics import (get_all_properties, solve_steady_state_flux_direct,
                                           solve_steady_state_flux_L1L6, calculate_mixed_defect_flux_L6)
from calculations.wall_labels import label_model1, label_model2

SIM = build_simulation_config()
P_down, L_ox, L_m = SIM['P_downstream'], SIM['L_oxide'], SIM['L_metal']
DEFECTS = SIM['defect_config']
SIEVERTS_PINHOLE = SIM['oxide_defects'].get('use_sieverts_pinhole', False)

def solve(level, Tk, P_up):
    """Flux and label at one point: the calls of solve() and solve_m2() in effect-of-temperature.ipynb."""
    if level in ('L1', 'L2b', 'L3'):                                     # Model 1 (Type 1)
        ox = get_oxide_properties_at_T(SIM['oxide_name'], Tk); ox['thickness'] = L_ox
        me = get_metal_properties_at_T(SIM['metal_name'], Tk); me['thickness'] = L_m
        micro = dict(microstructure_params=MICROSTRUCTURE, lattice_density=MICROSTRUCTURE['N_L'], mode='both')
        if level == 'L1':
            return calculate_simple_metal_flux(me['D_metal'], me['K_s_metal'], L_m, P_up, P_down)['flux'], label_model1('L1')
        if level == 'L2b':
            r = calculate_oxide_metal_system(P_up, P_down, ox, me)
        else:
            r = calculate_parallel_path_flux(P_up, P_down, ox, me, OXIDE_DEFECTS)
        return r.get('flux_total', r.get('flux')), label_model1(level, r, P_up, P_down, ox, me, OXIDE_DEFECTS, Tk, micro)
    if level in ('L1L6', 'L2bL6', 'L3L6'):                               # Model 2 (Type 2)
        p = get_all_properties(SIM['oxide_name'], SIM['metal_name'], Tk)
        sm = get_surface_kinetics_from_config(SIM['metal_name'], Tk, METALS)
        k, Keq, Dox, Kox, Dm, Ksm = p['k_diss'], p['K_eq'], p['D_ox'], p['K_ox'], p['D_m'], p['K_s_m']
        pin = {} if SIEVERTS_PINHOLE else dict(k_diss_metal=sm['k_diss'], K_eq_metal=sm['K_eq'])
        if level == 'L1L6':
            r = solve_steady_state_flux_L1L6(P_up, P_down, L_m, sm['k_diss'], sm['K_eq'], Dm, Ksm)
        elif level == 'L2bL6':
            r = solve_steady_state_flux_direct(P_up, P_down, L_m, k, Keq, Dox, Kox, L_ox, Dm, Ksm)
        else:
            r = calculate_mixed_defect_flux_L6(P_up, P_down, L_m, k, Keq, Dox, Kox, L_ox, Dm, Ksm, DEFECTS, **pin)
        return r.get('J_total', r.get('J_ss', r.get('flux'))), label_model2(level, r, DEFECTS)
    raise ValueError(level)

T = np.linspace(*CONDITIONS['T_range'], nT)
P = np.logspace(np.log10(CONDITIONS['P_range'][0]), np.log10(CONDITIONS['P_range'][1]), nP)
t0 = time.time()
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['T_K', 'P_up_Pa', 'J_mol_m2_s', 'regime'])
    for Tk in T:
        for Pu in P:
            try:
                J, reg = solve(level, float(Tk), float(Pu))
            except (RuntimeError, ValueError, FloatingPointError):
                J, reg = float('nan'), 'not converged'
            w.writerow([f'{Tk:.3f}', f'{Pu:.6e}', f'{J:.6e}', reg])
print(f'{level}: {nT}x{nP} points in {time.time()-t0:.1f} s; L_ox={L_ox} m, L_m={L_m} m, P_down={P_down} Pa; metal={SIM["metal_name"]}, oxide={SIM["oxide_name"]}', file=sys.stderr)
