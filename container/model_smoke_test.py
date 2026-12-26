#!/usr/bin/env python3
"""Gate 2 — does the scientific application still compute the right numbers?

Environment reproducibility (gate 1) does not imply scientific reproducibility.
This asserts pinned reference values through the real solvers.

**Study-aware.** The model computes whichever study `model_config` resolved — from
`$PERMEATION_STUDY`, else a `study_config.py` in the working directory or a parent, else
GATE_STUDY below — so a single set of pinned numbers could only ever test one of them.
REFERENCE below holds a measured set per study and the test selects on
ACTIVE_STUDY_NAME; a study with no entry fails with a message saying to measure one
rather than silently passing. The gate prints ACTIVE_STUDY_SOURCE as well, because a
reference set that matched for the wrong reason is not a passing gate. There is no
default study, so the gate names the one the release ships: `Guo_etal_2025/study_config.py`.

Model INPUTS are derived from the active study too — its own metal/oxide
properties at T, its own surface kinetics — so the test exercises the study it
claims to. That matters: the earlier fixed-input version paired the metal's
k_diss with the OXIDE's K_eq (1e-4) rather than the metal's own K_eq_metal_ref
(1e-3), which is why the L1L6 and microstructure numbers here differ from the
values pinned before. The model is unchanged — re-running it with the old
hardcoded inputs still returns the old numbers exactly.

Reference values were measured on Python 3.9.23 / macOS / x86_64 (mace_env) and
confirmed bit-identical on Python 3.12.14 / linux-amd64 from
container/requirements.lock.txt. See PACKAGING_1.0.0.md.

Comparison uses rtol=1e-9, not equality: macOS libm and glibc round np.log10
differently in the last bit (observed 2.1e-16 relative on a plot colour channel),
and exact comparison would make this flaky for no scientific reason. A
disagreement larger than rtol=1e-9 is a real finding and blocks the release.

Run from the workspace root so `calculations` is importable:
    docker run --rm -v "$PWD/workspace:/workspace" -w /workspace \
        hydrogen-model:1.0.0 python /opt/model_smoke_test.py

Exit 0 = pass, 1 = fail.
"""
import math
import os
import sys
import warnings

# Running `python /opt/model_smoke_test.py` puts /opt on sys.path[0], not the
# cwd, so `import calculations` would fail even with -w /workspace. The image
# sets PYTHONPATH=/workspace; this makes the script work regardless.
for _cand in (os.getcwd(), "/workspace"):
    if _cand not in sys.path and os.path.isdir(os.path.join(_cand, "calculations")):
        sys.path.insert(0, _cand)

# The gate runs at the workspace root, which is not a study folder, and there is no
# default study — so it names the one the release ships. This was
# `Application/study_config.py` until 2026-09-28; Application/ was a delivery copy of
# Guo_etal_2025 (identical study_config bar the docstring, same STUDY_NAME) and no
# longer ships, which left this default naming a folder that does not exist — the gate
# died with a ValueError from the study loader before running a single check.
# setdefault, so `PERMEATION_STUDY=... python model_smoke_test.py` can gate another study
# deliberately.
GATE_STUDY = "Guo_etal_2025/study_config.py"
os.environ.setdefault("PERMEATION_STUDY", GATE_STUDY)

RTOL = 1e-9

# T=700 K is a TEST choice, not the study's operating point: it sits inside the Cr2O3
# validated range [473, 773] K, so no extrapolation warning perturbs the run. The rest
# of the operating point is read from CONDITIONS, after the import below.
T = 700.0

REFERENCE = {
    'incoloy802_cr2o3': {
        'metal_name':           'metal_X40_NiCrAlTi_31_19_Incoloy802_Schmidt1985',
        'oxide_name':           'Cr2O3_sample4',
        'L1_flux':              2.018954462906126e-07,
        'L2b_flux':             3.2396066100398166e-10,
        'L2b_P_interface':      0.25747288869895163,
        'L2b_resistance_ratio': 194194.70343545688,
        'L1L6_J_ss':            2.0043092333679876e-07,
        'L1L6_P_int':           98554.48822408247,
        'L1L6_theta':           0.9084874362963209,
        'L1L6_rate_limiting':   'metal',
        'micro_D_eff':          2.1281610596883615e-11,
        'micro_overall_factor': 1.0001993981818529,
    },
    'fuerst_etal_2024_model_config': {
        'metal_name':           'Hastelloy_N_fuerst_2024',
        'oxide_name':           'Cr2O3_sample4',
        'L1_flux':              2.142687379990429e-06,
        'L2b_flux':             3.2396148771136237e-10,
        'L2b_P_interface':      0.002285962732683824,
        'L2b_resistance_ratio': 21872622.043280803,
        'L1L6_J_ss':            2.140628362688026e-06,
        'L1L6_P_int':           99807.90216861428,
        'L1L6_theta':           0.9090114222245518,
        'L1L6_rate_limiting':   'metal',
        'micro_D_eff':          1.9541716807994877e-10,
        'micro_overall_factor': 1.0000549318737608,
    },
    'Guo_etal_2025_316L': {
        'metal_name':           '316L_Guo_2025',
        'oxide_name':           'Cr2O3_sample4',
        'L1_flux':              5.285556393157393e-07,
        'L2b_flux':             3.239613734147995e-10,
        'L2b_P_interface':      0.03756687253774665,
        'L2b_resistance_ratio': 1330959.3756127749,
        'L1L6_J_ss':            1.3785704004492814e-07,
        'L1L6_P_int':           6802.624161529068,
        'L1L6_theta':           0.7627850150386251,
        'L1L6_rate_limiting':   'metal',
        'micro_D_eff':          4.010131883969066e-11,
        'micro_overall_factor': 1.0000388650388659,
    },
}

failures: list[str] = []

# --------------------------------------------------------------------------
# --emit: print a ready-to-paste REFERENCE block instead of asserting.
#
# A study with no measured values cannot pass this gate, and two of them have to be
# re-measured whenever the operating point changes. Rather than a second copy of the
# model calls that could drift from the ones below, `REF` becomes a recorder: every
# lookup hands back a sentinel and remembers its key, and close()/equal() store the
# value they were given against that key.
#
# Calls that compare against a LITERAL rather than a REF lookup — the arrhenius value,
# the SALib sums — are study-independent, so they keep asserting even while emitting.
# --------------------------------------------------------------------------
EMIT = "--emit" in sys.argv
_measured: dict = {}
_pending_key: list = []


class _EmitSentinel:
    """Returned by every REF lookup while emitting; never compared."""


_SENTINEL = _EmitSentinel()


class _EmitRef(dict):
    def __getitem__(self, key):
        _pending_key.append(key)
        return _SENTINEL


def _record(got):
    """Store `got` under the key whose lookup produced the sentinel."""
    _measured[_pending_key[-1]] = got
    print(f"EMIT  {_pending_key[-1]:<26} {got!r}")
    return True


def close(label, got, want, rtol=RTOL):
    if want is _SENTINEL:
        return _record(got)
    ok = isinstance(got, (int, float)) and math.isclose(got, want, rel_tol=rtol)
    if ok:
        print(f"OK    {label:<34} {got!r}")
    else:
        rel = "n/a"
        if isinstance(got, (int, float)) and want:
            rel = f"{abs(got - want) / abs(want):.3e}"
        print(f"FAIL  {label:<34} got {got!r}  want {want!r}  rel={rel}")
        failures.append(label)
    return ok


def equal(label, got, want):
    if want is _SENTINEL:
        return _record(got)
    ok = got == want
    print(f"{'OK  ' if ok else 'FAIL'}  {label:<34} {got!r}"
          f"{'' if ok else f'  want {want!r}'}")
    if not ok:
        failures.append(label)
    return ok


print("=" * 78)
print("HYDROGEN MODEL — SCIENTIFIC SMOKE TEST (gate 2 of 2)")
print("=" * 78)

try:
    from calculations.config.model_config import (
        ACTIVE_STUDY_NAME, ACTIVE_STUDY_PATH, ACTIVE_STUDY_SOURCE,
        CONDITIONS, METALS, MICROSTRUCTURE, OXIDES, build_simulation_config,
    )
    from calculations.defective_metal import calculate_gb_enhanced_diffusivity
    from calculations.interface_solver import calculate_oxide_metal_system
    from calculations.oxide_permeation import (
        get_metal_properties_at_T, get_oxide_properties_at_T,
    )
    from calculations.permeation_calc import calculate_simple_metal_flux
    from calculations.surface_kinetics import solve_steady_state_flux_L1L6
    from calculations.utils import arrhenius
except ImportError as exc:
    print(f"FAIL  cannot import calculations: {exc}")
    print("      Run with the workspace mounted and cwd=/workspace, e.g.")
    print('      docker run -v "$PWD/workspace:/workspace" -w /workspace ...')
    sys.exit(1)

warnings.simplefilter("ignore")

# The study is resolved by location (env var, then a folder study_config.py, then
# GATE_STUDY), so the gate records WHICH study it got and HOW — a reference set that
# matched for the wrong reason is not a passing gate.
print(f"\nactive study: {ACTIVE_STUDY_NAME}")
print(f"      source: {ACTIVE_STUDY_SOURCE}  ({ACTIVE_STUDY_PATH})")
if EMIT:
    # Measuring, not checking — a study with no entry yet is exactly the case this
    # mode exists for, so the missing-reference exit below does not apply.
    REF = _EmitRef()
    print("EMIT  measuring reference values; nothing is being asserted")
elif ACTIVE_STUDY_NAME not in REFERENCE:
    print(f"FAIL  no reference values for study {ACTIVE_STUDY_NAME!r}.")
    print(f"      known: {sorted(REFERENCE)}")
    print( "      Measure a set for it and add it to REFERENCE — passing without")
    print( "      one would mean the gate checks nothing about this study.")
    sys.exit(1)
else:
    REF = REFERENCE[ACTIVE_STUDY_NAME]
    print(f"OK    reference set found     {len(REF)} pinned values")

# ---------------------------------------------------------------- operating point
# From CONDITIONS, so the gate checks the model at the scenario the study defines
# rather than at a fourth operating point of its own. P_DOWN was 1.0e2 here while
# CONDITIONS said 0 — a 3.3% shift in J_ss that the pinned values silently encoded.
P_UP    = CONDITIONS["P_upstream"]
P_DOWN  = CONDITIONS["P_downstream"]
L_METAL = CONDITIONS["L_metal"]
L_OXIDE = CONDITIONS["L_oxide"]
print(f"      operating point         T={T} K  P_up={P_UP:g}  P_down={P_DOWN:g}  "
      f"L_metal={L_METAL:g}  L_oxide={L_OXIDE:g}")

SIM = build_simulation_config()
equal("metal resolves in METALS", SIM["metal_name"], REF["metal_name"])
equal("oxide resolves in OXIDES", SIM["oxide_name"], REF["oxide_name"])

# ---------------------------------------------------------------- analytic
print("\nanalytic:")
close("arrhenius", arrhenius(1.0e-11, 50_000.0, 800.0, 700.0),
      2.926830409475082e-11)

# ------------------------------------------------------- L1: perfect metal
print("\nLevel 1 (perfect metal):")
# NB: the T-evaluated getters return D_metal / K_s_metal, not D / K_s.
L_OXIDE = CONDITIONS["L_oxide"]
mp = dict(get_metal_properties_at_T(SIM["metal_name"], T), thickness=L_METAL)
op = dict(get_oxide_properties_at_T(SIM["oxide_name"], T), thickness=L_OXIDE)
r1 = calculate_simple_metal_flux(mp["D_metal"], mp["K_s_metal"],
                                 L_METAL, P_UP, P_DOWN)
close("L1 flux", r1["flux"], REF["L1_flux"])

# --------------------------------------------- L2b: oxide + metal (brentq)
print("\nLevel 2b (oxide+metal, brentq):")
# calculate_oxide_metal_system needs `thickness` in BOTH props dicts; the
# T-evaluated getter does not supply it for the metal.
r2 = calculate_oxide_metal_system(P_UP, P_DOWN, op, mp, T_K=T)
close("L2b flux", r2["flux"], REF["L2b_flux"])
close("L2b P_interface", r2["P_interface"], REF["L2b_P_interface"])
close("L2b resistance_ratio", r2["resistance_ratio"], REF["L2b_resistance_ratio"])
if not (isinstance(r2.get("flux_error"), float) and abs(r2["flux_error"]) < 1e-12):
    print(f"FAIL  L2b solver converged           flux_error={r2.get('flux_error')!r}")
    failures.append("L2b solver converged")
else:
    print(f"OK    {'L2b solver converged':<34} flux_error={r2['flux_error']:.3e}")

# ------------------------------------- L1L6: surface kinetics (brentq #2)
print("\nLevel 1+6 (surface kinetics, brentq):")
# Returns J_ss / P_int / theta / beta / rate_limiting — there is no 'flux' key.
# Inputs from the study's OWN metal surface kinetics, not literals -- pairing one
# study's k_diss with another's K_eq is exactly the mismatch this replaced.
_sk = METALS[SIM["metal_name"]]["surface_kinetics"]
r3 = solve_steady_state_flux_L1L6(
    P_up=P_UP, P_down=P_DOWN, L_m=L_METAL,
    k_diss=_sk["k_diss_metal_ref"], K_eq=_sk["K_eq_metal_ref"],
    D_m=mp["D_metal"], K_s_m=mp["K_s_metal"])
close("L1L6 J_ss", r3["J_ss"], REF["L1L6_J_ss"])
close("L1L6 P_int", r3["P_int"], REF["L1L6_P_int"])
close("L1L6 theta", r3["theta"], REF["L1L6_theta"])
equal("L1L6 rate_limiting", r3["rate_limiting"], REF["L1L6_rate_limiting"])

# ------------------------------- microstructure (grain-boundary enhancement)
print("\nLevel 4 (microstructure, grain-boundary enhancement):")
m = calculate_gb_enhanced_diffusivity(
    mp["D_metal"], T, MICROSTRUCTURE["grain_size"],
    gb_thickness=MICROSTRUCTURE["gb_thickness"], gb_type=MICROSTRUCTURE["gb_type"])
close("micro D_eff", m["D_eff"], REF["micro_D_eff"])
close("micro overall_factor", m["enhancement_ratio"], REF["micro_overall_factor"])

# -------------------------------------------------- SALib (seeded, exact)
print("\nSALib (seeded Latin hypercube -> PAWN + Borgonovo delta):")
import numpy as np
from SALib.analyze import delta as delta_an, pawn
from SALib.sample import latin

problem = {"num_vars": 3, "names": ["a", "b", "c"],
           "bounds": [[1.0, 10.0], [0.1, 1.0], [100.0, 1000.0]]}
X = latin.sample(problem, 256, seed=12345)
Y = np.log10(X[:, 0]) * X[:, 1] + np.sqrt(X[:, 2])
close("SALib X sum", float(X.sum()), 142364.52517734436)
close("SALib Y mean", float(Y.mean()), 23.05501556524375)
for i, want in enumerate([0.17518028846153846, 0.14708533653846154, 0.6875]):
    close(f"pawn_median[{i}]",
          float(pawn.analyze(problem, X, Y, S=10, seed=12345,
                             print_to_console=False)["median"][i]), want)
_dl = delta_an.analyze(problem, X, Y, num_resamples=10, seed=12345,
                       print_to_console=False)
for i, want in enumerate([0.10706087473576083, 0.06905348258240432,
                          0.6947500046510651]):
    close(f"delta[{i}]", float(_dl["delta"][i]), want)

# ---------------------------------- real SA artefacts (needs the workspace)
print("\nshipped SA artefacts:")
# Follows the active study rather than naming a folder: it used to hardcode
# `Application/`, which no longer exists. Note the pinned shapes and driver rankings
# below were MEASURED on Application/sa_results, and Application's notebooks were not
# identical to Guo's — so the first time Guo_etal_2025/sa_results/ holds these CSVs,
# this block will assert Application's numbers against Guo's data. Re-measure then;
# failing loudly is the intent, as with a missing REFERENCE entry.
R = os.path.join(os.path.dirname(ACTIVE_STUDY_PATH), "sa_results")
# The isothermal notebooks write one comparison per temperature
# (compare_delta_flux_T<K>.csv) and tag routeB/master rows with temperature_K;
# only the older Application/ notebooks write the untagged compare_delta_flux.csv.
# Use the untagged file when present, else the hottest temperature's.
import glob as _glob
_T_SA = None
_cmp = os.path.join(R, "compare_delta_flux.csv")
if not os.path.exists(_cmp):
    _tagged = _glob.glob(os.path.join(R, "compare_delta_flux_T*.csv"))
    if _tagged:
        _T_SA = max(int(os.path.basename(f)[len("compare_delta_flux_T"):-4]) for f in _tagged)
        _cmp = os.path.join(R, f"compare_delta_flux_T{_T_SA}.csv")
needed = ["routeB_givendata.csv", "master_clusters.csv", _cmp]
if not all(os.path.exists(os.path.join(R, f)) for f in needed):
    # Expected for the shipped workspace: the SA result CSVs are deliberately
    # not distributed (see PACKAGING_1.0.0.md), so this section only runs in the
    # development tree. It is not a failure.
    try:
        _R_show = os.path.relpath(R)
    except ValueError:            # different drive on Windows
        _R_show = R
    print(f"SKIP  {_R_show}/ CSVs absent — not shipped; run the sensitivity notebooks first")
else:
    import pandas as pd
    from calculations.sensitivity import (
        parallel_coordinates_samples, parallel_coordinates_sensitivity,
        top_drivers,
    )
    rb = pd.read_csv(os.path.join(R, "routeB_givendata.csv"))
    mc = pd.read_csv(os.path.join(R, "master_clusters.csv"))
    cf = pd.read_csv(_cmp)
    if _T_SA is not None:
        rb = rb[rb["temperature_K"] == _T_SA]
        mc = mc[mc["temperature_K"] == _T_SA]
    # The CSV shapes and driver rankings pinned here were measured on a scan that
    # still sampled nine trapping inputs, which no longer exist. Re-measure them from
    # the first scan made without trapping; until then only the figures are checked.
    # Figure HTML length is NOT asserted: it varies with the embedded plotly
    # version string. Only that a figure builds at all.
    n1 = len(parallel_coordinates_sensitivity(cf, title="C").to_html(
        include_plotlyjs="cdn"))
    dims = list(top_drivers(rb, "metal", "flux", k=5)) + ["flux"]
    n2 = len(parallel_coordinates_samples(mc[mc["regime"] == "metal"], dims,
                                          color_by="flux").to_html(
        include_plotlyjs="cdn"))
    print(f"OK    {'parcoords figures build':<34} {n1} / {n2} chars")

print("=" * 78)

if EMIT:
    if failures:
        # The study-independent literals still ran; if one of those broke, the numbers
        # just measured are not trustworthy enough to paste.
        print(f"EMIT ABORTED — {len(failures)} study-independent check(s) failed:")
        for f in failures:
            print(f"  - {f}")
        sys.exit(1)
    print(f"Paste into REFERENCE in {os.path.basename(__file__)}:\n")
    print(f"    {ACTIVE_STUDY_NAME!r}: {{")
    width = max(len(repr(k)) for k in _measured)
    for k, v in _measured.items():
        print(f"        {repr(k) + ':':<{width + 1}} {v!r},")
    print("    },")
    sys.exit(0)

if failures:
    print(f"SCIENTIFIC SMOKE TEST FAILED — {len(failures)} check(s):")
    for f in failures:
        print(f"  - {f}")
    sys.exit(1)
print("SCIENTIFIC SMOKE TEST PASSED")
