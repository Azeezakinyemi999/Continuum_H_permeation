"""A model evaluation that fails must be visible as a failure.

A failed evaluation returns NaN outputs, regime 'undefined' and an 'error' message,
and the scan counts failures out loud. A sentinel flux such as 1e-20 would read as
-20 on the log10 scale the indices use, and a NaN total flux in L3L6 would make every
flux weight 0, so argmax over (0, 0, 0) would label the row 'surface'.
"""
import numpy as np
import pytest

from calculations.sensitivity import (
    level3_model_wrapper, level3L6_model_wrapper, run_global_lhs_scan,
    SCAN_OUTPUT_FIELDS_L3, SCAN_LABEL_FIELDS_L3,
)
import calculations.surface_kinetics as sk

# Defect area fractions summing past 1 make both models raise.
IMPOSSIBLE = {'f_pinhole': 0.6, 'f_crack': 0.6, 'f_gb_defect': 0.1}


@pytest.mark.parametrize("wrapper", [level3_model_wrapper, level3L6_model_wrapper])
def test_failure_returns_nan_and_undefined(wrapper):
    with pytest.warns(RuntimeWarning, match="failed"):
        rec = wrapper(IMPOSSIBLE, return_full_record=True)
    assert np.isnan(rec['flux']) and np.isnan(rec['permeability'])
    assert np.isnan(rec['PRF'])   # returned on success, so NaN on failure
    assert rec['regime'] == 'undefined'
    assert rec['error']


def test_nan_total_flux_is_not_labelled_surface(monkeypatch):
    real = sk.calculate_path_flux_L6

    def broken(*a, **k):
        out = real(*a, **k)
        if k.get('path_type') == 'crack':
            out = dict(out, flux=np.nan)
        return out
    monkeypatch.setattr(sk, 'calculate_path_flux_L6', broken)
    with pytest.warns(RuntimeWarning):
        rec = level3L6_model_wrapper({'f_crack': 1e-3})
    assert rec['regime'] == 'undefined'
    assert 'crack' in rec['error']


def test_a_failed_defect_path_fails_the_sample():
    # No dissociation on the bare metal: the pinhole path cannot solve while the intact path
    # still does. The solver skips the pinhole and lists it in failed_paths; summing the paths
    # that solved would understate the flux, so the wrapper must fail the whole sample.
    with pytest.warns(RuntimeWarning, match="failed"):
        rec = level3L6_model_wrapper({'k_diss_metal_ref': 0.0}, return_full_record=True)
    assert rec['regime'] == 'undefined' and np.isnan(rec['flux'])
    assert rec['error'].endswith("failed path(s): ['pinhole']")


def test_scan_counts_failures(capsys):
    ranges = {'f_pinhole': [1e-3, 0.99], 'f_crack': [0.2, 0.5]}
    with pytest.warns(RuntimeWarning):
        df, _ = run_global_lhs_scan(
            ranges, 50, wrapper=level3_model_wrapper,
            output_fields=SCAN_OUTPUT_FIELDS_L3, label_fields=SCAN_LABEL_FIELDS_L3,
            verbose=False)
    failed = df['error'] != ''
    assert failed.any() and (~failed).any()
    assert (df.loc[failed, 'regime'] == 'undefined').all()
    assert df.loc[failed, 'flux'].isna().all()
    assert f"{failed.sum()}/50 draws failed" in capsys.readouterr().out
