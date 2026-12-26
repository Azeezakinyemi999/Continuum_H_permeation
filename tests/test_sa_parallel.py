"""Running the SA stages in worker processes must not change a single number."""
import numpy as np
import pandas as pd
import pytest

from calculations.sensitivity import (
    run_global_lhs_scan, givendata_sensitivity_by_regime, level3_model_wrapper,
    SCAN_OUTPUT_FIELDS_L3, SCAN_LABEL_FIELDS_L3, PARALLEL_MIN_DRAWS,
)
from calculations.config.model_config import SUGGESTED_RANGES_LEVEL3

pytestmark = pytest.mark.slow   # starts worker processes: ~10 s


def test_parallel_scan_is_identical_to_serial():
    ranges = {k: v for k, v in SUGGESTED_RANGES_LEVEL3.items() if k != 'temperature'}
    kw = dict(wrapper=level3_model_wrapper, output_fields=SCAN_OUTPUT_FIELDS_L3,
              label_fields=SCAN_LABEL_FIELDS_L3, fixed_params={'temperature': 900.0},
              verbose=False)
    a, _ = run_global_lhs_scan(ranges, PARALLEL_MIN_DRAWS, n_jobs=1, **kw)
    b, _ = run_global_lhs_scan(ranges, PARALLEL_MIN_DRAWS, n_jobs=3, **kw)
    pd.testing.assert_frame_equal(a, b, check_exact=True)


def test_parallel_indices_are_identical_to_serial():
    rng = np.random.default_rng(1)
    clusters = {}
    for r in ('x', 'y'):
        df = pd.DataFrame(rng.uniform(size=(300, 3)), columns=['a', 'b', 'c'])
        df['flux'] = np.exp(3 * df['a'] + df['b'])
        df['theta'] = df['c'] ** 2
        clusters[r] = df
    kw = dict(output_metrics=['flux', 'theta'], log_metrics=('flux',), n_dummy=4,
              delta_resamples=10, verbose=False)
    s = givendata_sensitivity_by_regime(clusters, ['a', 'b', 'c'], n_jobs=1, **kw)
    p = givendata_sensitivity_by_regime(clusters, ['a', 'b', 'c'], n_jobs=3, **kw)
    for r in s:
        for m in s[r]:
            assert s[r][m]['floor'] == p[r][m]['floor']
            assert s[r][m]['floor_pawn'] == p[r][m]['floor_pawn']
            np.testing.assert_array_equal(s[r][m]['delta']['delta'], p[r][m]['delta']['delta'])
            np.testing.assert_array_equal(s[r][m]['pawn']['median'], p[r][m]['pawn']['median'])


def test_workers_run_single_threaded_blas_and_restore_the_environment():
    """Each worker's BLAS gets one thread (n_jobs workers already fill the CPUs), and the parent's
    environment is as it was once the pool closes."""
    import os
    from calculations.sensitivity import BLAS_THREAD_VARS, _worker_pool, _worker_thread_env
    before = {k: os.environ.get(k) for k in BLAS_THREAD_VARS}
    with _worker_pool(2) as pool:
        seen = pool.submit(_worker_thread_env).result()
    assert seen == {k: '1' for k in BLAS_THREAD_VARS}
    assert {k: os.environ.get(k) for k in BLAS_THREAD_VARS} == before
