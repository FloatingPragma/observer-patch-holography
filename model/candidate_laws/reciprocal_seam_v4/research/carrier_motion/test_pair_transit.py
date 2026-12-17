"""Dense evolution check independent of the interval contact blocks."""

import numpy as np

from . import pair_transit as t
from .test_motion import same, saved


def test_first_support_and_all_orders():
    r = t.make()
    same(r, saved("pair_transit"))
    s, _, y, _ = t.strand_motion.apparatus()
    U = t.strand_motion.unitary(s)
    pos = np.array(t.strand_motion.JOINT)[y, 0]
    ix = [np.flatnonzero(pos == t.strand_motion.NAMES.index(x)) for x in t.PLACES]
    observed = np.array(r["fresh_counts"]["counts"])
    assert np.all(observed.sum(-1) == 2**16)
    for i, a in enumerate(ix):
        for j, b in enumerate(ix):
            k = r["first_returns"][i][j]
            if i == j:
                assert k == 0
                continue
            assert k in [1, 2]
            if k == 2:
                assert np.max(abs(U[np.ix_(b, a)])) < 1e-13
            Q = np.linalg.matrix_power(U, k)[np.ix_(b, a)]
            floor = np.linalg.svd(Q, compute_uv=False)[-1] ** 2
            assert floor + 1e-13 >= r["probability_lower"][i][j] > 0.00629


def test_timing_control_survives_all_depth_scales():
    r = saved("pair_transit")
    d = np.array(r["paired_ruler"]["E"]["distance"])
    assert abs(d[0, 1] + d[1, 2] - d[0, 2]) < 1e-12
    assert r["per_reading_slack_lower"] > 0.62
    assert r["depth_ratio_if_flight"][1] < 0.678
    assert r["paired_ruler"]["A"]["depth_to_transverse"] > 0.9437
    # A truly additive instrument with asymmetric local lags passes.
    i = np.array([0.1, 0.32, 0.03, 0.25])
    j = np.array([0.8, 0.24, 0.2, 0.17])
    T = 4 * d + i[:, None] + j[None, :]
    L = T + T.T - np.diag(T)[:, None] - np.diag(T)[None, :]
    np.testing.assert_allclose(L, 8 * d, atol=1e-14, rtol=0)
