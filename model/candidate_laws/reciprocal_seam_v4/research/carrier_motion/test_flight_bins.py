"""Check the bin certificate independently with dense generators."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm

from . import flight_bins as f
from .test_motion import same, saved


def test_receipt():
    same(f.make(), saved("flight_bins"))


def test_direct_transfer_and_reverse_order():
    r = saved("flight_bins")
    s, w, _, _ = f.strand_motion.apparatus()
    names = np.array(
        ["".join(x for x, z in zip("ABCDE", row, strict=True) if z >= 4) for row in w]
    )
    gate = [expm(-1j * s._generator(layer)) for layer in s.layers]
    U = gate[2] @ gate[1] @ gate[0]
    reverse = gate[0] @ gate[1] @ gate[2]
    np.testing.assert_allclose(U.T, reverse, atol=2e-14, rtol=0)
    q = U @ U
    for i, a in enumerate(r["placements"]):
        for j, b in enumerate(r["placements"]):
            if i == j:
                continue
            ix = np.ix_(names == b, names == a)
            if r["first_support"][i][j]:
                assert (
                    np.linalg.svd(U[ix], compute_uv=False)[-1] ** 2
                    >= r["off_diagonal_first_floor"] - 1e-13
                )
            else:
                assert np.max(abs(U[ix])) < 1e-13
            if a not in f.CYCLE:
                continue
            k = f.CYCLE.index(a)
            for p, op in enumerate([U, q]):
                if b == f.CYCLE[(k + 1 - 2 * p) % 4]:
                    low = r["forward_first_and_reverse_second_floors"][k][p]
                    assert (
                        np.linalg.svd(op[ix], compute_uv=False)[-1] ** 2 + 1e-13 >= low
                    )


def test_minimum_by_directed_triangles():
    r = saved("flight_bins")
    X = np.array(r["first_support"], bool)
    one_way = (X & ~X.T).astype(int)
    assert np.trace(np.linalg.matrix_power(one_way, 3)) == 0
    assert np.trace(np.linalg.matrix_power(one_way, 4)) == 8
    assert len(list(combinations(range(10), 3))) == r["metric_test"]["triples_fitted"]
    # The directed alternative satisfies all first masks on these four sites.
    times = np.array(r["metric_test"]["asymmetric_durations_threshold_8"])
    ix = [f.NAMES.index(k) for k in f.CYCLE]
    np.testing.assert_array_equal(times <= 8, X[np.ix_(ix, ix)])
    assert (times[:, None, :] <= times[:, :, None] + times[None, :, :]).all()
    assert not np.array_equal(times, times.T)


def test_standard_and_gain():
    r = saved("flight_bins")
    counts = np.array(r["simulated"]["counts"])
    n = r["simulated"]["N"]
    assert np.all(counts.sum(axis=2) == n)
    for k, site in enumerate(f.CYCLE):
        nxt = f.NAMES.index(f.CYCLE[(k + 1) % 4])
        prev = f.NAMES.index(f.CYCLE[k - 1])
        assert counts[k, 0, nxt] / n > 0.012 + 370 * 0.0003
        assert counts[k, 0, prev] == 0 < counts[k, 1, prev]
    assert r["simulated"]["first_stop_failure_bound"] < 4e-7
    assert r["old_bin_margin"] > 0.1
    # Direct comparison from the placement vectors, without the four-arm formula.
    q = saved("native_echo")["trials"]
    for guide in ("birth", "changed"):
        for home in ("A", "E"):
            p = np.array(q[guide]["readings"][home]["calibrated"]["positions"])
            ids = [f.NAMES.index(k) for k in f.CYCLE]
            for scale in [0, 0.1, 1, 5, 100]:
                x = p[ids] * np.array([scale, 1, 1])
                dif = np.linalg.norm(x - np.roll(x, 1, axis=0), axis=1)
                val = dif[0] + dif[2] - dif[1] - dif[3]
                if guide == "birth":
                    assert val > 0.04163
                else:
                    assert abs(val) < 1e-12
