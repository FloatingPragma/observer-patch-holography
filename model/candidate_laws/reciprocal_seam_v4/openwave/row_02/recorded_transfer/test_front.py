"""Cross-check the equal-coordinate timing comparison and its count bounds."""

import numpy as np

from . import detector as d, front, read


def test_only_hidden_terms_change_at_reference():
    (p, records, _), _ = d.instruments(0)
    first = records[1, 0, 4]-records[0, 0, 4]
    x, y = front.reflected(p, first)
    for rho in (x, y):
        assert np.linalg.eigvalsh(rho).min() > .02
        assert abs(np.trace(rho)-1) < 1e-12
    np.testing.assert_allclose(d.ranges.Q.T @ (x-y) @ d.ranges.Q, 0, atol=1e-12)
    assert abs(np.trace(p @ (x-y))) < 1e-12
    assert abs(np.trace(first @ x)) < 1e-12
    assert np.trace(first @ y).real > 1.3e-6
    # Compare independent direct propagation, retaining the shared refusal.
    s, gates, lower, basis = d.apparatus(0)
    refused, parked, sent = d.booking(s, gates, basis, 5)
    for i, arm in enumerate((parked, sent)):
        v = np.stack([refused, arm])
        for lag in range(7):
            v = gates[(lag+1) % 2] @ v
            for rho in (x, y):
                prob = sum(np.diag(a @ rho @ a.conj().T).real @ lower[:, 3] for a in v)
                assert abs(prob-np.trace(records[i, 0, lag] @ rho)) < 1e-12


def test_replayed_counts_and_all_launch_bound():
    summary, tables = front.replay()
    expected = (((7, 5), (4, 4)), ((7, 7), (6, 6)))
    assert sum(x.size for t in tables for x in [*t["held"], t["signs"]]) == 1188
    for panel, receivers, stops in zip(tables, summary, expected, strict=True):
        (_, records, _), _ = d.instruments(panel["field"])
        for r, (test, first) in enumerate(zip(receivers, stops, strict=True)):
            j = (7, 6)[r]-1
            effects = records[1, r, j]-records[0, r, j]
            assert np.linalg.eigvalsh(effects)[-1] < test["upper"] < -.00055
            a, b = test["readings"]
            assert (a["first"], b["first"]) == first
            assert read.overlaps(a["depth"], b["depth"])
            assert b["prediction"][1] < a["prediction"][0]
            for row in (a, b):
                assert row["admission_agrees"] and row["signs_agree"]
                assert read.overlaps(row["price"], row["prediction"])


def test_dont_skip_ambiguous_stops():
    counts = np.zeros((2, 4), dtype=np.int64)
    counts[0, 1] = round(front.THRESHOLD*d.DRAWS)
    counts[1, 2] = d.DRAWS
    assert front.first_visible(counts) is None
