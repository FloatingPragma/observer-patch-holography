"""Use two five-edge halves to check the anonymous reconstruction independently."""

from itertools import product

import numpy as np
import pytest

from . import rail_pool as pool
from .rail_motion import read


def half_scan(f, target):
    """Long-double comparisons on the exact alphabet, outside the fixed-point code."""
    a = np.longdouble(1) / np.sqrt(np.longdouble(5))
    words = np.array(list(product([-1, -a, a, 1], repeat=5)))
    x = words @ f[:, :5].T
    y = words @ f[:, 5:].T
    cols = []
    for z in target.T:
        # Filter using the second date before reserving the other two.
        i, j = np.nonzero(abs(x[:, None, 1] + y[None, :, 1] - z[1]) < 0.00220002)
        er = np.max(abs(x[i] + y[j] - z), axis=1)
        assert abs(er - 0.0022).min() > 1.0e-8
        ok = er < 0.0022
        cols.append(np.hstack([words[i[ok]], words[j[ok]]]))
    return cols


def test_two_halves_and_the_held_ruler():
    r = read("rail_pool")
    chart = read("rail_reconstruction")
    direct = read("rail_signals")
    for arm in r["arms"].values():
        gates = arm["settings"]
        raw = np.array(arm["counts"])
        signed = (raw[:, :, 2] - raw[:, :, 1]) / r["shots"]
        f = np.asarray(arm["populations"]) / r["shots"]
        cols = half_scan(f[:3], signed[:3, gates])
        assert list(map(len, cols)) == arm["column_counts"]
        port = -np.asarray(r["probes"])[:, gates] / r["grid"]
        words = []
        for v in product(*cols):
            dist = np.max(abs(np.asarray(v).T[:, None] - port[None]), axis=-1)
            if dist.min(axis=1).max() < 1.0e-7:
                words.append(dist.argmin(axis=1).tolist())
        assert words == [arm["recovered"]]
        assert words[0] == [q for i, j, p, q, w in direct["edges"]]
        # The two charts are exactly the earlier individual survey in G axes.
        assert arm["gram"] == chart["survey"]["gram"]
        sv = np.linalg.svd(signed[:3, gates], compute_uv=False)
        assert sv[-1] > 0.026
        assert arm["held_count"] == 63 and arm["pooled_max_error"] < 0.000367
        assert (
            abs(signed + f @ np.array(r["probes"])[words[0]] / r["grid"]).max() < 0.0005
        )


def test_erasing_a_direction_or_a_clock_date():
    r = read("rail_pool")
    a = r["arms"]["P"]
    ends = [z[:2] for z in read("rail_signals")["edges"]]
    f = np.asarray(a["populations"])
    code = np.asarray(r["probes"])
    # Duplicate a date. All outcome totals must stay fixed.
    raw = np.asarray(a["counts"])
    raw[2] = raw[1]
    with pytest.raises(ValueError, match="Rank"):
        pool.solve(f, raw, "P", ends, code)
    signed = np.asarray(a["counts"])[:, :, 2] - np.asarray(a["counts"])[:, :, 1]
    with pytest.raises(ValueError, match="identify a port"):
        pool.decode(f[:3], signed[:3, [0, 1, 1]], (0, 1, 1), code)


def test_aggregate_counts_replay():
    fresh = pool.make()
    frozen = read("rail_pool")
    assert frozen["sampling_risk"] < 2.0e-5 and fresh["frame_miss"] < 1.0e-11
    for name, arm in fresh["arms"].items():
        for key in ("counts", "column_counts", "recovered", "rank_margin", "gram"):
            assert arm[key] == frozen["arms"][name][key]
