"""Independent real-valued check of the partition test and the near miss."""

import json
from math import log
import numpy as np

from . import live_partitions as p
from .test_live_overlap import simulate


def test_partition_certificate():
    record = json.loads(p.OUT.read_text())
    assert json.loads(json.dumps(p.receipt())) == record
    hits = []
    scores = set()
    d = p.live.bit.launch_directions()
    effects = np.stack([simulate(t) for t in (d["F"], d["R"], *p.reg.directions())])
    blank = np.array(p.live.BLANK) / 40
    for part in p.partitions(8):
        scores.add(part)
        w = np.empty(8)
        for subset in part:
            idx = list(subset)
            w[idx] = -log(sum(blank[idx]))
        f, r, v, u = effects @ w
        if abs(v) + abs(u) < 1e-10 and f > 1e-9 and 2 * r - f > -1e-9:
            hits.append([list(q) for q in part])
            assert r > f and abs(f - record["near"]["F"]) < 1e-10
            assert abs(r - record["near"]["R"]) < 1e-10
    assert len(scores) == 4140 and len(hits) == 2
    assert hits == record["screen"]["nonnegative_weight_candidates"]


def test_three_count_margin():
    # Discard the exterior sign. Count the odds at 23 then 34, one per visit.
    d = p.live.bit.launch_directions()

    def counts(table):
        z = simulate(table).reshape(2, 2, 2).sum(axis=1)
        return np.array([z[0, 0], z[0, 1] + z[1, 0], z[1, 1]])

    np.testing.assert_array_equal(counts(p.live.n.ID) * 2, [19, 18, 3])
    np.testing.assert_allclose(counts(d["F"]), [-3.5, 3.5, 0], atol=1e-12)
    np.testing.assert_allclose(counts(d["R"]), [0.625, -0.75, 0.125], atol=1e-12)
    assert 6 * 18**33 > 19**33
    assert (p.near_miss()["R"] - p.near_miss()["F"]) / 2048 > 4.60e-7
