"""Whole ten replay and a separate check in the native sharp letters."""

import json
from itertools import permutations
from pathlib import Path

import numpy as np

from . import outward as o

DATA = json.loads(Path(o.__file__).with_suffix(".json").read_bytes())


def test_registered_release():
    run = o.report()
    for arm in "NP":
        got = run.pop(arm)
        for k, expected in DATA[arm].items():
            np.testing.assert_allclose(got[k], expected, atol=3, rtol=0)
        assert got.keys() == DATA[arm].keys()
    assert json.loads(json.dumps(run)) == {
        k: v for k, v in DATA.items() if k not in ("N", "P")
    }


def test_all_tagged_preimages_and_native_orders():
    v = o.c.guide.v5
    for arm, held, weak, change in (("N", 4, (4, 5, 5), 1), ("P", 5, (4, 4, 5), -8)):
        # Enumerate the entire tagged set. The three swaps are involutions,
        # so closure also excludes entry from any uncounted sharp word.
        tagged = set()
        for a, b, d in permutations((1, 2, 3)):
            for i, j, k in set(permutations(weak)):
                tagged.add((a, a, i, j, b, b, k, d, d, held))
                tagged.add((a, a, i, j, b, b, k, d, held, d))
        assert len(tagged) == 36
        h = o.transfer(change)
        assert abs(h - DATA[arm]["hop"] / o.UNIT) < 1e-9
        for w in tagged:
            assert sorted(w) == [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
            assert w[0] == w[1] and w[4] == w[5]
            assert w[:8] + w[8:][::-1] in tagged
            e = sum(v.Q[k] for k in w[:9])
            assert e == -v.Q[w[9]]
            if w[9] == held:
                assert 1 - e**2 == change
        for name in (1, 2, 3):
            for pair in ((name, held), (held, name)):
                edges = [(0, 1)]
                primary = v.primary(pair, edges, (-v.Q[pair[-1]],))
                dist = v.distribution(v.release(primary, edges, 1))
                assert abs(dist[pair[::-1], (-v.Q[pair[0]],)] - h) < 1e-13


def test_first_transfer_and_missing_record():
    for arm, margin in (("N", 0.00398), ("P", 0.00832)):
        row = DATA[arm]
        h = o.transfer(row["delta"])
        assert 0.499 < h < 0.501
        a, b, c, d = [np.array(row[str(t)]) / o.UNIT for t in (2, 3, 6, 7)]
        copied = np.array(row["copied_7"]) / o.UNIT
        assert row["2"] == row["parked_3"] and row["6"] == row["copied_6"]
        assert a[3] == 0 and b[3] > 0.008
        np.testing.assert_allclose(b[2:], h * a[:2], atol=2e-9, rtol=0)
        np.testing.assert_allclose(b[:2], (1 - h) * a[:2], atol=2e-9, rtol=0)
        np.testing.assert_allclose(d[:2] + d[2:], c[:2] + c[2:], atol=2e-9, rtol=0)
        np.testing.assert_allclose(
            copied[2:], h * c[:2] + (1 - h) * c[2:], atol=2e-9, rtol=0
        )
        assert d[3] - max(h, 1 - h) * (d[1] + d[3]) > margin
        assert copied[3] <= max(h, 1 - h) * (copied[1] + copied[3]) + 2e-9
        # Conservative bound for two unconditional rates at .001 error each.
        assert (1 - 0.501) * (d[3] - 0.001) - 0.501 * (d[1] + 0.001) > 0.0029
