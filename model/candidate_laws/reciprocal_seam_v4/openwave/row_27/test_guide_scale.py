"""Hold the original contact slots and signed chart back from the listener test."""

from itertools import combinations, permutations
import json

import numpy as np
import pytest

from . import guide_scale as g


def test_registration_and_independent_triangles():
    receipt = json.loads(g.OUT.read_bytes())
    assert g.report() == receipt
    dirs = np.array([[2, 0], [-1, 1], [-1, -1]])
    for source, q25, ends in zip(
        json.loads(g.IN.read_bytes())["sources"], [4, 7, 7], [16, 13, 19], strict=True
    ):
        k = source["entry"]
        group = receipt["entries"][k]
        rows = {r[1]: r for r in receipt["rows"][k]}
        assert len(rows) == group["listeners"] and len(group["areas"]) == 8
        assert len(set(group["alternate_squared_numerators"])) > 1
        homes = source["owners"]
        path = [np.zeros(2, int)]
        for j, (a, b) in enumerate(source["slots"]):
            x, y = rows[homes[j]], rows[homes[j + 1]]
            assert (x[6 + a], x[9 + a]) == (y[0], b)
            assert (y[6 + b], y[9 + b]) == (x[0], a)
            parity = int(x[3 + a] in g.AXES[1])
            t = g.AXES[parity].index(x[3 + a])
            assert y[3 + b] == g.AXES[1 - parity][t]
            path.append(path[-1] + (-1) ** parity * dirs[t])
        for i, j in combinations(range(6), 2):
            a, b = path[i] - path[j]
            assert a * a + 3 * b * b == 4 * group["squares"][f"{i + 1}{j + 1}"]
        assert group["squares"]["25"] == q25 and group["squares"]["16"] == ends
        assert group["midpoint_fourths"][1:5] == [7, 1, 1, 7]
        for i, x in enumerate(path):
            a, b = 2 * x - path[2] - path[3]
            assert a * a + 3 * b * b == 4 * group["midpoint_fourths"][i]


def test_unknown_permutations_and_lost_response():
    perms = list(permutations(range(3)))
    for item in json.loads(g.OUT.read_bytes())["entries"].values():
        homes = item["owners"]
        K = np.array(item["self_numerators"][-1]) // (item["denominator"] // 3)
        assert np.array_equal(K, 3 * np.eye(3) - 1)
        raw = {(x, y): np.array(u).reshape(3, 3) for x, y, *u in item["taps"]}
        assert len(raw) in (50, 46, 73)
        for step in range(6):
            tapped = {}
            for (x, y), v in raw.items():
                a = perms[(x + step) % 6]
                b = perms[(y + step) % 6]
                tapped[x, y] = np.sign(v[np.ix_(b, a)]) * np.arange(1, 10).reshape(3, 3)
            counts, frames, aliases = g.recover(homes, tapped)
            assert len(aliases) == len(item["ambiguous"])
            assert g.squares(counts[:, frames[-1]], K) == item["squares"]
        del raw[homes[0], homes[1]]
        with pytest.raises(ValueError):
            g.recover(homes, raw)
