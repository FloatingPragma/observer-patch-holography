"""Independent labelled-colour paths, ordinary comparisons and negative controls."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.star_transport import (
    angular,
    carrier as c,
    ground,
    response as r,
)


def labelled(c0, col):
    """All six labelled orders, with no fermionic signs in the subsequent swaps."""
    output = {}
    cluster = c.star(c0)
    for i, v in enumerate(col):
        if not v:
            continue
        weak = cluster[i]
        colors = [z for z in cluster if z != weak]
        f = []
        for leaf in cluster[1:]:
            edge = tuple(sorted((c0, leaf)))
            f.append((edge, (3 if leaf == weak else -1) * (1 if edge[0] == c0 else -1)))
        for j, perm in enumerate(permutations(colors)):
            sign = (1, -1, -1, 1, 1, -1)[j]
            output[((weak, *perm), tuple(sorted(f)))] = sign * v
    return output


def step(packet):
    """Direct 18 H on all four named stocks, with vacancy spectators."""
    result = Counter()
    Qs = (-3, 1, 1, 1)
    for state, w in packet.items():
        places, field = state
        particles = {p: i for i, p in enumerate(places)}
        result[state] += w * sum(t * t for _, t in field)
        edges = {tuple(sorted((a, b))) for a in places for b in c.around(a)}
        for a, b in edges:
            i, j = particles.get(a), particles.get(b)
            mismatch = i is None or j is None
            result[state] += (9 + 144 * mismatch) * w
            loc = list(places)
            if i is not None:
                loc[i] = b
            if j is not None:
                loc[j] = a
            links = dict(field)
            links[a, b] = (
                links.get((a, b), 0)
                + (0 if j is None else Qs[j])
                - (0 if i is None else Qs[i])
            )
            if not links[a, b]:
                del links[a, b]
            result[tuple(loc), tuple(sorted(links.items()))] -= 9 * w
    return {key: v for key, v in result.items() if v}


def test_labelled_translation():
    # This route does not use carrier's current, action, signs or distance pruning.
    u = c.MODES[0]
    x, y = labelled(c.A, u), labelled(c.B, u)
    normalization = sum(w * w for w in x.values())
    for _ in range(3):
        x, y = step(x), step(y)
    assert sum(v * y.get(key, 0) for key, v in x.items()) == 0
    z = step(y)
    assert Q(
        sum(v * z.get(key, 0) for key, v in x.items()), normalization * 18**7
    ) == Q(1, 64)


def test_moments_and_residual():
    out = c.geometry()
    assert out["reentry"] == {1: 192, 2: 144}
    assert out["ritz"]["variance_factor"] == Q(2210, 729)
    assert out["ritz"]["residual"] < 0.14
    for med, expected in (("4", -1985), ("0", -48481)):
        u, v = out["angular_moments"][med]
        assert not any(u[:7]) and u[7] == Q(1, 64)
        assert not any(v[:11]) and v[11] == Q(expected, 1536)


def test_lower_state_versus_unread():
    angular.identity()
    pkt = r.prepare()
    x, y = r.release.POSITIONS.T
    pair = []
    for sign in (1, -1):
        W = sign * (x + 0.01 * (x * x - y * y))
        pair.append(
            [
                r.reading(pkt, r.release.POSITIONS, W, sel)["inward"]
                for sel in ("lower", "upper", "unread")
            ]
        )
    assert all(a > 0 > b for a, b, _ in pair)
    assert abs(pair[0][2] + pair[1][2]) < 1e-11
    assert np.isclose(pair[1][0] / pair[0][0], 9 / 13)
    assert np.allclose(r.tree_blank()["squared_leakage"], 1.34960042)


def test_release_and_ground():
    for name, run in (("measurements", r.survey), ("ground", ground.survey)):
        computed = json.loads(json.dumps(r.stable(run()), default=str))
        saved = json.loads((r.HERE / (name + ".json")).read_text())
        assert r.matches(computed, saved)
        assert len(saved["regular"]) == 17
        for item in saved["regular"]:
            for row in item["records"]:
                assert row.get("selected", row.get("lower")) > 0
                if "upper" in row:
                    assert row["upper"] < 0
    assert saved["lifted_mean_energy"] > 64
    assert [s for s, b in saved["sectors"].items() if b["below"][1]] == [
        "001",
        "010",
        "100",
    ]
