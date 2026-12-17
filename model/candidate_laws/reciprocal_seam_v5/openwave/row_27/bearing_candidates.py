"""Can two receivers distinguish the direction of a prompt return on fork 204?"""

import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from ... import dynamics as v5
from ...research.holography.common.settled.walk import survey
from ..world import frames, lens_archive

BASE = 1600534000
OUT = Path(__file__).with_suffix(".json")
TREE = [(550, 729), (729, 731), (731, 728), (728, 776), (730, 777), (731, 730)]
N = 2**18
SEED = 202612171317


def panel():
    paths = survey.sources()  # checks World manifest, both extracts and their overlap
    doc = json.loads((survey.HERE / "extend.json").read_bytes())
    rows = {r[0]: r for r in doc["rows"]}
    ldc = lens_archive.ldc(rows)
    off = BASE - doc["base"]
    ranks = {}
    for a, row in rows.items():
        for b, rank in lens_archive.links(row).items():
            if b in rows and a < b and rank:
                assert lens_archive.links(rows[b])[a] == rank
                ranks[a - off, b - off] = rank
    assert len(ranks) == 17
    # Ten named homes, including the possible shortcut between seats 1 and 6.
    for _, _, chart in frames.frames()[1]:
        pts = np.array([chart[h] for h in paths["guide"][0]])
        assert not np.any(np.cross(pts - pts[0], pts[1] - pts[0]))
    views = [{h - BASE: np.array(p) for h, p in v.items()} for v in ldc["views"]]
    return ranks, views


def bearings(view, edges):
    """Doubled midpoint displacements. Use no fitted angle or absolute scale."""
    d = view[731] - view[729]

    def ray(i, j):
        return view[i] + view[j] - view[729] - view[731]

    def sine2(v):
        return 1 - F(int(v @ d) ** 2, int(v @ v) * int(d @ d))

    assert np.array_equal(ray(731, 730), 2 * d)
    assert np.array_equal(ray(730, 777), 4 * d)
    u = ray(731, 728)
    assert np.array_equal(u, [-2, 0, 0]) and np.array_equal(ray(728, 776), 2 * u)
    small = {}
    for i, j in edges:
        v = ray(i, j)
        if v @ d > 0 and 0 < sine2(v) <= F(1, 10) ** 2:
            small[i, j] = sine2(v)
    assert set(small) == {(770, 771), (781, 783)}
    assert np.any(np.cross(*(ray(*e) for e in small)))
    return str(sine2(u)), str(small[770, 771]), str(small[781, 783])


def sector(ranks):
    assert [ranks[tuple(sorted(e))] for e in TREE] == [1, 3, 19, 20, 27, 31]
    word = {i: 4 * int(i == 729) for e in TREE for i in e}
    s = v5.Sector(TREE, word, [0] * len(TREE))
    assert s.layers == ((0, 4), (1,), (2,), (3, 5))
    return s


def returns(layers):
    """Exact pre-layer locations through the first two source appointments."""
    answers = {}
    live = {(731,): F(9, 10)}
    for k in range(1, 9):
        layer = layers[(1 + k) % len(layers)]
        after = {}
        for path, p in live.items():
            if 1 in layer and path[-1] in TREE[1]:
                answers[path] = p
                continue
            if k == 8:
                after[path] = p
                continue
            options = next((TREE[i] for i in layer if path[-1] in TREE[i]), (path[-1],))
            for seat in options:
                after[(*path, seat)] = p / len(options)
        live = after
    assert sum(answers.values()) + sum(live.values()) == F(9, 10)
    return answers


def report():
    ranks, views = panel()
    angles = Counter(bearings(v, ranks) for v in views)
    s = sector(ranks)
    hits = returns(s.layers)
    # One draw per trial, pooling late trajectories and retaining all failures.
    trials = np.random.default_rng(SEED).integers(160, size=N)
    bins = [F(1, 10), *hits.values(), F(9, 10) - sum(hits.values())]
    assert all((160 * p).denominator == 1 for p in bins)
    counts = np.histogram(trials, np.cumsum([0] + [int(160 * p) for p in bins]))[0]
    return {
        "manifest": survey.stream.PIN,
        "extension": survey.PIN,
        "add_to_home": BASE,
        "layers": [[list(TREE[i]) for i in layer] for layer in s.layers],
        "sin2_branch_770_781_then_views": [[*k, v] for k, v in sorted(angles.items())],
        "seed": SEED,
        "attempts": N,
        "refused": int(counts[0]),
        "replies": [
            {
                "trace": list(path),
                "visits": len(path) // 4,
                "p": str(p),
                "count": int(n),
            }
            for (path, p), n in zip(hits.items(), counts[1:-1], strict=True)
        ],
        "late": int(counts[-1]),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
