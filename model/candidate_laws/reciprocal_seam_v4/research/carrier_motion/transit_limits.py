"""First support and an orientation control on two Level 202 strict writes."""

import argparse
import itertools
import json
from math import sqrt

import numpy as np
from flint import ctx

from . import aligned, born, network, opening, strand_motion
from . import strand_response as sr
from .registration import HERE, digest

OTHER = [1597177764, 1597177784, 1597177736, 1597177739, 1597177737]
# The first 14 bytes per material row, reproducible with --mounted.
PREFIX = [
    [1, 1, 1, 255, 5, 1, 5, 7, 42, 0, 32, 0, 23, 0],
    [2, 1, 2, 0, 18, 5, 5, 7, 40, 0, 41, 0, 42, 0],
    [0, 1, 2, 2, 52, 5, 24, 7, 0, 0, 43, 0, 40, 0],
    [1, 1, 1, 255, 5, 5, 5, 7, 44, 0, 23, 0, 43, 0],
    [1, 1, 1, 255, 5, 5, 1, 7, 46, 0, 44, 0, 47, 0],
]
LETTERS = "ABCDE"


def control(mounted=False):
    if mounted:
        _, _, _, keys, rows, *_ = opening.material()
        index = np.searchsorted(keys, OTHER)
        np.testing.assert_array_equal(keys[index], OTHER)
        np.testing.assert_array_equal(rows[index, :14], PREFIX)
    _, d = aligned.read()
    ids = np.searchsorted(d["names"], OTHER)
    np.testing.assert_array_equal(d["names"][ids], OTHER)
    versions = d["versions"][ids]
    np.testing.assert_array_equal(versions, np.arange(106, 111))
    rows = np.array(PREFIX, dtype=np.uint8)
    assert (
        rows[:, 0].tolist() == [1, 2, 0, 1, 1]
        and (rows[:, 1] == 1).all()
        and (rows[:, 7] == 7).all()
    )
    rank = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    links = []
    for i, (a, b) in enumerate(itertools.pairwise(ids)):
        j = np.flatnonzero(d["adjacent"][a] == b).item()
        k = np.flatnonzero(d["adjacent"][b] == a).item()
        assert rank[i, j] == rank[i + 1, k] > 0
        if i == 1:
            assert rows[i, 4 + j] == 18 and rows[i + 1, 4 + k] == 24
        links.append(
            [int(d["ports"][a, j]), int(d["ports"][b, k]), j, k, int(rank[i, j])]
        )
    return {
        "guide": OTHER,
        "contacts": links,
        "first_at_0": versions.tolist(),
        "row_prefix": PREFIX,
    }


def compare(other):
    s, W, _, _ = strand_motion.apparatus()
    ids = other["guide"]
    ix = np.argsort([q[4] for q in other["contacts"]])
    t = born.Sector(
        [(ids[k], ids[k + 1]) for k in ix],
        dict(zip(ids, [2, 4, 5, 3, 1], strict=True)),
        np.array([1, 1, -2, -1])[ix],
    )
    assert t.exterior == (0,) * 5
    P = np.array(t.words)[:, [t.owners.index(h) for h in ids]]
    order = [np.flatnonzero((P == w).all(axis=1)).item() for w in W]
    assert len(set(order)) == 120
    np.testing.assert_array_equal(
        np.array(t.fluxes)[order][:, np.argsort(ix)],
        np.array(s.fluxes)[:, [2, 0, 1, 3]],
    )
    for g, h in zip(s.layers, t.layers, strict=True):
        np.testing.assert_allclose(
            s._generator(g), t._generator(h)[np.ix_(order, order)], atol=1e-15, rtol=0
        )
    return len(order)


def pilot(path):
    p, q = np.array(path["contacts"])[:, :2].T
    plus, minus = np.array(network.read()["hand"])
    H = sqrt(12) * (plus - minus)
    G = np.array([np.subtract(r["plus"], r["minus"]) for r in network.colour_bank()])
    sq = (1 - H[p, q]) / 2
    steps = (G[p] - G[q]) / 4
    np.testing.assert_allclose(sq, (steps**2).sum(axis=1), atol=3e-13, rtol=0)
    return {
        "squared": sq.round(12).tolist(),
        "end_score": round(float(H[p[-1], q[-1]]), 12),
        "span": round(float(np.linalg.norm(steps.sum(axis=0))), 12),
    }


def arrivals():
    s, W = sr.sector()
    results = {}
    with ctx.workprec(160):
        V = sr.start(W, sr.COLOURS)
        gates = list(sr.updates(s))
        for n in range(9):
            for arm, col, launch in [
                ("free", 0, [2, 0, 0, 3, 1]),
                ("marked", 4, [2, 4, 5, 3, 1]),
                ("reverse", 5, [2, 5, 4, 3, 1]),
            ]:
                obs = results.setdefault(arm, {})
                pr = np.array([abs(x[col]) ** 2 for x in V], dtype=object)
                assert abs(pr.sum() - 1) < 1e-32
                for i, label in enumerate(launch):
                    if not label:
                        continue
                    for j in range(5):
                        key = LETTERS[i] + LETTERS[j]
                        if i == j or key in obs:
                            continue
                        p = pr[W[:, j] == label].sum()
                        if p.is_zero():
                            continue
                        assert p > 0 and p.rad() < 1e-32
                        z = round(float(p), 12)
                        assert abs(p - z) < 6e-13
                        obs[key] = [n, z]
            V = sr.step(V, gates[n % 3])
    assert [len(r) for r in results.values()] == [12, 20, 20]
    return results


def calibration(readings):
    free = readings["free"]
    # In pilot units. Combine offsets with signs, so a clock origin can enter either way.
    a, b = aligned.A, aligned.B
    points = np.array([(0, -2 * b), (a, -b), (0, 0), (a, b), (a + b, b)])
    d = np.linalg.norm(points[:, None] - points[None, :], axis=2)
    delta = d[3, :3] - d[4, :3]
    r = delta @ np.array([2, -3, 1])
    assert r < -0.59
    receiver = np.array([0.5, 0.5, 0.5, 0.75, 1])
    for z in [b, 1]:
        chain = np.array([0, 1, 2, 3, 3 + z])
        send = {0: 0, 3: 0, 4: 1.5 - z}
        receive = [-0.5, 0, 0, 0.75, 3 - z]
        for key, (n, _) in free.items():
            i, j = map(LETTERS.index, key)
            assert (
                abs(receiver[j] * n - send[i] - receive[j] - abs(chain[i] - chain[j]))
                < 1e-13
            )
    assert [free[t][0] for t in ("DA", "DB", "DC", "EA", "EB", "EC")] == [
        5,
        4,
        2,
        8,
        7,
        5,
    ]
    assert [free[t][0] for t in ("AB", "AC", "AE", "DB", "DC", "DE")] == [
        2,
        4,
        6,
        4,
        2,
        3,
    ]
    onset = [
        readings[k][i + j] for k in ("marked", "reverse") for i in "BC" for j in "AD"
    ]
    assert all(n == 2 and 0.249 < p < 0.251 for n, p in onset)
    return {
        "chords": delta.round(12).tolist(),
        "contrast": round(float(r), 12),
        "path_receiver_scales": receiver.tolist(),
        "tested_end_lengths": [b, 1.0],
    }


def receipt(mounted=False):
    src, _ = born.archive()
    other = control(mounted)
    first = arrivals()
    return {
        **{
            k: src[k]
            for k in (
                "release",
                "run",
                "manifest_sha256",
                "guide",
                "contacts",
                "first_at_0",
            )
        },
        "opening_sha256": digest(opening.FILE),
        "slice_sha256": digest(HERE / "slice.npz"),
        "control": other,
        "identical_words": compare(other),
        "primary_pilot": pilot(src),
        "control_pilot": pilot(other),
        "first_stop_and_probability": first,
        "timing": calibration(first),
        "probability_roundoff": 6e-13,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(receipt(parser.parse_args().mounted), indent=2))
