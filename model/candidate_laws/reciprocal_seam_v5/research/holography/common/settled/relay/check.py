"""Independent scalar reading of selected public histories and four World charts."""

import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from ...... import dynamics, sharp
from ......openwave.world import frames
from ....receivers import glue, stream
from .archive import HERE, inputs


def contacts(x):
    # Time labels here are ordering fields. Suppress all unused slots.
    t = x["offer"]
    d = []
    for i, rank in enumerate(t["rank"].tolist()):
        if rank:
            m = int(t["pair"][i])
            d.append((rank, int(x["peer"][i]), m & 3, m >> 2, int(x["field"][i])))
        else:
            assert x["field"][i] == -128
    d.sort()
    assert d and len({u[0] for u in d}) == len(d)
    assert d[0][2] == int(x["joined"]["reports"]) & 3
    return d


def charge(chain):
    # Backward through the earlier signed readings to a known stock.
    assert chain[-1][2] == 1
    q = 0
    for _, _, load, _, increment in reversed(chain[:-1]):
        q += increment
        if load != 1:
            assert load in (0, 2)
            return q + (0 if not load else -3)
    raise ValueError("Uncertified single")


def topology(key):
    if key == "fork":
        return [(0, 1), (0, 2), (1, 3)]
    return [(i, i + 1) for i in range(int(key) + 1)]


def verify(key, group):
    ids = group["index"].tolist()
    names = group["joined"]["k"].tolist()
    assert len(set(names)) == len(set(ids)) == len(ids)
    cn = [contacts(x) for x in group]
    edges = topology(key)
    answers = []
    for i, j in edges:
        (u,) = (s for s in cn[i] if s[1] == ids[j])
        (v,) = (s for s in cn[j] if s[1] == ids[i])
        assert v == (u[0], ids[i], u[3], u[2], -u[4])
        answers.append(u)
    for i in range(len(names)):
        stamps = [u[0] for edge, u in zip(edges, answers, strict=True) if i in edge]
        assert [z[0] for z in cn[i][-len(stamps) :]] == stamps
    bg = answers[0][3]
    assert bg in (0, 2)
    label = 4 if not bg else 5
    assert charge(cn[0][:-1] if key == "fork" else cn[0]) == dynamics.Q[label]
    initial = [label] + [3 * bg] * (len(names) - 1)
    if key != "fork":
        far = charge(cn[-1])
        assert far != dynamics.Q[label]
        initial[-1] = {0: 4, 1: 1, -3: 5}[far]
    term = group["offer"]["end"].tolist()
    if key == "fork":
        assert all(u[4] == 0 for u in answers)
        assert term.count(1) == 1 and term.count(bg) == 3
        finding = "ABCD"[term.index(1)]
        # A and B alone recover the position from their last inputs and stops.
        left, right = cn[0][-1][2], cn[1][-1][2]
        assert sorted((left, right)) == sorted((1, bg))
        predicted = (
            ("A" if term[0] == 1 else "C")
            if left == 1
            else ("B" if term[1] == 1 else "D")
        )
        assert predicted == finding
    else:
        assert all(u[4] == 0 for u in answers[:-1])
        left, right, f = answers[-1][2:]
        assert right == 1 and left in (1, bg)
        finding = "ready" if left == 1 else "move" if f else "stay"
        assert not f or (left == bg and f == far - dynamics.Q[label])
        # The terminal loads of the upstream senders predict the far input.
        assert (left == 1) == all(t == bg for t in term[:-2])
    # Open the addressed-draw control only after detection. Colour 1 represents +1.
    for (i, j), answer in zip(edges, answers, strict=True):
        a, b = initial[i], initial[j]
        assert answer[2:4] == (dynamics.LOADS[a], dynamics.LOADS[b])
        t = sharp.draw(a, b, 0, names[i], names[j], 2026120202, 0)
        assert answer[-1] == t.flux
        initial[i], initial[j] = t.left, t.right
    assert term == [dynamics.LOADS[t] for t in initial]
    return bg, finding


def geometry(rows):
    if not len(rows):
        return {}
    v = rows["joined"].flatten()
    r, b = v["c"].astype(np.int32), v["b"].astype(np.int32)
    z = stream.decode(v)
    observed = np.column_stack([r, *(r - d for d in z[:3]), b, b - z[3], b - z[4]])
    args = (
        r,
        b,
        [(1 + d) // 2 for d in z[:3]],
        glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    x = glue.chart(*args)
    wide = glue.wide(x, *args, 1674)
    second = glue.ORIGINS.copy()
    second[4:, 2] -= 1670
    charts = []
    for points, anchors in ((x.T, glue.ORIGINS), (wide.T, second)):
        assert np.array_equal(abs(points[:, None, :] - anchors).max(axis=2), observed)
        for axis in (1, 2):
            for j, anchor in enumerate(anchors):
                triple = frames.coordinates(points - anchor, axis)
                lifted = frames.recover(triple, observed[:, j], j < 4, axis)
                assert np.array_equal(lifted + anchor, points)
                if not j:
                    charts.append(triple.reshape(len(rows), rows.shape[1], 3))
    # Only translations change across receivers within each chart.
    separated = []
    for t in charts:
        separation = np.ones(len(t), dtype=bool)
        for i in range(rows.shape[1]):
            for j in range(i):
                separation &= (t[:, i] != t[:, j]).any(axis=1)
        separated.append(separation)
    return {
        "views": 28,
        "separate_each": [int(v.sum()) for v in separated],
        "separate_every": int(np.logical_and.reduce(separated).sum()),
        "coincident_pair_every": int((~np.logical_or.reduce(separated)).sum()),
        "first_origin_names": rows["joined"]["k"][0].tolist(),
        "first_versions": observed[: rows.shape[1]].tolist(),
        "first_observer0": [t[0].tolist() for t in charts],
    }


def census(key, arr):
    tally = Counter()
    seen = set()
    overlap = 0
    separated = set()
    strict = Counter()
    for group in arr:
        bg, flag = verify(key, group)
        ids = group["index"].tolist()
        tally[bg, flag] += 1
        overlap += bool(seen.intersection(ids))
        seen.update(ids)
        # Disjoint subfamily fixed by the final edges and local order before the draw.
        take = (
            (ids[0] < ids[2] and ids[1] < ids[3])
            if key == "fork"
            else ids[-2] < ids[-1]
        )
        if take:
            assert not separated.intersection(ids)
            separated.update(ids)
            strict[bg, flag] += 1

    def table(c):
        names = "ABCD" if key == "fork" else ("ready", "stay", "move")
        return {str(g): {name: c[g, name] for name in names} for g in (0, 2)}

    return {
        "panels": len(arr),
        "intersect_earlier": overlap,
        "distinct_homes": len(seen),
        "records_sha256": sha256(arr.tobytes()).hexdigest(),
        "categories": table(tally),
        "oriented": table(strict),
        "charts": geometry(arr),
    }


def full(path, save=False):
    data = np.load(path, allow_pickle=False)
    receipt = {"inputs": inputs(), "receivers": list(stream.PANEL)}
    small = {}
    for key in ("fork", "1", "2", "3"):
        a = data[key]
        receipt[key] = census(key, a)
        print(key, receipt[key]["categories"], flush=True)
        small[key] = a if key == "fork" else a[:64]
    if save:
        np.savez_compressed(HERE / "examples.npz", **small)
        (HERE / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    else:
        assert receipt == json.loads((HERE / "receipt.json").read_text())
        filed = np.load(HERE / "examples.npz", allow_pickle=False)
        for k, v in small.items():
            assert np.array_equal(v, filed[k])
    return receipt


if __name__ == "__main__":
    full(Path(sys.argv[1]), save=sys.argv[2:] == ["--save"])
