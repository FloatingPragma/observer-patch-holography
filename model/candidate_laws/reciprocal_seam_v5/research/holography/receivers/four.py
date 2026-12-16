"""Four comparison coordinates for every distance from a shared origin to the panel."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .stream import HERE, PANEL, PIN, ROW, decode, digest, inputs

D = 3728


def far(h):
    return [D + h, D - 2 + h, D - 4 - abs(h), D - 4 + h]


ANCHOR = np.array(
    [[0] * 4, [1, -1, 1, 1], [1, 1, -1, 1], [1, 1, 1, -1], far(0), far(-1), far(1)],
    dtype=np.int32,
)


def lift(r, b, lead, s, shift=0):
    """Input order C, B, three lead flags, far pattern. No lookup by origin."""
    a0, a1, a2 = lead
    triple = (a0 + a1 + a2) == 3
    x = np.empty((4, len(r)), dtype=np.int32)
    x[0] = np.where(triple, r, D - b)
    for j, p in enumerate((a0, a1, a2)):
        x[j + 1] = r - 2 * p
    x[1, triple] = D - 2 - b[triple]
    m = np.minimum(r[triple] - 2, D - 4)
    x[2, triple] = m
    x[3, triple] = m
    if shift:
        moving = triple & (b >= 6) & (r >= D + 4)
        x[3, moving] -= shift
    other = s == 3
    x[1, other] = r[other] - 2
    x[2, other] = D - 4 - b[other]
    x[3, other] = D - 4
    back = s == 1
    x[1, back] = D - 2
    x[2, back] = D - 4
    x[3, back] = D - 4 + b[back]
    x[:, (s == 1) & (b == 1)] = ANCHOR[6, :, None]
    x[:, (s == 2) & (b == 1)] = ANCHOR[5, :, None]
    x[:, b == 0] = ANCHOR[4, :, None]
    return x


def diff(x, point):
    return np.maximum.reduce([np.abs(x[j] - point[j]) for j in range(4)])


def replay(p):
    assert digest(p) == HASH
    _, d, _ = inputs()
    assert np.array_equal(
        np.max(abs(ANCHOR[None, :, :] - ANCHOR[:, None, :]), axis=2), d
    )
    data = np.memmap(p, dtype=ROW, mode="r")
    anchors_seen = []
    near_far = []
    cases = Counter()
    examples = {}
    bounds = {1: None, 6: None}
    n = 0
    changed = 0
    for start in range(0, len(data), 1 << 20):
        v = data[start : start + (1 << 20)]
        c, b = v["c"].astype(np.int32), v["b"].astype(np.int32)
        z = decode(v)
        lead = [(1 + i) // 2 for i in z[:3]]
        mask = lead[0] + 2 * lead[1] + 4 * lead[2]
        s = 1 + z[3] + (1 + z[4]) // 2
        for m in (1, 6):
            if bounds[m] is None:
                idx = (mask == m) & (c - b > 1500)
                if idx.any():
                    bounds[m] = record(v[idx.argmax()])
        near_far.extend(record(a) for a in v[b <= 5])
        x = lift(c, b, lead, s)
        readings = [c, c - z[0], c - z[1], c - z[2], b, b - z[3], b - z[4]]
        movable = (mask == 7) & (b >= 6) & (c >= D + 4)
        assert np.all(s[movable] == 2)
        changed += int(movable.sum())
        for j, t in enumerate(readings):
            y = diff(x, ANCHOR[j])
            if not np.array_equal(t, y):
                idx = (t != y).argmax()
                raise ValueError((j, record(v[idx]), x[:, idx], y[idx]))
            perturb = abs(x[3] - 1 - ANCHOR[j, 3])
            assert np.all((~movable) | (perturb <= t))
            essential = movable & (abs(x[3] - ANCHOR[j, 3]) == t)
            if essential.any():
                assert np.all(
                    diff(x[:, essential] - np.array([[0], [0], [0], [1]]), ANCHOR[j])
                    == t[essential]
                )
            if (t == 0).any():
                found = np.flatnonzero(t == 0)
                assert len(found) == 1 and v["k"][found[0]] == PANEL[j]
                anchors_seen.append(j)
        for val in range(4):
            cases[val] += int((s == val).sum())
        if movable.any() and "movable" not in examples:
            j = movable.argmax()
            examples["movable"] = [record(v[j]), x[:, j].tolist()]
        n += len(v)
    assert sorted(anchors_seen) == list(range(7))
    assert n == len(data) == sum(cases.values()) and all(bounds.values())
    return {
        "manifest_sha256": PIN,
        "joined_sha256": HASH,
        "receivers": list(PANEL),
        "anchors": ANCHOR.tolist(),
        "rows": n,
        "verified_returns": 7 * n,
        "fourth_coordinate_variable": changed,
        "witness": bounds,
        "patterns": dict(cases),
        "examples": examples,
        "near_b": near_far,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "four.json")
    a = parser.parse_args()
    out = replay(a.scratch)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("anchors", "near_b")}))
