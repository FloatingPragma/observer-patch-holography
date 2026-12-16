"""Three weighted, shared differences and the count on one observer's own journal."""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .contact_files import receipt
from .stream import HERE, PANEL, PIN, ROW, decode, digest, inputs

PLAN = "87256a7e62dbcb3e081929b03c879159d1850fe4f795de45c0478c17457b5af4"


def versions(v):
    c, b = v["c"].astype(np.int32), v["b"].astype(np.int32)
    z = decode(v)
    return np.stack((c, c - z[0], c - z[1], c - z[2], b, b - z[3], b - z[4]))


def position(t, gain=14):
    return gain * t[1:4] - (4 * t[4] + t[5] + 2 * t[6])


def residue(x):
    e = (3 - x[0]) % 7 - 3
    assert np.all((abs(e) == 1) | (abs(e) == 3))
    w = np.sign(e)
    u = e - 2 * w
    h = (x + e) // 7
    assert np.array_equal(7 * h - e, x)
    return h, u, w


def remote(j, own, h, u, w):
    if j == 0:
        return 2 * np.where(own == 0, 1, own - 1) - h.min(axis=0)
    if j < 4:
        return 2 * own - h[j - 1]
    if j == 4:
        return own
    if j == 5:
        return own - u
    if j == 6:
        return own - w
    raise ValueError("unknown receiver")


def centre(a):
    return np.where((a == 1).all(axis=0), 0, a.min(axis=0) + 1)


def recover(j, own, relative, origins):
    x = relative + origins[:, j, None]
    h, u, w = residue(x)
    b = remote(j, own, h, u, w)
    assert ((h + b) % 2 == 0).all()
    a = (h + b) // 2
    return np.vstack([centre(a), a, b, b + u, b + w])


def profiles(data):
    _, d, _ = inputs()
    origins = position(d)
    table = np.empty((len(data), 7), dtype=np.int16)
    bins = np.zeros(9, np.int64)
    edge = np.zeros(7, np.int64)
    small = np.full((3, 2), 2**28, dtype=np.int64)
    small[:, 1] = -(2**28)
    for start in range(0, len(data), 1 << 20):
        v = data[start : start + (1 << 20)]
        t = versions(v)
        assert np.max(t) < 30000 and np.min(t) >= 0
        table[start : start + len(t[0])] = t.T
        x = position(t)
        h, u, w = residue(x)
        assert np.array_equal(centre(t[1:4]), t[0])
        assert np.array_equal(t[5], t[4] + u) and np.array_equal(t[6], t[4] + w)
        assert np.array_equal(h + t[4], 2 * t[1:4])
        for j in range(7):
            assert np.array_equal(remote(j, t[j], h, u, w), t[4])
            rad = np.abs(x - origins[:, j, None]).max(axis=0)
            assert (rad <= 21 * t[j]).all()
            edge[j] += np.count_nonzero(rad == 21 * t[j])
            if start == 0:
                assert np.array_equal(
                    recover(j, t[j], x - origins[:, j, None], origins), t
                )
        line = x[1:] - x[0]
        assert np.all((line % 28 == 0) & (abs(line) <= 28))
        bins += np.bincount(4 + line[0] // 28 + 3 * (line[1] // 28), minlength=9)
        small[:, 0] = np.minimum(small[:, 0], x.min(axis=1))
        small[:, 1] = np.maximum(small[:, 1], x.max(axis=1))
    return table, {
        "anchors": origins.T.tolist(),
        "lines": bins.tolist(),
        "saturated": edge.tolist(),
        "min_max": small.tolist(),
    }


def experiment(p, root):
    assert digest(HERE / "FORECAST.md") == PLAN
    n, expected = receipt()
    meta = json.loads((root / "layout.json").read_text())
    assert meta["manifest"] == PIN and meta["source"] == HASH and digest(p) == HASH
    assert meta["raw"] == expected and digest(root / "index.i32") == meta["index"]
    for name in ("neighbors.u32", "electric.i8"):
        assert digest(root / name) == expected[name]
    index = np.memmap(root / "index.i32", dtype="<i4", mode="r")
    pairs = np.memmap(root / "neighbors.u32", dtype="<u4", mode="r").reshape(n, 3)
    tape = np.memmap(root / "electric.i8", dtype="i1", mode="r").reshape(n, 8)
    data = np.memmap(p, dtype=ROW, mode="r")
    assert len(index) == n and np.array_equal(
        index[index >= 0], np.arange(len(data), dtype=np.int32)
    )
    print("reading shared profiles", flush=True)
    table, counts = profiles(data)
    print(counts, flush=True)
    seen = 0
    bins = np.zeros((3, 23), dtype=np.int64)
    equal = np.zeros((3, 23), dtype=np.int64)
    examples = {}
    for start in range(0, n, 1 << 19):
        stop = min(start + (1 << 19), n)
        neighbors = pairs[start:stop]
        owner = np.arange(start, stop, dtype=np.int32)
        src, port = np.nonzero(
            (neighbors > owner[:, None])
            & (neighbors < n)
            & (index[start:stop, None] >= 0)
        )
        j = neighbors[src, port]
        keep = index[j] >= 0
        i = src[keep] + start
        j = j[keep]
        if not len(i):
            continue
        flux = tape[i, port[keep]]
        ai = index[i]
        aj = index[j]
        d = (table[ai] - table[aj]).astype(np.int32).T
        live = flux != -128
        assert np.all(abs(d[:4, live]) == 1) and np.all(abs(d[4:, live]) <= 1)
        dist = abs(position(d)).max(axis=0)
        control = abs(position(d, 7)).max(axis=0)
        assert np.all((~live) | ((7 <= dist) & (dist <= 21)))
        mode = np.where(live, 1 + (flux != 0).astype(np.int32), 0)
        for target, a in ((bins, dist), (equal, control)):
            target += np.bincount(23 * mode + np.minimum(a, 22), minlength=69).reshape(
                3, 23
            )
        for key, flag in (
            ("moving_collision", live & (flux != 0) & (control == 0)),
            ("declined_within", (~live) & (7 <= dist) & (dist <= 21)),
            ("declined_outside", (~live) & (dist > 21)),
        ):
            if key not in examples and np.any(flag):
                slot = flag.argmax()
                examples[key] = [
                    record(data[ai[slot]]),
                    record(data[aj[slot]]),
                    int(flux[slot]),
                    int(dist[slot]),
                    int(control[slot]),
                ]
        if (seen + len(i)) // 50000000 > seen // 50000000:
            print("contacts", seen + len(i), flush=True)
        seen += len(i)
    assert seen == int(bins.sum()) == int(equal.sum())
    return {
        "manifest_sha256": PIN,
        "forecast_sha256": PLAN,
        "inputs": meta,
        "panel": list(PANEL),
        "origins": len(data),
        "pairs": seen,
        "profiles": counts,
        "distance": bins.tolist(),
        "equal_gain": equal.tolist(),
        "examples": examples,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "lines.json")
    a = parser.parse_args()
    out = experiment(a.scratch, a.folder)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    for key in ("distance", "equal_gain"):
        print(key, [{i: n for i, n in enumerate(row) if n} for row in out[key]])
