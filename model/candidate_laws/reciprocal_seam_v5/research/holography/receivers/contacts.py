"""Audit the finite delay charts against the complete independent contact table on the overlap."""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .contact_files import receipt
from .glue import chart, signs, wide
from .stream import HERE, PIN, ROW, decode, digest


def positions(data):
    # Seven absolute versions, four coordinates, the alternate third coordinate and a mask.
    table = np.empty((len(data), 13), dtype=np.int16)
    for start in range(0, len(data), 1 << 20):
        v = data[start : start + (1 << 20)]
        r, b = v["c"].astype(np.int32), v["b"].astype(np.int32)
        z = decode(v)
        lead = [(1 + i) // 2 for i in z[:3]]
        s = signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3)
        x = chart(r, b, lead, s)
        alt = wide(x, r, b, lead, s, 1674)
        mask = lead[0] + 2 * lead[1] + 4 * lead[2]
        t = np.vstack(
            [r, r - z[0], r - z[1], r - z[2], b, b - z[3], b - z[4], x, alt[2], mask]
        )
        assert t.max() <= 15000 and t.min() >= -15000
        table[start : start + len(v)] = t.T
    return table


def check(p, root):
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
    print("building comparison table", flush=True)
    table = positions(data)
    state = np.zeros((3, 3, 3, 3, 3, 4), np.int64)
    extremes = np.zeros((3, 3), np.int64)
    witnesses = {}
    seen = 0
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
        a = table[ai]
        b = table[aj]
        d = (a - b).astype(np.int32).T
        obs = np.max(abs(d[:7]), axis=0)
        assert np.all((flux == -128) | (obs == 1))
        direct = np.maximum.reduce([abs(z) for z in d[7:11]])
        lo = np.minimum.reduce([z for z in d[7:11]])
        hi = np.maximum.reduce([z for z in d[7:11]])
        width = hi - lo
        other = np.maximum.reduce([abs(d[k]) for k in (7, 8, 10, 11)])
        group = np.where(flux == -128, 0, np.where(flux == 0, 1, 2))
        border = (a[:, 12] == 7).astype(np.int32) + 2 * (b[:, 12] == 7)
        # 0, 1, >1 for each test. In the quotient use 0, (0,1], >1.
        code = group
        for f in (obs, direct, other):
            code = code * 3 + np.minimum(f, 2)
        code = (code * 3 + (width > 0) + (width > 2)) * 4 + border
        state += np.bincount(code, minlength=state.size).reshape(state.shape)
        for mode in range(3):
            mask = group == mode
            if not mask.any():
                continue
            for k, f in enumerate((obs, direct, other)):
                maximum = int(f[mask].max())
                extremes[mode, k] = max(maximum, extremes[mode, k])
        for name, ok in (
            ("miss", direct > 1),
            ("false_positive", direct == 1),
            ("collapsed", width == 0),
            ("alternative_changes", (direct == 1) != (other == 1)),
        ):
            for mode in range(3):
                key = f"{name}_{mode}"
                if key not in witnesses and np.any(ok & (group == mode)):
                    slot = np.argmax(ok & (group == mode))
                    witnesses[key] = [
                        record(data[ai[slot]]),
                        record(data[aj[slot]]),
                        int(flux[slot]),
                        int(obs[slot]),
                        int(direct[slot]),
                        int(other[slot]),
                        int(width[slot]),
                    ]
        if (seen + len(i)) // 30000000 > seen // 30000000:
            print("contacts", seen + len(i), flush=True)
        seen += len(i)
    assert seen == int(state.sum())
    return {
        "manifest_sha256": PIN,
        "inputs": meta,
        "shared": len(data),
        "pairs": seen,
        "marginals": {
            name: state.sum(axis=tuple(j for j in range(1, 6) if j != k)).tolist()
            for k, name in enumerate(
                ("group", "record", "four", "other", "quotient", "transitions")
            )
        },
        "maxima": extremes.tolist(),
        "witness": witnesses,
        "cross": [
            [*map(int, row), int(state[tuple(row)])] for row in np.argwhere(state)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "contacts.json")
    a = parser.parse_args()
    out = check(a.scratch, a.folder)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    print(
        json.dumps(
            {k: v for k, v in out.items() if k not in ("witness", "inputs", "cross")}
        )
    )
