"""Integer local echo positions with a portable inverse on the v5 receipt slab."""

import json
from pathlib import Path

import numpy as np

from ..receivers import assess, glue, stream

HERE = Path(__file__).resolve().parent
UNIT = 22
DIRECTION = (11, 0, 10, 2)
ROBUST = (13, 0, 12, 4)
IDS = (
    1597151118,
    1597151119,
    1597151117,
    1597151114,
    1597151115,
    1597151113,
    1597151106,
)


def position(x, direction=DIRECTION):
    """Input is one absolute four-lift or four rows, output is three numerators."""
    a, b, c, d = x
    m, _, u, v = direction
    i = u * a + (m - u) * b - m * c
    k = v * a + (m - v) * b - m * d
    return np.array((i, 2 * m * b - i - k, k))


def exact_div(n, d):
    if np.any(n % d):
        raise ValueError("off the registration lattice")
    return n // d


def recover(q, direction=DIRECTION):
    """Works on absolute positions. For a relative record first add its projected anchor."""
    i, j, k = q
    m, f, u, v = direction
    if f or u - v != 8 or m % 2 == 0:
        raise ValueError("inverse requires a primitive direction of width eight")
    b = exact_div(i + j + k, 2 * m)
    gap = (pow(-m, -1, 8) * (i - k) + 5) % 8 - 5
    a = b + exact_div(i - k + m * gap, 8)
    c = exact_div(u * a + (m - u) * b - i, m)
    d = c - gap
    return np.array((a, b, c, d))


def decode(v):
    r = v["c"].astype(np.int32)
    b = v["b"].astype(np.int32)
    z = stream.decode(v)
    s = glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3)
    assert np.array_equal(s, 1 + z[3] + (1 + z[4]) // 2)
    lead = [(1 + j) // 2 for j in z[:3]]
    x = glue.chart(r, b, lead, s)
    counts = (r, r - z[0], r - z[1], r - z[2], b, b - z[3], b - z[4])
    return x, counts, s


def scan(folder, direction=DIRECTION):
    data = folder / "v5-matched.bin"
    assert __debug__ and stream.digest(data) == assess.HASH
    table = np.memmap(data, dtype=stream.ROW, mode="r")
    hist = np.zeros(8, dtype=np.int64)
    lo = np.full(3, 10**9)
    hi = -lo
    extra = []
    for start in range(0, len(table), 1 << 20):
        v = table[start : start + (1 << 20)]
        x, counts, s = decode(v)
        gap = x[2] - x[3]
        assert np.all((-5 <= gap) & (gap <= 2))
        hist += np.bincount(gap + 5, minlength=8)
        out = position(x, direction)
        back = recover(out, direction)
        assert np.array_equal(x, back)
        lo = np.minimum(lo, np.min(out, axis=1))
        hi = np.maximum(hi, np.max(out, axis=1))
        for j, u in enumerate(counts):
            assert np.array_equal(
                np.max(np.abs(back - glue.ORIGINS[j, :, None]), axis=0), u
            )
        for p in np.flatnonzero(s != 2):
            extra.append([int(s[p]), assess.record(v[p]), x[:, p].tolist()])
    sites = []
    for k in IDS:
        p = table["k"].searchsorted(k)
        assert table[p]["k"] == k
        x, _, _ = decode(table[p : p + 1])
        sites.append(
            [
                assess.record(table[p]),
                x[:, 0].tolist(),
                position(x[:, 0], direction).tolist(),
            ]
        )
    assert len(table) == hist.sum() == 152773440 and len(extra) == 6
    return {
        "manifest": stream.PIN,
        "joined": assess.HASH,
        "unit": 2 * direction[0],
        "direction": list(direction),
        "receivers": list(stream.PANEL),
        "origins": len(table),
        "ranges_verified": 7 * len(table),
        "gap_counts": {str(i - 5): int(n) for i, n in enumerate(hist)},
        "projected_min": lo.tolist(),
        "projected_max": hi.tolist(),
        "exceptional_far_patterns": extra,
        "local": sites,
    }


if __name__ == "__main__":
    import sys

    direction = ROBUST if sys.argv[2:] == ["--robust"] else DIRECTION
    assert not sys.argv[2:] or direction == ROBUST
    result = scan(Path(sys.argv[1]), direction)
    print(
        {
            k: v
            for k, v in result.items()
            if k not in {"exceptional_far_patterns", "local"}
        }
    )
    (HERE / ("robust.json" if direction == ROBUST else "archive.json")).write_text(
        json.dumps(result, indent=2) + "\n"
    )
