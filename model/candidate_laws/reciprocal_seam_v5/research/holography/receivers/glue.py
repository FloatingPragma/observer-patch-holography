"""Read count plus three contrasts with a common spatial comparison across receivers."""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .four import ANCHOR, D, lift
from .stream import HERE, PANEL, PIN, ROW, decode, digest

ORIGINS = ANCHOR.copy()
for j, h in enumerate((0, -1, 1), start=4):
    ORIGINS[j, 1] = D - 3 + h
    ORIGINS[j, 3] = D - 4 - h


def signs(b_port, plus_port):
    # B and B+ report only which local slot supplied the first record.
    return np.where(
        b_port == 3, 0, np.where(b_port == 1, 1, np.where(plus_port == 1, 3, 2))
    )


def chart(r, b, lead, s):
    x = lift(r, b, lead, s)
    trip = (lead[0] + lead[1] + lead[2]) == 3
    x[1, trip & (s == 2)] -= 1
    x[3, s == 1] = D - 4 - b[s == 1]
    x[:, (s == 1) & (b == 1)] = ORIGINS[6, :, None]
    x[:, (s == 2) & (b == 1)] = ORIGINS[5, :, None]
    x[:, b == 0] = ORIGINS[4, :, None]
    return x


def wide(x, r, b, lead, s, width):
    """A second embedding. Keep a saturated coordinate when the middle slot trails."""
    y = x.copy()
    y[2] = np.where(lead[1] == 1, np.minimum(r - 2, D - width), x[2])
    y[2, s == 3] = D - width - b[s == 3]
    y[2, b == 1] = D - width - 1
    y[2, b == 0] = D - width
    return y


def contrasts(x):
    return x[1:] - x[0]


def invert(u, r, forward):
    extrema = np.maximum if forward else np.minimum
    base = (r if forward else -r) - extrema(0, extrema.reduce(u, axis=0))
    return np.vstack((base, base + u))


def replay(p):
    assert digest(p) == HASH
    data = np.memmap(p, dtype=ROW, mode="r")
    h = np.zeros((4, 4, 4), np.int64)
    fail = [0] * 7
    held = np.zeros(4, dtype=np.int64)
    edge = np.zeros(7, dtype=np.int64)
    alternative = 0
    illustrative = []
    width = 1674
    others = ORIGINS.copy()
    others[4:, 2] -= width - 4
    for start in range(0, len(data), 1 << 20):
        v = data[start : start + (1 << 20)]
        r = v["c"].astype(np.int32)
        b = v["b"].astype(np.int32)
        z = decode(v)
        lead = [(1 + i) // 2 for i in z[:3]]
        p4 = (v["reports"] >> 10) & 3
        p6 = (v["reports"] >> 14) & 3
        s = signs(p4, p6)
        truth = 1 + z[3] + (1 + z[4]) // 2
        h += np.bincount((4 * p4 + p6) * 4 + truth, minlength=64).reshape(4, 4, 4)
        if not np.array_equal(s, truth):
            idx = (s != truth).argmax()
            raise ValueError(("ports", record(v[idx]), s[idx], truth[idx]))
        held += np.bincount(s, minlength=4)
        x = chart(r, b, lead, s)
        second = wide(x, r, b, lead, s, width)
        for j, t in enumerate((r, r - z[0], r - z[1], r - z[2], b, b - z[3], b - z[4])):
            y = x - ORIGINS[j, :, None]
            lo = y.min(axis=0)
            hi = y.max(axis=0)
            failure = (hi > t) | (lo < -t) | ((hi != t) if j < 4 else (lo != -t))
            if failure.any():
                idx = failure.argmax()
                raise ValueError(
                    ("cone", j, record(v[idx]), x[:, idx], y[:, idx], t[idx])
                )
            # Test for a shared maximizing (or minimizing) signed coordinate.
            # It remains tight for the full segment between these two charts.
            delta = second[2] - others[j, 2]
            hit = y[2] == t if j < 4 else y[2] == -t
            weak = (delta != t) if j < 4 else (delta != -t)
            missed = hit & weak
            if missed.any():
                axis = np.maximum if j < 4 else np.minimum
                common = axis(y[0], axis(y[1], y[3]))
                missed &= common != (t if j < 4 else -t)
            suspect = (abs(delta) > t) | missed
            if suspect.any():
                idx = suspect.argmax()
                raise ValueError(
                    (
                        "width",
                        j,
                        record(v[idx]),
                        x[:, idx],
                        second[:, idx],
                        t[idx],
                        delta[idx],
                    )
                )
            # Spread divided by two is the distance in the quotient norm.
            edge[j] += np.count_nonzero(hi - lo == 2 * t)
            fail[j] += int(np.count_nonzero((lo != -t) if j < 4 else (hi != t)))
            if start == 0:
                assert np.array_equal(invert(contrasts(y), t, j < 4), y)
        movable = (
            (s == 2) & (lead[0] + lead[1] + lead[2] == 3) & (b >= 6) & (r >= D + 4)
        )
        alternative += int(movable.sum())
        if movable.any() and not illustrative:
            i = movable.argmax()
            illustrative = [record(v[i]), x[:, i].tolist()]
    return {
        "manifest_sha256": PIN,
        "joined_sha256": HASH,
        "panel": list(PANEL),
        "anchors": ORIGINS.tolist(),
        "relative_contrasts": contrasts(ORIGINS.T).T.tolist(),
        "other_anchors": others.tolist(),
        "common_extrema": 7 * len(data),
        "origins": len(data),
        "common_changes_of_origin": len(data) * 7,
        "patterns": held.tolist(),
        "ports_and_pattern": h.tolist(),
        "reversed_errors": fail,
        "saturated_including_home": edge.tolist(),
        "shift_possible": alternative,
        "example": illustrative,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "glue.json")
    a = parser.parse_args()
    out = replay(a.scratch)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    print(
        json.dumps(
            {k: v for k, v in out.items() if k not in ("anchors", "ports_and_pattern")}
        )
    )
