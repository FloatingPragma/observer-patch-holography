"""Exact raw flux response of a tagged displacement on the nested-cap chart."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_26 import cap_mix as c

SEND = 48
LISTEN = (126, 128)
CONTACT = 123
OUT = Path(__file__).with_suffix(".json")


def pulse(g, w):
    """Exact five-stop raw response, including all paths and idle counts."""
    areas = np.rint(6 * g["area"]).astype(int)
    assert np.max(abs(areas / 6 - g["area"])) < 1e-12
    links = []
    for k, s in enumerate(g["curl"]):
        ends = np.flatnonzero(s)
        if len(ends):
            i, j = ends
            assert s[i] * s[j] == -1
            links.append((i, j, w if k == CONTACT else 1))
    q, p = defaultdict(F, {SEND: F(1)}), defaultdict(F)
    rows = []
    for _ in range(5):
        for i, j, weight in links:
            if i not in q and j not in q:
                continue
            change = weight * (q.get(j, 0) - q.get(i, 0)) * F(1, 3)
            p[i] += change
            p[j] -= change
        for i, v in p.items():
            q[i] += 2 * v / int(areas[i])
        a, b = [p.get(i, F(0)) for i in LISTEN]
        rows.append([a, b, b - F(120, 119) * a])
    return rows


def contrast(g, z):
    """Independent launch on a gradient blank and on the sharp write."""
    root = np.sqrt(g["area"])
    sharp = (g["axes"] @ (z[: len(root) - 1] / np.sqrt(g["omega"]))) / root
    shape = np.eye(len(root))[SEND]
    q = np.column_stack([a * sharp + s * shape / 10 for a in [0, 1] for s in [-1, 1]])
    p = np.zeros_like(q)
    j = g["curl"]
    rows = []
    for _ in range(5):
        p -= j.T @ (j @ q) / 3
        q += p / g["area"][:, None] / 3
        rows.append(p[list(LISTEN)].copy())
    rows = np.array(rows)
    return (rows[:, :, 1::2] - rows[:, :, ::2]) * 5, (rows[:, :, 2] + rows[:, :, 3]) / 2


def read():
    ref = json.loads(c.OUT.read_bytes())
    src, g, rad, z, _ = c.chart_data()
    assert src == ref["source"] and src["seam"] == CONTACT
    ids = [SEND, *LISTEN]
    assert min(rad[ids]) > 0.35004
    for i, owner in zip(ids, [105, 346, 346], strict=True):
        assert owner in g["seams"][g["curl"][:, i] != 0]
    checks, background = contrast(g, z)
    trials = {}
    for w in [0, F(1, 2), 1]:
        rows = pulse(g, w)
        assert all(row == [0, 0, 0] for row in rows[:3])
        a, b, t = rows[3]
        assert (
            a == F(17, 8748) and b / a == F(120 + 28 * w, 119) and t == w * F(1, 2187)
        )
        if w == 1:
            assert (
                np.max(abs(checks - np.array(rows, dtype=float)[:, :2, None])) < 1e-12
            )
        trials[str(w)] = [[str(x) for x in row] for row in rows]
    return dict(
        source=src,
        cap_sha256=sha256(c.OUT.read_bytes()).hexdigest(),
        aperture_angles=np.round(rad[ids], 10).tolist(),
        send=SEND,
        columns=[*LISTEN, "128 minus 120/119 of 126"],
        counts=[1, 2, 3, 4, 5],
        spring_weight=trials,
        sharp_no_pilot=np.round(background, 12).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
