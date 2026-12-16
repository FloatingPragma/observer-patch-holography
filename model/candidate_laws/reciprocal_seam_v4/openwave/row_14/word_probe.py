"""Detect the occupied-median profile with a lower from the same release."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ...dynamics import Sector

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.with_name("median_bit.json")
UNIT = 10**9


def reader(holders, neutral):
    x, y, z = holders[-3:]
    return Sector([(x, y), (y, z)], {x: 5, y: neutral[0], z: neutral[1]}, [0, 0])


def rates(holders, n):
    s = reader(holders, (4, 0))
    x = s.owners.index(holders[-3])
    home = [i for i, w in enumerate(s.words) if w[x] == 5]
    v = s.launch()
    w = np.eye(len(v))[home[1]]

    def hit(u):
        return float(sum(abs(s.evolve(n, u)[home]) ** 2))

    return {
        "even": hit((v + w) / np.sqrt(2)),
        "odd": hit((v - w) / np.sqrt(2)),
        "different": hit(v),
    }


def route(q):
    """Return the source positions for seats 7,8,9. The companion is -1."""
    left = [i for i in range(5) if not q[i]]
    right = [i for i in range(5, 10) if not q[i]]
    if not left or not right:
        return None
    pair = [left[0], -1] if len(left) + len(right) == 2 else max(left, right, key=len)
    return [q.index(-3), *pair]


def report():
    data = json.loads(SOURCE.read_text())
    g = data["wiring"]
    assert g["priorities"][-2:] == [5, 43]
    windows = {n: rates(g["holders"], n) for n in (1, 2, 3, 7)}
    same, diff = windows[7]["even"], windows[7]["different"]
    scores = {}
    for name, gain in [("N", diff - same), ("P", same - diff)]:
        r = data[name]["11"]
        scores[name] = [
            round(UNIT * gain * (s[0] - u[0]) / data["unit"])
            for s, u in zip(r["shells"], r["charge_only_uniform"], strict=True)
        ]
    return {
        "manifest": g["manifest"],
        "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "reader": g["holders"][-3:],
        "unit": UNIT,
        "return_rates": {
            str(n): {k: round(UNIT * v) for k, v in row.items()}
            for n, row in windows.items()
        },
        "launches": data["arms"],
        "write_11_scores": scores,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
