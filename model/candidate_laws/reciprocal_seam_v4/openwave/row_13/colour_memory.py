"""Private two-line recovery from four surviving colours on the E26 opening."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from . import packed_colour as flight

OUT = Path(__file__).with_suffix(".json")
PAIRS = list(combinations(range(6), 2))


def signs(g):
    """All transpositions in positive rank order, independent of holders."""
    for i in range(5):
        swap = g.signs[i]
        for j in range(i + 1, 6):
            if j > i + 1:
                s = g.signs[j - 1]
                swap = s @ swap @ s
            yield swap


def minimum(probes):
    a, b, x, y = probes
    m = (a + b) / 2
    return m - np.linalg.norm([m - a, m - x, m - y])


def success(row):
    """Adversary sees the layout but no other answer before choosing the loss."""
    return min(minimum(r) + minimum(np.subtract(row["layout"], r)) for r in row["odd"])


def lower(rows):
    nominal = sum(map(success, rows)) / flight.SCALE
    margin = np.sqrt(max(0, nominal - 8 * len(rows) * 1e-11)) - np.sqrt(2) * 1e-5
    return max(0, margin) ** 2


def three_margin(v, trans):
    """Smallest third singular value of the octet orbit over all layouts and triples."""
    swaps = dict(zip(PAIRS, trans, strict=True))
    values = []
    for i, j, k in combinations(range(6), 3):
        x, y, z = swaps[i, j], swaps[j, k], swaps[i, k]
        octet = np.eye(5) + (x + y + z) / 3
        b = octet @ v
        orbit = np.concatenate(
            [b, x @ b, y @ b, z @ b, (x @ y) @ b, (y @ x) @ b], axis=2
        )
        values.append(np.linalg.svd(orbit, compute_uv=False)[:, 2].min())
    return min(values) / np.sqrt(6)


def report():
    p = flight
    hosts, slots = p.old.first.d.launch.n.chart()
    ops, support, _ = p.cone(slots)
    out = dict(
        manifest=json.loads(p.old.OUT.read_bytes())["manifest"],
        scale=p.SCALE,
        homes=[hosts[i] for i in p.old.END],
        lost=["%d%d" % (i + 1, j + 1) for i, j in PAIRS],
    )
    for side in "NP":
        words, v, _, _ = p.propagate(side, ops, support)
        g, _ = p.t.f.panel(side)
        trans = list(signs(g))
        n = side == "N"
        tag = p.t.groups(words, 4 if n else 5)[1 if n else 2]
        mask = tag & (words[:, 443 - p.LEFT] == 1) & (words[:, 455 - p.LEFT] == 1)
        rows = []
        for w, b in zip(words[mask], v[mask], strict=True):
            h = b.conj().T @ b
            rows.append(
                dict(
                    word="".join(map(str, w[w != 0])),
                    cost=int(p.old.price(w)),
                    layout=p.probes(h),
                    odd=[p.probes((h - b.conj().T @ s @ b) / 2) for s in trans],
                )
            )
        least = [r for r in rows if r["cost"] == (16 if n else 7)]
        out[side] = dict(
            rows=rows,
            worst_third=round(float(three_margin(v[mask], trans)), 11),
            per_billion=[
                int(round(sum(map(success, subset)) / p.SCALE * 1e12)) / 1000
                for subset in (rows, least)
            ],
        )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report()) + "\n")
