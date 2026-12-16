"""Two total action predictions from signed electric readings on the Q closures."""

import json
from fractions import Fraction as F
from math import comb
from pathlib import Path

from . import q_release as q

OUT = Path(__file__).with_suffix(".json")
PRICE = F(1, 108)


def grams():
    """Replay four stops. Each matrix entry is a sum over signed seam pairs."""
    p, h, panel, ids = q.apparatus()
    g = p.chart
    answer = {}
    first = {}
    for name, word in zip(q.NAMES, ids, strict=True):
        e = q.sharp(h, panel, word, False)
        state = (e, [F()] * len(g.area))
        rows = [e]
        for _ in range(4):
            # Both faces of every live electric reading are present.
            assert all(d in g.index for d, v in state[0].items() if v)
            state = q.fb.step(g, state)
            rows.append(state[0])
        first[name] = [rows[1][d] for d in panel.edges[1:]]
        # Both orientations are kept, so count each edge once.
        answer[name] = [
            [sum(v * y.get(d, 0) for d, v in x.items()) / 2 for y in rows] for x in rows
        ]
    return p.faces["runs"]["level202-r3000"], answer, first


def moments(gram):
    """Invert the observed electric recurrence, no chart or frequency input."""
    n = len(gram)
    rows = [[1] + [0] * (n - 1)]
    for _ in range(n - 1):
        b = [0] * n
        for i, a in enumerate(rows[-1][:-1]):
            if i:
                b[i - 1] -= a
            b[i] += (2 if i else 1) * a
            b[i + 1] -= a
        rows.append(b)
    return [
        sum(
            a * b * gram[i][j]
            for i, a in enumerate(rows[k // 2])
            for j, b in enumerate(rows[(k + 1) // 2])
        )
        for k in range(2 * n - 1)
    ]


def enclose(mu):
    """Integral series through the last moment, with its tail bounded by half that term."""
    assert all(x >= 0 for x in mu)
    terms = [x / ((2 * j + 1) * comb(2 * j, j)) for j, x in enumerate(mu)]
    lo = sum(terms)
    return lo, lo + terms[-1] / 2


def slope_bounds(arms):
    return tuple(
        (arms["AC"][i] + arms["BD"][i] - arms["AD"][1 - i] - arms["BC"][1 - i]) / 2
        for i in (0, 1)
    )


def short(first):
    """Just the first AB and CD readings on the four closures."""
    u = (first["BD"][0] - first["AC"][0] + first["BD"][1] - first["AC"][1]) / 4
    w = (first["BC"][0] - first["AD"][0] - first["BC"][1] + first["AD"][1]) / 4
    plus, minus = 2 - u, 2 - w
    return [4 * PRICE * (plus / 6 - minus / 4), 4 * PRICE * (plus / 4 - minus / 6)]


def report():
    digest, data, first = grams()
    mu = {k: moments(g) for k, g in data.items()}
    assert all(m[0] == 16 for m in mu.values())
    intervals = {k: tuple(PRICE * x for x in enclose(m)) for k, m in mu.items()}
    return {
        "manifest": digest,
        "first_AB_CD": first,
        "short_slope": short(first),
        "grams": data,
        "moments": mu,
        "centred": PRICE * 16,
        "words": intervals,
        "log_slope": slope_bounds(intervals),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
