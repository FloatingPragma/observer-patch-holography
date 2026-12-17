"""Read relative scalar phases across active pair charges on the last World three."""

import json
from cmath import exp
from itertools import accumulate, pairwise
from math import cos, hypot, sin, sqrt
from pathlib import Path

from ..baryons import reaction as r

OUT = Path(__file__).with_suffix(".json")
Q = r.v.Q
# Spectator c, right orders 4b and b4. Last row held from the phase fit.
CASES = ((4, 5), (4, 1), (5, 5), (5, 1), (1, 1), (1, 5))
PHASES = (1, -1, 1j, -1j)
UNIT = 10**9


def counts(c, b, active, offset=1, mark=False):
    """An isolated right visit or a left then right visit. Read one sharp word."""
    homes = r.guide.PATH[-3 if active else -2 :]
    order = tuple(sorted(homes).index(h) for h in homes)
    edges = tuple(pairwise(order))
    labels = [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
    for label in (c, 4, b):
        labels.remove(label)

    def launch(right):
        word = tuple(labels) + (c,) + right
        fields = tuple(accumulate(Q[i] for i in word))
        assert fields[-1] == 0
        tail = word[-len(homes) :]
        sites = tuple(tail[order.index(k)] for k in range(len(homes)))
        return r.v.primary(sites, edges, fields[-len(homes) : -1])

    left, right = launch((4, b)), launch((b, 4))
    (target,) = left
    (other,) = right
    assert target[-1] == other[-1] and target[1][-1] == -Q[b]
    if mark:
        other = (*other[:2], other[2] + (("copy",),))
    rates = []
    for z in PHASES:
        x = {target: 1 / sqrt(2), other: offset * z / sqrt(2)}
        final = r.v.distribution(r.v.release(x, edges, len(edges)))
        rates.append(round(UNIT * final[target[:2]]))
    return rates


def fringe(rates):
    p, m, i, j = rates
    return complex(p - m, j - i) / (2 * UNIT)


def stay(c, v, e, g, chi):
    if v == c:
        return exp(-1j * chi * e**2)
    new = e + Q[v] - Q[c]
    d = chi * (e**2 - new**2) / 2
    w = hypot(g, d)
    return exp(-1j * (g + chi * e**2 - d)) * (cos(w) - 1j * d * sin(w) / w)


def forecast(c, b, g, chi):
    e = -Q[b]
    return (
        stay(c, 4, e, g, chi).conjugate() * stay(c, b, e, g, chi) * exp(1j * chi * e**2)
    )


def report():
    links, _, _ = r.guide.registration()
    assert [links[j, j + 1] for j in (7, 8)] == [5, 43]
    p, strict = r.pair((5, 4)), r.pair((6, 0))
    return {
        "manifest": r.guide.stream.PIN,
        "homes": list(r.guide.PATH[-3:]),
        "unit": UNIT,
        "sharp_strict": [round(UNIT * x) for x in (p, strict)],
        "columns": ["1", "-1", "i", "-i"],
        "cases": [
            {
                "word": [c, 4, b],
                "totals": [Q[c], Q[c] + Q[b]],
                "right_only": counts(c, b, False),
                "both": counts(c, b, True),
                # Supplied phase plate simulating a fee of .02 times active total.
                "plate": counts(c, b, True, exp(-0.02j * Q[b])),
            }
            for c, b in CASES
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
