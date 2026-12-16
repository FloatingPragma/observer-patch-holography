"""A stopped sign-pulse experiment with two compensated weak readers."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import hypot, pi, sin
from pathlib import Path

from . import guide_scale as guide

OUT = Path(__file__).with_suffix(".json")
P = sin(pi / 12) ** 2


def occupancy(data):
    # Entries of the signed source are in lexicographic occupied triples.
    ix = list(combinations(range(6), 3))

    def both(direction):
        q = data["directions"][direction]
        return Q(
            sum(
                q["numerator"][21 * i] for i, row in enumerate(ix) if {3, 4} <= set(row)
            ),
            q["denominator"],
        )

    f = both("F")
    return {
        key: [float(Q(1, 5) + s * b / 4096) for s in (-1, 1)]
        for key, b in [("F", f), ("R", both("W") - f)]
    }


def kernel(e):
    # Probability for 5 on left to move, minus probability with 5 on right.
    g = pi / 4

    def move(x):
        w = hypot(g, (9 + 6 * x) / 216)
        return (g * sin(w) / w) ** 2

    return move(e) - move(-e)


def taps(item):
    homes = item["owners"]
    block = {(x, y): [v[j : j + 3] for j in (0, 3, 6)] for x, y, *v in item["taps"]}

    def peer(x, y):
        matrix = block[homes[x - 1], homes[y - 1]]
        (i,) = [i for i, row in enumerate(matrix) if all(row)]
        (j,) = [j for j, a in enumerate(matrix[i]) if a < 0]
        return i, j

    k = peer(5, 4)[0]
    for i in (2, 4):
        j = peer(3, i)[1]
        yield j, k, Q(block[homes[2], homes[3]][k][j], item["denominator"])


def probe(occ, port, slot, a, amplitude):
    e = amplitude * a
    assert e.denominator == 1

    # Frozen-subtracted two-leg contrast at the launch holder.
    def signed(p44):
        return -float(a) * (P / 2 - P**2 * p44) * kernel(int(e))

    readings = {key: [signed(x) for x in pair] for key, pair in occ.items()}
    delta = {key: hi - lo for key, (lo, hi) in readings.items()}
    return dict(
        slot3=port,
        slot4=slot,
        flux=amplitude,
        incident=int(e),
        signed=readings,
        change=delta,
        R_minus_F=delta["R"] - delta["F"],
    )


def report():
    d = json.loads(guide.IN.read_bytes())
    ref = guide.report()
    occ = occupancy(d)
    table = {}
    for key, item in ref["entries"].items():
        direct, turned = taps(item)
        table[key] = dict(
            main=probe(occ, *direct, 36),
            double=probe(occ, *direct, 72),
            turned=probe(occ, *turned, 36),
        )
    return dict(
        manifest=d["manifest"],
        sample=ref["sample_sha256"],
        p=P,
        p44_low_high=occ,
        entries=table,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
