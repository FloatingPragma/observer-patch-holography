"""Common-frequency lift test using six sharp World rates."""

import json
from itertools import product
from pathlib import Path

from flint import arb, ctx

from . import pair_spectrum as pairs

FILE = Path(__file__).with_suffix(".json")
LIMIT = 100_000


def shortest():
    data = pairs.observations()
    return [
        min((r for r in data if not r.long and r.q == q), key=lambda r: r.homes)
        for q in (1, 3, 4)
    ]


def phase(p, y):
    """Folded frequency in turns."""
    return (y / (2 * p) - 1).acos() / (2 * arb.pi())


def integers(ball):
    return range(
        int(ball.lower().ceil().unique_fmpz()),
        int(ball.upper().floor().unique_fmpz()) + 1,
    )


def solve(records):
    def band(x):
        return arb(x, "1.75e-7")

    a, b, c = [phase(band(r.p), band(r.y)) for r in records]
    r = records[-1]
    k = pairs.ratio2(band(r.p), band(r.y), 4)
    d = ((4 + 81 * k) / (4 + k)).sqrt() - 1
    assert d > 0 and d * LIMIT < 139
    # m3-m1 is a small integer. Its value bounds m1 directly.
    survivors = []
    for j, s, t in product(range(140), (-1, 1), (-1, 1)):
        for m in integers((j + t * b - s * a) / d - s * a):
            x = m + s * a
            if x < 0 or x > LIMIT:
                continue
            y = m + j + t * b
            z = ((255 * y * y - 175 * x * x) / 80).sqrt()
            for u in (1, -1):
                for k4 in integers(z - u * c):
                    survivors.append(((m, s), (m + j, t), (k4, u)))
    return survivors


def wrong(records):
    """A competing high-frequency fit to both first and second contrasts."""
    a, b, _ = (phase(arb(r.p), arb(r.y)) for r in records)
    x = 11161 - a
    y = 11176 + b
    g2 = arb.pi() ** 2 * (81 * x * x - y * y) / 80
    chi2 = arb.pi() ** 2 * (y * y - x * x) / 20
    errors = []
    for r in records:
        w = (g2 + r.q**4 * chi2 / 4).sqrt()
        errors.append(
            [
                g2 * ((n * w).sin() / w) ** 2 - observed
                for n, observed in enumerate((r.p, r.y), 1)
            ]
        )
    return g2.sqrt(), chi2.sqrt(), errors


def report():
    rows = shortest()
    with ctx.workprec(128):
        g, chi, errors = wrong(rows)
        return {
            "homes": [r.homes for r in rows],
            "contrasts": [r.q for r in rows],
            "first_second": [[r.p, r.y] for r in rows],
            "limit_turns": LIMIT,
            "compatible": solve(rows),
            "control": {
                "g": float(g),
                "chi": float(chi),
                "errors": [[float(e) for e in pair] for pair in errors],
            },
        }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
