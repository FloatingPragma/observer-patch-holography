"""An exactly recurring colour experiment on a proposed fixed-volume chart."""

from itertools import combinations
import json
from pathlib import Path

import sympy as s

from . import held_pressure as h

R = s.Rational
OUT = Path(__file__).with_suffix(".json")
G0 = R(8, 17)
TMAX, UMAX = R(1, 80), R(1, 1000)
FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 3, 4))
DIAL, SHIFT = s.symbols("t u")


def states():
    v, g, a, b, ref, x, table, _ = h.experiment()
    f = h.m.canon(b * a)
    modes = [s.eye(5)]
    for r in (f, h.m.canon(f * f)):
        adj = h.m.canon(g.inv() * r.H * g)
        modes.extend([h.m.canon((r + adj) / 2), h.m.canon((r - adj) / (2 * s.I))])

    def direction(m, i, d):
        weights = table.inv() * s.Matrix([0, 0, m, i, d])
        return h.m.canon(
            sum((q * y for y, q in zip(modes, weights, strict=True)), s.zeros(5))
        )

    tangent = direction(R(3, 32), -R(3, 16), 1)
    correction = direction(-R(1, 2), 1, 0)
    return v, g, a, b, (ref, tangent, correction, x)


def word_moments(v, g, matrix):
    """Unprobed terminal name probabilities, or their linear changes."""
    left = g.inv() * v.T
    weights = [s.expand((v[j, :] * matrix * left[:, j])[0]) for j in range(v.rows)]
    assert sum(weights) == matrix.trace()
    gram = s.zeros(3)
    mass = dict.fromkeys(FACES, matrix.trace())
    for w, t in zip(h.m.WORDS, weights, strict=True):
        names = s.eye(3)[[j - 1 for j in w], :]
        z = (names[:3, :] - names[[5, 4, 3], :]) / 2
        gram += t * z * z.T
        for f in FACES:
            mass[f] -= R(4, 3) * t * sum(w[i] == w[j] for i, j in combinations(f, 2))
    return gram, s.Matrix(list(mass.values()))


def floor(poly):
    """Conservative lower bound throughout the closed parameter box."""
    return sum(
        (c if j + k == 0 else -abs(c) * TMAX**j * UMAX**k)
        for (j, k), c in s.Poly(poly, DIAL, SHIFT).terms()
    )


def bracket(poly, t):
    lo, hi = s.S.Zero, UMAX
    expr = s.Poly(poly.subs(DIAL, t), SHIFT)
    for _ in range(42):
        mid = (lo + hi) / 2
        if expr.eval(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert expr.eval(lo) <= 0 <= expr.eval(hi)
    return lo, hi


def report():
    v, g, _, _, launches = states()
    (base, a), (tangent, b), (correction, c), (blind, _) = [
        word_moments(v, g, r) for r in launches
    ]
    poly = s.expand((base + DIAL * tangent + SHIFT * correction).det() - G0**3)
    runs = []
    for t in (-TMAX, TMAX):
        low, high = bracket(poly, t)
        bounds = []
        for start, rate, adjust in zip(a, b, c, strict=True):
            pair = sorted(start + t * rate + u * adjust for u in (low, high))
            bounds.append(list(map(str, pair)))
        runs.append(
            dict(
                dial=str(t),
                shift_interval=list(map(str, (low, high))),
                determinant_rate_intervals=bounds,
            )
        )
    whole = (R(2, 3) * s.trace(tangent * tangent) - b.dot(b) / 16) / (4 * G0**2)
    return dict(
        chart=h.m.six_radii.chart(),
        faces=["".join(map(str, c)) for c in FACES],
        gram_slope=[list(map(str, row)) for row in tangent.tolist()],
        gram_correction=[list(map(str, row)) for row in correction.tolist()],
        face_slopes=list(map(str, b)),
        correction_slopes=list(map(str, c)),
        held_pressure_trace_slope=str(blind.trace()),
        volume_polynomial=str(poly),
        increasing_by_at_least=str(floor(s.diff(poly, SHIFT))),
        upper_end_above_zero_by=str(floor(poly.subs(SHIFT, UMAX))),
        relative_whole_area_second=str(whole),
        runs=runs,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
