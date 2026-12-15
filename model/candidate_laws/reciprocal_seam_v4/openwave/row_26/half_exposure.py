"""Five native visits determine a regional action variation in the singlet guide."""

import json
from pathlib import Path

import sympy as s

from . import held_pressure as h

m = h.m
OUT = Path(__file__).with_suffix(".json")
ID = s.eye(5)


def profile(w0, w1, w2):
    """Centred left-half score, contact order 01/23/45, 12/34, B, A, B."""
    b = w1 + w2
    a = s.sympify(b) / 2
    return ((b, 0, 0), (a, 0), (2 * w0 - w2, w2, 0), (a, 0), (b, 0, 0))


def series():
    _, g, links = m.panel()
    u = ID
    stops = []
    for k in range(5):
        active = links[k % 2 :: 2]
        stops.append([m.canon(g.inv() * u.H * g * p * u) for p in active])
        u = m.canon(m.step(active) * u)
    return stops


def combine(stops, weights):
    return m.canon(
        sum(
            (
                x * y
                for row, coeff in zip(stops, weights, strict=True)
                for x, y in zip(row, coeff, strict=True)
            ),
            s.zeros(5),
        )
    )


def rank(stops):
    _, g, _ = m.panel()
    columns = []
    for u in [ID, *sum(stops, [])]:
        a = m.canon(g * u)
        assert a == a.H
        columns.append(
            s.Matrix(
                [
                    s.re(a[i, j]) if i <= j else s.im(a[i, j])
                    for i in range(5)
                    for j in range(5)
                ]
            )
        )
    return s.Matrix.hstack(*columns).rank()


def preparation():
    """A-origin sweep-steady reference and tangent changing only the middle active price."""
    _, g, a, b, ref, _, table, _ = h.experiment()
    f = m.canon(b * a)
    basis = [ID]
    for u in (f, m.canon(f * f)):
        v = m.canon(g.inv() * u.H * g)
        basis.extend([m.canon((u + v) / 2), m.canon((u - v) / (2 * s.I))])
    coeff = table.inv() * ID[:, 3]
    x = m.canon(sum((c * t for c, t in zip(coeff, basis, strict=True)), s.zeros(5)))
    assert x.trace() == 0 and g * x == x.H * g and m.canon(f * x - x * f) == s.zeros(5)
    assert s.expand((x * x).trace()) == s.Rational(6806, 1225) < s.Rational(42, 17) ** 2
    return ref, x, coeff


def report():
    _, g, links = m.panel()
    a = m.step(links[1::2])
    ref, x, coeff = preparation()
    x_b = m.canon(a * x * g.inv() * a.H * g)
    rows = series()
    weights = profile(1, 1, 1)
    left = combine(rows, weights)
    right = combine(rows, [w[::-1] for w in weights])
    arms = []
    for t in (s.Rational(-1, 42), s.S.Zero, s.Rational(1, 42)):
        rho = ref + t * x_b

        def mean(op):
            return s.expand((op * rho).trace())

        repeats = [[str((3 - mean(p)) / 4) for p in stop] for stop in rows]
        assert mean(left) == mean(right) == s.Rational(78, 17) + t
        arms.append(
            dict(
                dial=str(t),
                repeat=repeats,
                left=str(mean(left)),
                right=str(mean(right)),
                total=str(mean(left + right)),
            )
        )
    return dict(
        holders=json.loads(h.t.OUT.read_bytes())["chart"]["holders"],
        matching="B A B A B",
        contact_order={"B": ["01", "23", "45"], "A": ["12", "34"]},
        left_exposures=[list(map(str, w)) for w in weights],
        rank_with_identity=rank(rows),
        tangent=list(map(str, coeff)),
        squared_norm=str(s.expand((x * x).trace())),
        arms=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
