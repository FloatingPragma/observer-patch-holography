"""Three released probes, two Gram readings, one held volume comparison."""

from fractions import Fraction as Q
from itertools import islice, product
import json
from math import acos, acosh
from pathlib import Path
import sys

import sympy as sp

from ...light_area.collective import pilot
from ...moving_surface import read as surface

HERE = Path(__file__).resolve().parent
FILE = HERE / "record.json"
ERROR = Q(1, 10**5)


def readings():
    """Pooled three-rim returns in the larger joined aperture, through step 3."""
    source, cols, n, depth, ids, _, _, gram = surface.geometry()
    assert ids == [1, 2, 5] and max(depth[i] for i in ids) == 1
    responses = []
    for j in ids:
        turns = cols[j]
        signals = [turns, *pilot.direct(cols, n, turns, 3)]
        responses.append(
            [
                [sum(sign * x.get(e, 0) for e, sign in cols[i].items()) for i in ids]
                for x in signals
            ]
        )
    ys = [sp.Matrix(rows).T for rows in zip(*responses, strict=True)]
    # Independent wave recurrence from the same launch.
    for t, d, r in islice(surface.traces(gram, n, ids), 4):
        assert ys[t] == sp.Matrix([r[i] for i in ids]) / d
    return source, ids, ys


def enclosure(m, epsilon):
    """Sharp determinant range over a box, since the determinant is multiaffine."""
    flat = list(map(Q, m))

    def vertex(signs):
        a, b, c, d, e, f, g, h, i = (
            x + epsilon * s for x, s in zip(flat, signs, strict=True)
        )
        return a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)

    values = [vertex(s) for s in product((-1, 1), repeat=9)]
    return min(values), max(values)


def audit(ys):
    x, y, z = [ys[t + 1] - ys[t] for t in range(3)]
    # There are three distinct real eigenvalues above 1 in every error box.
    den = enclosure(x, 2 * ERROR)
    second = enclosure(y, 2 * ERROR)
    last = enclosure(z, 2 * ERROR)
    assert max(den[1], second[1], last[1]) < 0
    samples = []
    for t, s in zip((1, Q(6, 5), Q(27, 20), Q(8, 5)), (-1, 1, -1, 1), strict=True):
        lo, hi = enclosure(y - t * x, 2 * (1 + t) * ERROR)
        assert min(s * lo, s * hi) > 0
        samples.append([t, lo, hi])
    minus = samples[0][1]
    plus = enclosure(y + x, 4 * ERROR)[0]
    assert plus < 0
    # |det z det x| <= det(y+x) det(y-x) is necessary, even with a
    # general fixed positive quadratic form on the three receiver outputs.
    gap = last[1] * den[1] - minus * plus
    assert gap > 0
    ratio = second[0] / den[1]
    assert ratio < Q(9, 4)
    a, b = y * x.inv(), z * x.inv()
    return dict(
        determinants=[m.det() for m in (x, y, z)],
        first_volume_ratio=a.det(),
        first_volume_upper=ratio,
        third_volume_ratio=b.det(),
        third_volume_ceiling=(a * a - sp.eye(3)).det(),
        per_raw_entry_error=ERROR,
        determinant_boxes=[den, second, last],
        determinant_samples=samples,
        cleared_violation_floor=gap,
    )


def decode(g1, g2):
    """Analytic inverse, evaluated numerically after exact eigenvalue recovery."""
    factors = (g1.inv() * g2 / 4).eigenvals()
    assert all(q.is_positive for q in factors)
    vals = sorted(q for q, count in factors.items() for _ in range(count))

    def inverse(q):
        return (
            acosh(float(sp.sqrt(q))) ** 2 if q >= 1 else -(acos(float(sp.sqrt(q))) ** 2)
        )

    return vals, sum(map(inverse, vals))


def prediction(g1, g2):
    return (g2 - g1) * g1.inv() * (g2 - g1)


def control(a, v):
    """C=diag(cosh or cos), v the first observed three separation columns."""
    c = sp.diag(*a)
    y = 2 * c * v
    z = (4 * c * c - sp.eye(3)) * v
    first, second, last = [m.T * m for m in (v, y, z)]
    assert prediction(first, second) == last
    vals, value = decode(first, second)
    assert vals == sorted(q * q for q in a)
    return dict(factors=vals, lambda_times_interval_squared=round(value, 12))


def run():
    src, ids, ys = readings()
    v = sp.Matrix([[1, 1, 1], [1, 2, 0], [0, 1, 2]])
    h = sp.Rational(5, 4)
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        home=pilot.HOME,
        faces=ids,
        signed_sums=[y.tolist() for y in ys],
        trial=audit(ys),
        controls=dict(
            first_columns=v.tolist(),
            flat=control([1] * 3, v),
            de_sitter=control([h] * 3, v),
            product=control([h, 1, 1], v),
            negative=control([sp.Rational(3, 4)] * 3, v),
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    result = json.dumps(run(), default=str, indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        FILE.write_text(result)
    else:
        assert FILE.read_text() == result
