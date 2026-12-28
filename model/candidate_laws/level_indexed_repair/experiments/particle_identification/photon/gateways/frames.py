"""Bound the relative response for every compatible choice of six proper turns."""

from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import column, columns, literal, recorded_arms  # noqa: E402

SCALE = 10**11
IDENTITY = tuple(range(13))


def rotations(faces, numbering, rings, opposite):
    """Map the pole and one oriented edge. The remaining ten ports are forced."""
    triples = {tuple(numbering.index(i) for i in f) for f in faces}
    oriented = {f[j:] + f[:j] for f in triples for j in range(3)}
    group = []
    for a in range(12):
        for m in range(5):
            g = list(IDENTITY)
            g[0], g[opposite[0]] = a, opposite[a]
            for i, j in zip(rings[0], rings[a][m:] + rings[a][:m]):
                g[i], g[opposite[i]] = j, opposite[j]
            assert sorted(g) == list(IDENTITY)
            assert {tuple(g[i] for i in f) for f in triples} <= oriented
            group.append(tuple(g))
    assert len(set(group)) == 60
    return group


def pulse(matrices, i):
    """Approximate a single orthogonal pulse by integers in units of 1/SCALE."""
    cols = []
    for j in IDENTITY:
        col = []
        for lo, hi in column(matrices, ((i, 1),), j):
            x = round((lo + hi) * SCALE / 2)
            assert x - 5 <= lo * SCALE <= hi * SCALE <= x + 5
            col.append(x)
        cols.append(col)
    return tuple(zip(*cols))


def compose(g, h):
    return tuple(g[i] for i in h)


def multiply(a, b):
    columns = list(zip(*b))
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in columns) for r in a)


def propagators(arm, turns, pulses, target):
    choices = []
    for a, b in zip(*arm):
        step = []
        for g in turns:
            if g[a] == target[b]:
                # Apply the issuing pulse, then carry its axes into the receiver's chart.
                step.append((g, tuple(pulses[a][g.index(i)] for i in IDENTITY)))
        assert len(step) == 5
        choices.append(step)
    out = []
    for (f, F), (g, G), (h, H) in product(*choices):
        flat = compose(h, compose(g, f))
        matrix = multiply(H, multiply(G, F))
        out.append((flat, tuple(x for row in matrix for x in row)))
    return out


def certify(arms, turns, pulses, target, lower, flat_lower, upper, mismatch):
    left, right = (propagators(arm, turns, pulses, target) for arm in arms)
    traces, flat, amplitudes = [], [], []
    for (g, L), (h, R) in product(left, right):
        tr = sum(x * y for x, y in zip(L, R))
        # <e0,R^T L e0> is the inner product of the two first columns.
        amplitudes.append(sum(x * y for x, y in zip(L[::13], R[::13])))
        traces.append(tr)
        if g == h:
            flat.append(tr)
    assert (len(traces), len(flat)) == (15625, 273)
    # Six factors in tr(R^T L). A 13x13 matrix with entry errors <=5/SCALE
    # has operator error <=65/SCALE. Bound every product, then its trace.
    error = 13 * ((1 + Fraction(65, SCALE)) ** 6 - 1)
    assert error < Fraction(6, 10**8)
    for name, values, predicted_min in (
        ("all", traces, lower),
        ("flat", flat, flat_lower),
    ):
        bounds = []
        for v, expected in ((min(values), predicted_min), (max(values), upper)):
            center = Fraction(v, SCALE**6)
            assert abs(center - Fraction(expected)) + error < Fraction(1, 10**6)
            bounds.append(float(center))
        print(name, len(values), "trace extrema within 1e-6 of", bounds)
    assert Fraction(max(traces), SCALE**6) + error < Fraction("12.744")
    assert Fraction(min(flat), SCALE**6) - error > Fraction("4.696")
    largest = Fraction(max(map(abs, amplitudes)), SCALE**6)
    lo = 1 - (largest + error / 13) ** 2
    hi = 1 - (largest - error / 13) ** 2
    assert Fraction(mismatch) < lo <= hi < Fraction(mismatch) + Fraction(1, 10**6)
    assert lo > Fraction("0.0348")
    assert (1 - Fraction("0.0348")) ** 85 < Fraction("0.05")
    print("Minimum loss of return to port 0 bounded by", float(lo), float(hi))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the frame comparison")
    faces = literal("screen.py", "FACES")
    numbering = literal("ports.py", "LEAN")
    matrices, rings = columns(faces, numbering)
    gateways = tuple(numbering.index(i) for i in faces[0])
    arms = recorded_arms(gateways)
    opposite = tuple(numbering.index(11 - i) for i in numbering)
    turns = rotations(faces, numbering, rings, opposite)
    pulses = {i: pulse(matrices, i) for i in gateways}
    print("Incident port")
    certify(
        arms, turns, pulses, IDENTITY, "0.002830", "4.708461", "12.743388", "0.034826"
    )
    print("Opposite of incident port")
    certify(
        arms, turns, pulses, opposite, "0.008091", "4.696592", "12.233315", "0.174103"
    )


if __name__ == "__main__":
    main()
