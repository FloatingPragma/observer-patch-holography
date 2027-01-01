"""What the lines of five encounters can determine in one chart of readings."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("collision.py")))
dot, diff, shares, sample = (C[k] for k in ("dot", "diff", "shares", "sample"))
PAIRS = tuple(combinations_with_replacement(range(4), 2))


def quadratic(x):
    return [x[i] * x[j] * (1 if i == j else 2) for i, j in PAIRS]


def constraints(tracks):
    rows = [[w*w*y for y in quadratic((1, *a))] for w, a in zip(shares(tracks), tracks)]
    return [diff(rows[i], rows[i+2]) for i in (0, 1)]


def solve(rows):
    """Exact rank and normalized null form when the ray is unique and Q00 nonzero."""
    basis = {}
    for row in rows:
        a = list(row)
        for i in range(len(a)):
            p = a[i]
            if not p:
                continue
            if i not in basis:
                basis[i] = [Q(t, p) for t in a]
                break
            a = [x - p*y for x, y in zip(a, basis[i])]
    if len(basis) != len(PAIRS) - 1:
        return len(basis), None
    ans = [Q(1)] * len(PAIRS)
    for i in sorted(basis, reverse=True):
        ans[i] = -dot(ans[i+1:], basis[i][i+1:])
    if not ans[0]:
        return len(basis), None
    assert all(dot(ans, row) == 0 for row in rows)
    return len(basis), tuple(x / ans[0] for x in ans)


def bilinear(form, x, y):
    return sum(c * (x[i]*y[j] if i == j else x[i]*y[j] + x[j]*y[i])
               for c, (i, j) in zip(form, PAIRS))


def validate(form, tracks):
    """The observer axis is timelike. Check three negative transverse pivots."""
    assert form[0] == 1
    frame = []
    for i in range(4):
        v = tuple(Q(j == i) for j in range(4))
        for u in frame:
            k = bilinear(form, v, u) / bilinear(form, u, u)
            v = diff(v, [k*x for x in u])
        assert (1 if i == 0 else -1) * bilinear(form, v, v) > 0
        frame.append(v)
    for a in tracks:
        x = (1, *a)
        assert bilinear(form, x, x) > 0 and bilinear(form, x, frame[0]) > 0


def survey(h):
    settings = (
        (0, (Q(3, 5), Q(5, 4)), (0, 1)),
        (1, (Q(3, 5), Q(5, 4)), (0, 1)),
        (2, (Q(3, 5), Q(5, 4)), (0, 1)),
        (0, (-Q(3, 5), Q(5, 4)), (Q(3, 5), Q(4, 5))),
        (1, (Q(5, 13), Q(13, 12)), (-Q(4, 5), Q(3, 5))),
        (0, (-Q(5, 13), Q(13, 12)), (Q(4, 5), -Q(3, 5))),
    )
    for n, boost, angle in settings:
        yield [a[n:] + a[:n] for a in sample(boost, angle, h)]


def root(squared):
    r = Q(isqrt(squared.numerator), isqrt(squared.denominator))
    assert r > 0 and r**2 == squared
    return r


def reserve(form, ratio, three):
    """Predict an unseen fourth velocity using only the first three and mass ratio."""
    momenta = []
    for mass, a in zip((ratio, 1, ratio), three, strict=True):
        x = (1, *a)
        squared = bilinear(form, x, x)
        norm = root(squared)
        momenta.append([mass * t / norm for t in x])
    last = tuple(a + b - c for a, b, c in zip(*momenta))
    assert last[0] > 0 and bilinear(form, last, last) == 1
    return tuple(x / last[0] for x in last[1:])


def recover(panels, expected):
    training = panels[:5]
    assert [solve([r for p in training[:n] for r in constraints(p)])[0]
            for n in range(1, 6)] == [2, 4, 6, 8, 9]
    histogram = Counter()
    accepted = []
    for bits in product((False, True), repeat=5):
        rows = []
        for tracks, flip in zip(training, bits):
            c = tracks[:2] + tracks[2:][::-1] if flip else tracks
            rows.extend(constraints(c))
        rank, form = solve(rows)
        histogram[rank] += 1
        if form:
            accepted.append((bits, form))
    assert histogram == {9: 1, 10: 31}
    assert accepted == [((False,) * 5, expected)]
    form = accepted[0][1]
    ratios = set()
    for tracks in training:
        validate(form, tracks)
        u, v, *_ = [f*f * dot(form, quadratic((1, *a))) for f, a in zip(shares(tracks), tracks)]
        ratios.add(root(u / v))
    ratio, = ratios
    assert ratio == Q(16, 35)
    assert reserve(form, ratio, panels[5][:3]) == panels[5][3]
    print("Pairing ranks", dict(histogram), "and withheld fourth velocity", panels[5][3])


def check():
    h = Q(11, 10)
    r = -1 / (h*h)
    charts = list(survey(h))
    recover(charts, (1, 0, 0, 0, r, 0, 0, r, 0, r))

    # A second reader dates t + x/4 and doubles the y coordinate.
    def changed(a):
        x, y, z = a
        t = 1 + x/4
        return x/t, 2*y/t, z/t

    other = [[changed(a) for a in panel] for panel in charts]
    recover(other, (1, -Q(1, 4), 0, 0, r + Q(1, 16), 0, 0, r/4, 0, r))
    # If the two arms never leave one plane, entries involving depth stay free.
    plane = [constraints([(a, b, 0) for a, b, _ in sample(boost, (0, 1), h)])
             for boost in ((Q(3, 5), Q(5, 4)), (Q(5, 13), Q(13, 12)))]
    assert solve([r for rows in plane for r in rows] * 5)[0] <= 5

    # Six three-dimensional scatterings, all at the same total four-direction.
    # Rotate the whole arrangement before a common boost along axis one.
    rows = []
    null = (1, -Q(3, 5), 0, 0)
    for n, sign in product(range(3), (-1, 1)):
        tracks = []
        for e, p, q in ((20, 12, 0), (37, -12, 0), (20, 0, 12*sign), (37, 0, -12*sign)):
            v = (p, q, 0)
            x, y, z = v[n:] + v[:n]
            energy = Q(5*e + 3*x, 4)
            tracks.append((Q(5*x + 3*e, 4)/energy, y/energy, z/energy))
        rows.extend(constraints(tracks))
        p, q, *_ = shares(tracks)
        assert tuple(p*x + q*y for x, y in zip(*tracks[:2])) == (Q(3, 5), 0, 0)
    square = [null[i]*null[j] for i, j in PAIRS]
    assert all(dot(row, square) == 0 for row in rows)
    assert solve(rows)[0] <= 8


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
