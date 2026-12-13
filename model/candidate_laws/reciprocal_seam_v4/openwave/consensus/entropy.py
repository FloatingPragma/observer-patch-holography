"""Saturation of a finite terminal register on the two registered bridge contacts."""

from fractions import Fraction as F
from math import isqrt, log

import numpy as np
import sympy as sp

from ...dynamics import Sector
from ...research.free_records.box import cli
from ...research.observer_clock.action import source
from ...source import check_chart


def sector():
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    e = source.potential_field(chart, {12: 1, 16: 1, 0: 1, 3: -3})
    assert all(not sum(e[i] * s for i, s in col.items()) for col in chart.curl)
    assert (chart.reading(e, 16, 12), chart.reading(e, 0, 16)) == (-1, -2)
    s = Sector(((16, 12), (0, 16)), {0: 1, 16: 2, 12: 3}, (-1, -2))
    assert s.layers == ((0,), (1,)) and s.owners == (0, 12, 16)
    assert len(s.words) == 6 and set(s.fluxes) == {(-1, -2)}
    return s


def gate_tables(s):
    eye = sp.eye(6)
    a, b = [eye.extract(row.tolist(), range(6)) for row in s.swaps]
    assert a * a == b * b == eye and a * b * a == b * a * b
    return eye, a, b


def check_formula(eye, a, b):
    # Exact group algebra. Remove a common phase per comparison.
    i = sp.I
    w = (eye + i * b) * (eye + i * a) / 2
    even = eye + b * a + a * b
    odd = a + b + a * b * a
    proj = eye - even / 3
    j = w * proj - sp.Rational(3, 4) * proj
    assert w * even == i * odd and w * odd == i * even
    assert proj**2 == proj and j**2 == -sp.Rational(7, 16) * proj
    c, t, x, y = sp.symbols("c t x y")
    power = (c * even + i * t * odd) / 3 + x * proj + y * j
    explicit = (
        (4 * c + 8 * x) * eye
        + (4 * c - 4 * x - 3 * y) * b * a
        + (4 * c - 4 * x + 3 * y) * a * b
        + i * (4 * t + 2 * y) * (a + b)
        + i * (4 * t - 4 * y) * a * b * a
    ) / 12
    assert (power - explicit).expand() == sp.zeros(6)
    return w


def gap_certificate(n=256):
    """Integer enclosure of every coherent count by boxes covering 16x²+7y²=16."""
    gap = 1
    boxes = 0
    for j in range(-n, n):
        lo, hi = sorted((abs(j), abs(j + 1)))
        bottom = isqrt((16 * (n * n - hi * hi)) // 7)
        top = isqrt((16 * (n * n - lo * lo)) // 7) + 1
        for sign in (-1, 1):
            # Centres in units of 1/(2n), radii 1 and top-bottom.
            x, y = 2 * j + 1, sign * (bottom + top)
            for c, t in ((2 * n, 0), (0, 2 * n)):
                boxes += 1

                def square(a, b, offset):
                    z = abs(a * x + b * y + offset)
                    r = abs(a) + abs(b) * (top - bottom)
                    return max(z - r, 0) ** 2, (z + r) ** 2

                X = square(8, 0, 4 * c)
                Y = square(-4, -3, 4 * c)
                Z = square(-4, 3, 4 * c)
                U = square(0, 2, 4 * t)
                V = square(0, -4, 4 * t)
                size = (24 * n) ** 2
                # At least one of the three masses differs from 1/3.
                bound = max(
                    max(r[0] + s[0] - size // 3, size // 3 - r[1] - s[1], 0)
                    for r, s in ((X, U), (Y, V), (Z, U))
                )
                gap = min(gap, F(bound, size))
    assert gap > F(1, 20)
    return dict(segments=2 * n, boxes=boxes, gap=str(gap))


def region(s, joint):
    return [
        sum(joint[i] for i, w in enumerate(s.words) if w[0] == j) for j in (1, 2, 3)
    ]


def transfers(s, w):
    # Explicit inverse preparations, with no filtering at the terminal reader.
    assert w.H * w == sp.eye(6)
    t = sp.symbols("t", real=True)
    trials = []
    for target in (2, 3):
        masses = (
            [sp.Rational(1, 4) - t / 2] * 2
            + [sp.Rational(1, 4) + t * int(j == target) for j in (2, 3)]
            + [0, 0]
        )
        terminal = sp.Matrix(
            [
                z * sp.sqrt(m)
                for z, m in zip([1, sp.I, sp.I, -1, 0, 0], masses, strict=True)
            ]
        )
        preparation = w.H * terminal
        assert preparation.subs(t, 0) == sp.eye(6)[:, 0]
        assert (w * preparation - terminal).expand() == sp.zeros(6, 1)
        p = region(s, masses)
        ds = sp.diff(-sum(z * sp.log(z) for z in p), t).subs(t, 0).simplify()
        de = sp.diff(p[0] * sp.log(2), t)
        assert ds == sp.log(2) and de == -ds
        for step in (-sp.Rational(1, 16), sp.Rational(1, 16)):
            launch = np.array(preparation.subs(t, step), complex).ravel()
            observed = abs(s.evolve(2, launch)) ** 2
            expected = np.array(sp.Matrix(masses).subs(t, step), float).ravel()
            np.testing.assert_allclose(observed, expected, atol=1e-13, rtol=0)
        trials.append(
            dict(
                to=target,
                terminal_masses=list(map(str, masses)),
                interior=list(map(str, p)),
                preparation=list(map(str, preparation)),
                slopes=[str(ds), str(de)],
            )
        )
    return trials


def read(mounted=False):
    info = check_chart(mounted)
    s = sector()
    eye, a, b = gate_tables(s)
    w = check_formula(eye, a, b)
    # Fix the one-sweep menu by reachability before assigning Born weights.
    reach = (eye + b) * (eye + a)
    menu = [int(x != 0) for x in reach[:, 0]]
    d = region(s, menu)
    assert d == [2, 1, 1] and sum(menu) == 4
    first = [sp.expand_complex(abs(z) ** 2) for z in w[:, 0]]
    assert first == [sp.Rational(x, 4) for x in menu]
    assert s.words[:4] == ((1, 3, 2), (1, 2, 3), (2, 3, 1), (3, 2, 1))
    # Change just the incoming coherence within that same menu.
    v = (eye[:, 0] + (sp.sqrt(3) + sp.I) / 2 * a[:, 0]) / sp.sqrt(2)
    rival = [sp.simplify(sp.expand_complex(abs(z) ** 2)) for z in w * v]
    assert [int(x != 0) for x in rival] == menu
    assert region(s, rival) == [sp.Rational(1, 2), sp.Rational(1, 8), sp.Rational(3, 8)]
    # A genuine two-word counterexample on the first comparison alone.
    half = (eye + sp.I * a) / sp.sqrt(2)
    binary = [
        [sp.simplify(sp.expand_complex(abs(z) ** 2)) for z in half * start]
        for start in (eye[:, 0], v)
    ]
    assert binary[0][:2] == [sp.Rational(1, 2)] * 2
    assert binary[1][:2] == [sp.Rational(1, 4), sp.Rational(3, 4)]
    # Changed exchange angle, same supports, charges and preparations.
    changed = (sp.sqrt(3) * eye + sp.I * b) * (sp.sqrt(3) * eye + sp.I * a) / 4
    angle = [sp.simplify(abs(z) ** 2) for z in changed[:, 0]]
    assert [int(x != 0) for x in angle] == menu
    # The full six words really can occur at a single later stop.
    six = [sp.expand_complex(abs(z) ** 2) for z in (w**3)[:, 0]]
    assert all(x > 0 for x in six) and region(s, [1] * 6) == [2] * 3
    for n, vector, actual in (
        (2, None, first),
        (2, np.array(v, complex).ravel(), rival),
        (6, None, six),
    ):
        np.testing.assert_allclose(
            abs(s.evolve(n, vector)) ** 2, np.array(actual, float), atol=1e-13, rtol=0
        )
    # Distinct instrument. Read and reprepare sharp words after each sweep.
    p = reach / 4
    fair = sp.ones(6) / 6
    assert p * fair == fair * p == fair
    assert p * p - fair == (p - fair) / 4
    return dict(
        level1=info,
        owners=list(s.owners),
        words=[list(word) for word in s.words],
        binary=[list(map(str, row[:2])) for row in binary],
        one_sweep=dict(
            exterior_counts=d,
            sharp=list(map(str, first)),
            interior=list(map(str, region(s, first))),
            coherent_control=list(map(str, rival)),
            control_interior=list(map(str, region(s, rival))),
            slope_control=log(3),
            angle_pi_over_six=list(map(str, angle)),
            transfers=transfers(s, w),
        ),
        full=dict(
            exterior_counts=[2, 2, 2],
            six_counts=list(map(str, six)),
            interior_at_six=list(map(str, region(s, six))),
            all_counts=gap_certificate(),
        ),
        monitored=dict(after_first_ratio="1/4", word_limit="1/6", interior_limit="1/3"),
    )


if __name__ == "__main__":
    cli(read, __file__)
