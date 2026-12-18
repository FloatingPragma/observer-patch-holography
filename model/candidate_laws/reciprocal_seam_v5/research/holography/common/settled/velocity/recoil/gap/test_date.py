"""Cross-check the joint clock orbit, omissions, mixed stops and independent dates."""

from fractions import Fraction
from itertools import product
import json
import os

from flint import arb
import numpy as np
import pytest
from scipy.linalg import expm

from . import date as d, two_clocks as t


def record():
    return json.loads(t.OUTPUT.read_bytes())


def test_independent_replay():
    assert t.run(os.environ.get("OPH_LDC_ROOT")) == record()
    # The pure OPH calculation must also replay the charged and neutral
    # clock counts, including the exact half-grid value at six services.
    assert t.run() == record()


def test_both_dates_and_motion():
    arms = record()["arms"]
    rates = []
    for name, sizes in t.s.SIZES.items():
        for size in sizes:
            arm = arms[name+str(size)]
            entry = t.s.entry(name, size)
            cal, rate, results = d.check(arm, entry["order"])
            assert cal.step.contains(arb(1)/108) and cal.g.contains(arb.pi()/4)
            assert rate == len(t.line.sector(entry).layers)
            assert sorted(day[0] for day, _, _, _ in results) == t.STOPS
            assert all((m+n).upper() < .008 for _, _, m, n in results)
            assert all(x.rad() < .00001 for _, obs, _, _ in results for x in obs)
            rates.append(rate)
            raw = d.proportions(arm["mixture"])
            assert abs(d.colour(raw[:7])) < 1
            assert abs(d.electric(raw[7:], cal.x)/cal.ref) < 1
            with pytest.raises(ValueError, match="sharp"):
                cal.decode(arm["mixture"])
    assert rates == [3, 4, 4, 4, 5, 5, 7]


def test_whole_colour_window():
    # A single opening probability already distinguishes the exact
    # lists by its reduced denominator. The filter also reads mixtures.
    z, _ = d.filter_coefficients()
    for name in t.s.SIZES:
        u = t.hand(name)
        powers = [np.linalg.matrix_power(u, j)[0, 0] for j in range(135)]
        p = [arb(float(abs(x)**2), 1e-12) for x in powers]
        a, b = 2, 3
        c, e = 0, 1
        for j in range(129):
            assert d.colour(p[j:j+7]).overlaps(z**j)
            if j:
                x, y = [(b, e), (e, -b), (-b, -e), (-e, b)][j % 4]
                exact = Fraction(((1 << j)+x)**2+y*y, (3 << j)**2)
                assert exact.denominator == 1 << (2*j-1)
                assert p[j].contains(float(exact))
                a, b = b, 3*b-4*a
                c, e = e, 3*e-4*c
    # Adding a fourth site need not improve the clock.
    arm = dict(tag=2, background=1, initial=[0]*3, order=[0, 2, 1])
    u = np.linalg.multi_dot(list(t.line.oph(arm)[::-1]))
    np.testing.assert_allclose(np.linalg.matrix_power(u, 12), np.eye(4), atol=1e-13)


def test_wrong_answers():
    arm = record()["arms"]["sphere80"]
    cal = d.Calibration.open(arm["open"])
    order = t.s.entry("sphere", 80)["order"]
    with pytest.raises(ValueError, match="record"):
        cal.decode(arm["clocks"][0][1:])
    with pytest.raises(ValueError, match="delay"):
        cal.decode(arm["clocks"][0][:-1]+[0])
    arm["dates"][0][1] += 1
    with pytest.raises(ValueError, match="masked date"):
        d.check(arm, order)
    arm["dates"][0][1] -= 1
    arm["motion"][0][0] = t.f.N
    with pytest.raises(ValueError, match="Motion"):
        d.check(arm, order)


def test_all_48_joint_columns():
    # Construct every word, link and visit of the accessible part of the
    # connected 13-home tree. Include both inactive attachment links.
    mark = t.s.entry("world", 8)
    steps, pulse, hold = t.e.matrices(mark)
    links = [(j, j+1) for j in range(7)]+[(1, 8), (8, 9), (8, 10), (10, 11), (11, 12)]
    words = []
    for i, y, site in product(range(8), range(2), range(3)):
        w = [4]*10+[1]*3
        w[i], w[8+y], w[10+site] = 5, 1, 2
        fields = [v+3*(j < i) for j, v in enumerate(mark["initial"])]+[0, -y, 0, 0, 0]
        words.append((w, fields))

    def visit(active):
        h = np.zeros((48, 48))
        for col, (w, fields) in enumerate(words):
            h[col, col] += sum(f*f for f in fields)/108
            for edge in active:
                a, b = links[edge]
                v, flux = w.copy(), fields.copy()
                v[a], v[b] = w[b], w[a]
                flux[edge] += t.s.Q[w[b]]-t.s.Q[w[a]]
                h[col, col] += np.pi/4
                h[words.index((v, flux)), col] -= np.pi/4
        return expm(-1j*h)

    order = mark["order"]
    groups = [[order[i] for i in g] for g in t.line.sector(mark).layers]
    # The first colour edge has priority 17 and the second 29.
    groups[0].append(10)
    groups[1].append(11)
    u = np.linalg.multi_dot([visit(g) for g in groups[::-1]])
    joint = np.kron(np.kron(np.linalg.multi_dot(list(steps[::-1])), np.diag(hold**len(steps))),
                    t.hand("world"))
    np.testing.assert_allclose(u, joint, rtol=0, atol=1e-13)
    # A charge pulse leaves a diagonal line price and no colour motion.
    line_price = [np.exp(-1j*(sum(x*x for x in mark["initial"])+3*(i % 2))/108)
                  for i in range(8)]
    predicted = np.kron(np.kron(np.diag(line_price), pulse), np.eye(3))
    np.testing.assert_allclose(visit([8]), predicted, rtol=0, atol=1e-13)
