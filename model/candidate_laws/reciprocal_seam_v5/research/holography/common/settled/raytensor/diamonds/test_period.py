"""Check the line and its weights using exact phases, terminal answers and both releases."""

import json
from math import sqrt
import os
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from . import period as p, population as m


def test_replays():
    for pkg in (p, m):
        assert pkg.render(pkg.experiment()) == pkg.OUTPUT.read_text(encoding="utf-8")


def test_collider_train():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT for both free releases and helper questions")
    for pkg in (p, m):
        assert pkg.experiment(Path(root)) == json.loads(pkg.OUTPUT.read_bytes())


def test_exact_line():
    # Build rational complex gates independently of both numerical implementations.
    eye = sp.eye(8)
    q = sp.I
    gates = []
    for a, b in p.EDGES:
        d = eye[:, a]-eye[:, b]
        gates.append(eye-(1+q)*d*d.T/2)
    assert p.priority() == [28, 27, 31, 19, 20, 3, 1]
    free = report = eye
    for edge in (6, 5, 3, 4, 1, 0, 2):
        free = (gates[edge]*free).expand()
        if edge % 2 == 0:
            report = (gates[edge]*report).expand()
    modes = sp.Matrix([[1]*8, [1, -1, -1, 1, 1, -1, q, -q]]).T
    for u in (free, report):
        assert (u*modes).expand() == modes*sp.diag(1, -q)
    x = sp.Symbol("x")
    poly = free.charpoly(x).as_expr()

    def gcd(a, b):
        return sp.gcd(sp.Poly(a, x, extension=q), sp.Poly(b, x, extension=q)).monic().as_expr()

    assert gcd(poly, sp.diff(poly, x)) == 1
    assert gcd(poly, poly.subs(x, -q*x)) == x-1
    # A different count of complete lists can only bring an additional pair to
    # a quarter turn if its original eigenvalue ratio is a root of unity.
    y = sp.Symbol("y")
    ratios = sp.resultant(poly, poly.subs(x, x*y), x)
    norm = sp.Poly((ratios*ratios.xreplace({q: -q})).expand(), y, domain=sp.QQ)
    assert norm.degree() == 128
    unit = {f.monic().as_expr(): n for f, n in norm.factor_list()[1] if f.is_cyclotomic}
    assert unit == {y-1: 16, y**2+1: 2}
    for name in ("neutral", "negative"):
        layers, actual, both = p.operators(name)
        assert layers == [[6, 1], [5, 0], [3], [4, 2]]
        for a, b in ((actual, free), (both, report)):
            b = np.array(b, complex)
            phase = np.vdot(b, a)/8
            np.testing.assert_allclose(a, phase*b, atol=1e-12, rtol=0)


def test_finite_leakage():
    # Keep Gaussian integer numerators at denominator 2^(7n) before each report.
    # The four disjoint report gates need one extra bit at each seat.
    for offset in (0, 1024):
        total = [[[0, 0] for _ in range(8)] for _ in range(2)]
        v = [(1, 0)]+[(0, 0)]*7
        last = offset + len(p.WEIGHTS)-1

        def gate(i, j):
            a, b = v[i]
            c, d = v[j]
            return a+b+c-d, b-a+c+d

        for n in range(last+1):
            if n >= offset:
                for i, current in enumerate(v):
                    for bank, (a, b) in enumerate((current, gate(i, i ^ 1))):
                        value = (a*a+b*b)*int(p.WEIGHTS[n-offset])
                        value <<= 14*(last-n)+2*(1-bank)
                        total[bank][i][n % 2] += value if n % 4 < 2 else -value
            for key in (6, 5, 3, 4, 1, 0, 2):
                i, j = p.EDGES[key]
                a, b = gate(i, j), gate(j, i)
                v = [(2*x, 2*y) for x, y in v]
                v[i], v[j] = a, b

        denominator = 128**4 << (14*last+2)
        for bank, row in enumerate(total):
            for (a, b), z in zip(row, m.MODE, strict=True):
                target = z*(-1j)**bank
                x = a - int(target.real)*(denominator//64)
                y = b - int(target.imag)*(denominator//64)
                assert (x*x+y*y)*10**12 < 11**2*denominator**2


def test_phase_answers():
    raw = json.loads(p.OUTPUT.read_bytes())
    for key, counts in raw["counts"].items():
        a, b = p.read(counts)
        if key.startswith("changed"):
            assert np.max(abs(a)) < 0.003
            assert np.max(abs(b+1j*a)) > 0.0008
        else:
            assert np.max(abs(a-m.MODE/64)) < 0.00006
            assert np.max(abs(b+1j*m.MODE/64)) < 0.00006
        assert np.isclose(np.sum(a), 0)
    assert p.ERROR/sqrt(2) + 11e-6 < 0.00006
    with pytest.raises(ValueError):
        p.read(counts[:1])


def test_unequal_helper_inputs():
    # A single occupied site has no imaginary coherence. The helper is
    # twice as likely to report it on the second visit as on the first.
    for seat in range(8):
        counts = [int(i == seat)*m.N for i in range(8)]
        for i, j in m.PAIRS:
            counts.extend([(counts[i]+2*counts[j])//4, (counts[j]+2*counts[i])//4])
        a, _ = m.infer(counts)
        expected = np.outer(m.BASIS[seat].conj(), m.BASIS[seat])
        np.testing.assert_allclose(a, expected, rtol=0, atol=1e-14)


def test_mode_weights():
    # Predictions use the actual delivered three columns, with launch labels hidden
    # throughout the release. The reader only receives occupations and helper counts.
    raw = json.loads(m.OUTPUT.read_bytes())
    for route in ("centre", "plus", "minus"):
        v, _ = m.probe.radii.register(route)
        overlap = m.BASIS.conj().T @ v
        target = 0.5 if route == "minus" else 1.5
        exact = np.diag([1, target])/8
        np.testing.assert_allclose(overlap @ m.probe.echo.RHO @ overlap.conj().T,
                                   exact, atol=1e-12, rtol=0)
        for name in ("neutral", "negative"):
            for n in (0, 64):
                counts = raw["counts"][f"{name}_{route}_{n}"]
                a, r = m.infer(counts)
                assert r[0] < target < r[2]
                assert max(abs(r-target)) < 0.008
                np.testing.assert_allclose(a, exact, atol=5e-5, rtol=0)
    with pytest.raises(ValueError):
        m.infer(counts[:-1])
