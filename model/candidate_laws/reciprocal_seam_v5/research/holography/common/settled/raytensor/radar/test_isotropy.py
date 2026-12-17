"""Independent rank, removal, calibration and central-redshift checks."""

from itertools import combinations

import pytest
import sympy as s

from ..matter import test_vacuum as vacuum
from . import isotropy as i


def observe(curvature, rates):
    return {
        (j, d): rates[j] * (i.rows()[j, d] * curvature)[0]
        for j, labels in i.DESIGN.items()
        for d in labels
    }


def test_independent_rank():
    assert i.BIANCHI == vacuum.BIANCHI
    assert i.BIANCHI * i.ROUND == s.zeros(1, 1)
    full4 = i.BIANCHI
    for j in i.DESIGN:
        directions = s.Matrix.vstack(*(i.rows()[j, k] for k in i.DESIGN[0]))
        assert directions == -vacuum.clocks(j)
        if j != 9:
            full4 = full4.col_join(directions)
    assert full4.rank() == 19
    assert i.matrix(True).rank() == 21
    assert i.matrix(True).det() == -s.Rational(8658059625, 144627327488)
    assert i.row_norm(i.matrix(True).inv()[:, 2:]) == s.Rational(71111467, 1876800)
    assert i.report()["anisotropy_rank_including_cyclic"] == [6, 11, 15, 18, 20]


def test_arbitrary_clock_scales_and_error():
    # Include nonzero off-diagonal components and mixed timelike/spatial planes.
    coeff = s.Matrix([s.Rational(j - 9, 10000) for j in range(21)])
    coeff[i.KEYS.index((0, 5))] -= (i.BIANCHI * coeff)[0]
    assert i.BIANCHI * coeff == s.zeros(1, 1)
    rates = dict(
        zip(i.DESIGN, [3, 29, s.Rational(3, 20), 2, s.Rational(7, 13)], strict=True)
    )
    tensor = i.ROUND + coeff
    data = observe(tensor, rates)
    outcome, ratios = i.decode(data)
    assert outcome == rates[0] * tensor
    assert all(rates[0] * ratios[j] == rates[j] for j in i.DESIGN)
    residual = max(
        abs(data[j, k] / data[j, labels[0]] - 1)
        for j, labels in i.DESIGN.items()
        for k in labels
    )
    error = max(abs(x) for x in outcome / data[0, "X"] - i.ROUND)
    assert 0 < error < s.Rational(71111467, 1876800) * residual * (1 + residual)
    data[4, "Y"] *= -1
    with pytest.raises(ValueError, match="sign"):
        i.decode(data)
    data[0, "Y"] = 0
    with pytest.raises(ValueError, match="Vanishing"):
        i.decode(data)


def test_each_omission_can_hide_curvature():
    # Every deletion admits a non-round algebraic tensor reproducing exactly
    # the 23 remaining positive records with adjusted clock scales.
    for omit in observe(i.ROUND, dict.fromkeys(i.DESIGN, 1)):
        kept = {
            j: [d for d in names if (j, d) != omit] for j, names in i.DESIGN.items()
        }
        conditions = [i.BIANCHI, i.rows()[0, kept[0][0]]]
        for j, names in kept.items():
            conditions.extend(i.rows()[j, d] - i.rows()[j, names[0]] for d in names[1:])
        (hidden,) = s.Matrix.vstack(*conditions).nullspace()
        responses = observe(hidden, dict.fromkeys(i.DESIGN, 1))
        size = max(abs(x) for x in responses.values())
        assert size > 0
        alt = i.ROUND + hidden / (2 * size)
        assert i.BIANCHI * alt == s.zeros(1, 1)
        assert alt != i.ROUND
        rates = {j: 1 / (i.rows()[j, names[0]] * alt)[0] for j, names in kept.items()}
        assert min(rates.values()) > 0
        reports = observe(alt, rates)
        assert {name for name, z in reports.items() if z != 1} == {omit}


def test_central_radial_counterfamily():
    h = s.symbols("h", positive=True)
    c, l = s.symbols("c l", real=True)
    lapse = s.sech(h * l)
    radius = s.tanh(h * l) / h + c * h**2 * l**3

    def deriv(q):
        return s.diff(q, l) / lapse

    # d/dchi means proper radial differentiation. At the regular pole
    # curvature limits use only N'' and the cubic of the areal radius.
    assert s.simplify(deriv(deriv(lapse)) / lapse) == -(h**2)
    assert [deriv(radius).subs(l, 0), deriv(deriv(radius)).subs(l, 0)] == [1, 0]
    space = -deriv(deriv(deriv(radius))).subs(l, 0)
    assert s.expand(space - (1 - 6 * c) * h**2) == 0
    tensor = h**2 * i.ROUND
    for key, (a, b) in enumerate(combinations(range(4), 2)):
        if a and b:
            tensor[i.KEYS.index((key, key))] = space
    assert i.BIANCHI * tensor == s.zeros(1, 1)
    trace = sum(
        i.ETA[j, j] * (vacuum.ricci(e, e) * tensor)[0]
        for j, e in enumerate(vacuum.BASIS)
    )
    assert s.expand(trace - (12 - 36 * c) * h**2) == 0
    obs = observe(tensor, dict.fromkeys(i.DESIGN, 1))
    assert all(obs[0, j] == h**2 for j in i.DESIGN[0])
    assert s.simplify(obs[1, "Y"] / obs[1, "X"] - 1 - 27 * c / 8) == 0
    assert trace.subs(c, s.Rational(1, 3)) == 0


def test_mutual_registration_by_unsigned_speeds():
    normals = {j: s.Matrix(i.panel.settings()[j].normal) for j in i.DESIGN}
    basis = s.Matrix.hstack(*(normals[j] for j in (0, 1, 4, 8)))
    assert basis.det() != 0
    axes = s.eye(4)

    def factor(a, b):
        gamma = -(a.T * i.ETA * b)[0]
        m = (gamma + s.sqrt(gamma**2 - 1)) ** 2
        return s.simplify((m + 1) ** 2 / (4 * m))

    for j in i.DESIGN:
        n = normals[j]
        if j:
            w = n[1:, :]
            ray = w / s.sqrt(w.dot(w))
            parallel = s.Matrix([0, *ray])
            boosted = s.Matrix([s.sqrt(w.dot(w)), *(n[0] * ray)])
            W = i.ETA
            assert (boosted.T * W * boosted)[0] == 1 and (n.T * W * boosted)[0] == 0
            assert (
                n * boosted.T - boosted * n.T
                == axes[:, 0] * parallel.T - parallel * axes[:, 0].T
            )
            assert factor(n, axes[:, 0]) == n[0] ** 2
        # A unit future probe's four inner products recover its components.
        inner = s.Matrix([s.sqrt(factor(n, basis[:, k])) for k in range(4)])
        assert -(basis.T * i.ETA).inv() * inner == n
