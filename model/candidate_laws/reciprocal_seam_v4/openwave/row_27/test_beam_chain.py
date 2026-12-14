"""Check the 12 physical directions and the optical inequalities independently."""

from fractions import Fraction as Q
from itertools import permutations
from math import isqrt
import json

import numpy as np

from . import beam_chain as m
from ..row_26 import live_prompt
from ...runner import check


DATA = json.loads(m.OUT.read_bytes())


def test_forward_and_earliest_arrival():
    check(m.read(), DATA)
    states, (a, b) = m.s.inputs()
    expected = json.loads(live_prompt.OUT.read_text())
    for k, name in enumerate(m.NAMES):
        rates = np.array(DATA["cases"][name]["blank_tag"]) / m.UNIT
        c = 1.5 * (rates[:, :, 1] - rates[:, :, 0])
        assert np.max(abs(np.diff(np.diag(c, k=2)))) < 2e-12
        if k != 1:
            for row in expected["comparisons"]:
                assert (
                    abs(
                        c[row["sender"], row["receiver"]]
                        - row["launch_before_contact"][k // 2] / expected["unit"]
                    )
                    < 3e-12
                )
        else:
            # Held mixture, no separate fit to the third table.
            pred = sum(
                w * np.array(DATA["cases"][n]["blank_tag"])
                for w, n in ((0.99, "reference"), (0.01, "uniform"))
            )
            np.testing.assert_allclose(rates, pred / m.UNIT, rtol=0, atol=1.1e-12)
    # Directly run the four lengths both ways. Keep disjoint visits.
    for i, step in ((0, 1), (4, -1)):
        rho = states["reference"]
        if i == 4:
            rho = a @ rho @ a.conj().T
        rows = m.e.ROWS[i]
        env = sum(rho[np.ix_(row, row)] for row in rows)
        ids = np.argsort(rows.ravel())
        hits = np.zeros((5, 5))
        for ray in m.e.v.settings():
            trial = np.kron(ray - np.eye(3) / 3, env)[np.ix_(ids, ids)]
            for n, g in enumerate((a, b, a, b) if i == 0 else (b, a, b, a), 1):
                trial = g @ trial @ g.conj().T
                for j in range(5):
                    pick = m.e.ROWS[j].ravel()
                    marginal = np.trace(
                        trial[np.ix_(pick, pick)].reshape(3, 81, 3, 81),
                        axis1=1,
                        axis2=3,
                    )
                    hits[n, j] += np.vdot(ray, marginal).real / 8
        for n in range(1, 5):
            j = i + n * step
            assert max(abs(hits[:n, j])) < 1e-12
            x, y = DATA["cases"]["reference"]["blank_tag"][i][j]
            assert abs(hits[n, j] - 1.5 * (y - x) / m.UNIT) < 2e-12


def ratio_enclosure(name, quad, epsilon, reference=False):
    # Exact bounds for fourth powers, then round fourth roots outwards.
    def c(key, i, j, sign):
        x, y = DATA["cases"][key]["blank_tag"][i][j]
        return Q(3 * (y - x), 2 * m.UNIT) + sign * epsilon

    def power(i, j, s):
        t = 1
        for u, v in ((i, j), (j, i)):
            if reference:
                t *= c("reference", u, v, s)
            t /= c(name, u, v, -s)
        return t

    def root(x, sign):
        scale = 10**10
        k = isqrt(isqrt(int(x * scale**4)))
        return Q(k + int(sign > 0), scale)

    a, b, i, j = quad
    return [
        (
            root(
                power(a, b, s) * power(i, j, s) / power(a, i, -s) / power(b, j, -s), s
            ),
            root(
                power(a, j, s) * power(b, i, s) / power(a, i, -s) / power(b, j, -s), s
            ),
        )
        for s in (-1, 1)
    ]


def test_distance_and_relative_errors():
    for name in m.NAMES:
        bound = [sum(ratio_enclosure(name, q, Q("0.00030000001"))[0]) for q in m.QUADS]
        assert min(bound) > Q("1.184")
        if name == "reference":
            assert bound[1] > Q("2.30")
            continue
        (x, y), (u, v) = ratio_enclosure(name, m.SUB, Q("0.00003000001"), True)
        assert 0 < y <= v < 1 < x <= u
        if name == "one_percent":
            assert u < Q("1.0071") and v < Q(".97966") and v * u**2 < 1
            assert (1 - v) / (u - v) > Q(".74") and (1 - y) / (x - y) < Q(".86")
        else:
            assert x > Q("1.6078") and y > Q(".551") and y * x**2 > 1
            assert (1 - v) / (u - v) > Q(".421") and (1 - y) / (x - y) < Q(".425")
    # The endpoint intersection bounds the intermediate geometric sum.
    z = Q("1.0071") * Q(".425") + Q(".97966") * Q(".575")
    assert z == Q(".991322")
    assert z * z * (Q("1.3") + 1) ** 2 < 4 * Q("1.3")


def test_unknown_station_order():
    # Any order on five induces one of these 24 orders on the first four.
    for name in m.NAMES:
        for order in permutations(range(4)):
            low, _ = ratio_enclosure(name, order, Q("0.00030000001"))
            assert sum(low) > Q("1.253")
    # With pair corrections held across preparations and one common order,
    # the changing denominator must be intermediate between the two others.
    for order in permutations(m.SUB):
        a, _, c, _ = order
        for name in ("one_percent", "uniform"):
            (x, y), (u, v) = ratio_enclosure(name, order, Q("0.00003000001"), True)
            if {a, c} in ({0, 3}, {1, 4}):
                assert (u < 1 < y) or (v < 1 < x)
            else:
                assert max(u, v) < 1 or min(x, y) > 1


def test_positive_controls():
    x = np.array([0.0, 0.3, 0.8, 1.4, 2.0])
    gap = abs(x[:, None] - x)
    for d in (gap, np.sin(gap), np.sinh(gap)):
        c = np.arange(1, 6)[:, None] * np.arange(6, 11)[None, :] / (d + np.eye(5)) ** 2
        measured = m.distances(c)
        assert (
            max(abs(sum(m.parts(measured, measured, q)) - 1) for q in m.QUADS) < 2e-14
        )
    # Independent scalar Jacobi equations at opposite constant curvatures.
    # Their two transverse gains give a strict regular inequality.
    shear = np.sqrt(np.sin(gap) * np.sinh(gap))
    assert all(sum(m.parts(shear, shear, q)) < 1 - 1e-5 for q in m.QUADS)
