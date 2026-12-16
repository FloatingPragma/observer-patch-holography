"""Sharp and coherent starts, sign histories and certified one-visit gaps."""

import json

from flint import arb, ctx
import numpy as np
import pytest

from ...runner import check
from . import ties as t


def near(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-12)


def test_supplied_sign_on_every_odd_input():
    check(t.report(), json.loads(t.OUT.read_text()))
    assert len(t.ODD) == 20
    for a, b in t.ODD:
        for e in (-4, 0, 3):
            words, swap = t.orbit(a, b, e)
            eye = np.eye(2)
            extra = np.diag([int(t.LOAD[x] > t.LOAD[y]) for x, y, _ in words])
            signs = [(eye + sign * swap) / 2 for sign in (1, -1)]
            electric = np.diag([f**2 / 108 for _, _, f in words])
            j = t.CHARGE_THIRDS[b] - t.CHARGE_THIRDS[a]
            for i, p in enumerate(signs):
                near(p @ p, p)
                near(signs[1 - i] @ p, 0)
                near(p @ extra @ p, p / 2)
                near(p @ extra @ signs[1 - i] @ extra @ p, p / 4)
                near(p[0, 0], 0.5)
                near((p @ electric @ p)[0, 0] * 2 - e**2 / 108, j * (2 * e + j) / 216)
            # The unread operation on all four matrix units.
            for x in np.eye(4).reshape(4, 2, 2):
                near(sum(p @ x @ p for p in signs), (x + swap @ x @ swap) / 2)


def test_free_and_interrupted():
    g = t.RATE
    for a, b in t.ODD:
        if t.DOUBLE in (a, b):
            with pytest.raises(ValueError, match="vacancies and singles"):
                t.free(a, b, 0)
            continue
        for e in range(-5, 6):
            j = t.CHARGE_THIRDS[b] - t.CHARGE_THIRDS[a]
            d = j * (2 * e + j) / 216
            w = np.hypot(d, g)
            p = (g * np.sin(w) / w) ** 2
            near(t.free(a, b, e), [p, 0.5 - d * p / g, (g * np.sin(2 * w) / w) ** 2])
            pair = t.Sector(((0, 16),), {0: a, 16: b}, (e,))
            for sign in (-1, 1):
                launch = np.array([1, sign]) / np.sqrt(2)
                v = pair.evolve(1, launch)
                near(abs(v[1]) ** 2, 0.5 - sign * d * p / g)
                near(abs(v[0] - sign * v[1]) ** 2 / 2, d**2 * p / g**2)
            prices = pair.work(pair.evolve(1), (0,))
            near(prices["field"] - e**2 / 18, 12 * d * p)
            near(prices["total"], e**2 / 18 + 6 * g)


def test_sharp_minima():
    with ctx.workprec(128):
        g = arb.pi() / 4
        for j, gap, joint in [
            (1, "0.00000372833467729854", "0.002947291783816825"),
            (3, "0.00003355421879347813", "0.008841347914018344"),
        ]:
            d = arb(j) / 216
            w = (g * g + d * d).sqrt()
            p = (g * w.sin() / w) ** 2
            assert w < arb.pi() and p > arb(1) / 16
            assert abs(arb(1) / 2 - p - arb(gap)) < arb("1e-18")
            assert abs(d * p / g - arb(joint)) < arb("1e-18")
            assert arb(1) / 2 - p < d * p / g < 3 * d / (2 * (g + 3 * d))
