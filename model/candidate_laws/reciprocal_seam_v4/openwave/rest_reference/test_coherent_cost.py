"""Check the one-visit inference, held visit and arbitrary initial phase."""

import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import coherent_cost as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def covers(span, x):
    return span[0] <= x <= span[1]


def test_counts_and_independent_second_visit():
    check(m.read(), DATA)
    assert DATA["integer_floor"] > 1.57091912
    g = pi / 4
    for c in DATA["cases"]:
        d = (2 * c["f"] + 3) / 72
        w = hypot(g, d)
        fit = c["inferred"]
        assert c["mean_difference"] == pytest.approx(g)
        for k, x in dict(
            exchange=g,
            detuning=d,
            unmarked=w + g,
            marked=w,
            gap=2 * w,
            LU=w - d,
            UL=w + d,
        ).items():
            assert covers(fit[k], x)
        for n, bank in enumerate((c["first"], c["second"]), 1):
            p = (g * sin(n * w) / w) ** 2
            for k, x in dict(
                flip=p, marked=0.5, unmarked=0.5 + d * p / g, opposite=0.5 - d * p / g
            ).items():
                assert covers(m.bounds(bank[k]), x)
            assert (
                m.bounds(bank["opposite"])[1]
                < 0.499
                < 0.501
                < m.bounds(bank["unmarked"])[0]
            )
        for k, b in (("predicted_flip", "flip"), ("predicted_lower_V", "unmarked")):
            assert all(covers(fit[k], x) for x in m.bounds(c["second"][b]))
        assert c["minus_exchange"]["unmarked"][0] > 0.9924
        assert c["minus_exchange"]["opposite"][1] < -0.9939


def test_mixed_sign_and_population():
    for f in (0, -3, 70):
        s, _ = m.prepare(DATA["owners"], f)
        v = np.array([1, 2 + 3j]) / np.sqrt(14)
        p, q, a = [], [], []
        for n in (1, 2):
            flip = abs(s.evolve(n)[1]) ** 2
            p.append([flip] * 2)
            q.append([abs(s.evolve(n, v)[1]) ** 2] * 2)
            a.append([flip * abs(v[0]) ** 2 + (1 - flip) * abs(v[1]) ** 2] * 2)
        r = (2 * f + 3) / (72 * pi / 4)
        assert covers(m.odd_contrast(p, q, a, r), -2 / 7)


def test_mirrored_detuning_and_initial_sign():
    a, b = [m.prepare(DATA["owners"], f) for f in (0, -3)]
    for n in (0, 1, 2, 7):
        assert abs(a[0].evolve(n, a[1])[1]) == pytest.approx(
            abs(b[0].evolve(n, abs(b[1]))[1])
        )
    with pytest.raises(ValueError):
        m.infer([0, m.N], [m.N, 0])
    with pytest.raises(ValueError):
        m.bounds([1, 2])
