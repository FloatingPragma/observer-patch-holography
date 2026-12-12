"""Two quadratures recover the signed phases even in the presence of phase wraps."""

import cmath
from itertools import product
import json
from math import pi
from pathlib import Path

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_13.free_interaction import (
    measure as p,
)


def pointer(angle, visibility):
    z = visibility * cmath.exp(1j * angle)
    # Translate into the detector's two plus frequencies and back.
    x, y = (1 + z.real) / 2, (1 + z.imag) / 2
    return complex(2 * x - 1, 2 * y - 1)


def unwrap(values, waits):
    last = 0
    for z, n in zip(values, waits, strict=True):
        angle = cmath.phase(z)
        angle += 2 * pi * round((n * last - angle) / (2 * pi))
        last = angle / n
    return last


def record():
    return json.loads((Path(__file__).parent / "result.json").read_text())


@pytest.mark.parametrize(
    "name,route", product(("neutral", "positive"), ("launch", "together", "apart"))
)
def test_unknown_local_rates_and_offset(name, route):
    obj = record()
    result = obj[name][route]
    data, _, _, m, prior, _ = p.b.setup(False)
    s = prior[name]["start"] if route == "launch" else prior[name][route]["end"]
    unit = obj["unit"]
    assert result["phase_error_pp12"] / unit + 0.00005 < 0.0001
    for r in result["records"]:

        def rate(i):
            q = data[name]["rows"][i]["q"]
            extra = sum((j % 13 + 1) ** 2 * x + j * x * x / 31 for j, x in enumerate(q))
            return extra - sum(
                m.exact[a, b] * q[u] * q[v]
                for u, a in enumerate(s)
                for v, b in enumerate(s)
            ) / (108 * m.den)

        first, second, third, fourth = map(rate, r["words"])
        for sign in [-1, 1]:

            def reading(n):
                noise = sign * 0.0001 * (1 if n else -1)
                x = pointer(n * (first - third) + 2.1 + noise, 0.99)
                y = pointer(n * (second - fourth) - 2.4 - noise, 0.993)
                return x * y.conjugate()

            waits = obj["waits"]
            slope = unwrap([reading(n) / reading(0) for n in waits], waits)
            assert abs(-slope * 54 / r["scale"] - r["mixed_pp12"] / unit) < 1e-7


def test_dephase_and_inventory():
    assert abs(pointer(2, 0)) == 0
    assert p.supports() == {"single_inputs": 45, "strict_changes": [[-3, 0], [0, 3]]}
    assert record() == p.compute()
