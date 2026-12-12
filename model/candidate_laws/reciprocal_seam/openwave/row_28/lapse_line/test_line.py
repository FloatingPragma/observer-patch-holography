"""Independent trigger, transfer and stationary control tests."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import permutations
import json
from math import acosh, cosh, log, sinh, sqrt

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.lapse_line import (
    controls,
    read,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.central_capacity import (
    measure as base,
)


def panel():
    return json.loads(read.OUT.read_bytes())


def test_leading_powers():
    # On distinct ports the first nonzero polynomial response has coefficient
    # (-1/9)**n times the nth power of the unweighted circulation operator.
    data = panel()
    _, _, _, edges, c, _, _ = base.survey(json.loads(base.RAW.read_bytes()))
    ports = sp.Matrix(
        [
            [int(e == base.edge(a, b)) * (1 if a < b else -1) for e in edges]
            for a, b in read.PORTS.values()
        ]
    )
    step = -c * c.T / 9
    powers = [ports * step**n * ports.T for n in range(4)]
    for (p, q), rows in data["pairs"].items():
        i, j = (list(read.PORTS).index(x) for x in (p, q))
        n = next(k for k, a in enumerate(powers) if a[i, j] != 0)
        assert read.report(rows) == n
        expect = powers[n][i, j] * 3 * read.UNIT
        for wait in [0, read.WAIT]:
            for signal in rows["forward" + str(wait)].values():
                r, s = signal[-1]
                assert abs(r - s - expect) <= 1


def test_missing_reply_and_extra_delay():
    row = panel()["pairs"]["BR"]
    for missing in [True, False]:
        probe = deepcopy(row)
        for polarity in ("forward8", "reverse_charge8"):
            p = probe[polarity]["reply"]
            if missing:
                p[-1] = p[-2]
            else:
                p.insert(-1, p[-2])
        with pytest.raises(ValueError):
            read.report(probe)


def test_count_only_and_held_failure():
    data = panel()
    assert read.analyze(data) == data["analysis"]
    answers = controls.run()
    assert answers == json.loads((controls.HERE / "controls.json").read_bytes())
    c = answers["line"]
    assert c["rate_times_gap"][0] < log(2) < c["rate_times_gap"][1]
    d = answers["clock_change"]
    assert d["forecast_F_L"] == c["forecast_F_L"]
    assert d["read_F_L"][1] < d["forecast_F_L"][0]
    # Changing a pulse spacing cannot change prior hand counts.
    original = {k: x["hand"] for k, x in data["pairs"].items()}
    altered = deepcopy(original)
    altered["BA"]["remote_wait"][-1] = [0, 0]
    with pytest.raises(ValueError):
        read.infer(altered)


def test_off_axis_flat_acceleration():
    # Rindler half-space: semicircle of radius 1/k centered on the boundary.
    for k in [0.03, log(2), 2]:
        f = {x: cosh(k * x) for x in (-1, 0, 1, 2)}
        z = {x: 1 / (k * f[x]) for x in f}
        y = {x: z[x] * sinh(k * x) for x in f}
        assert read.held(f[-1], f[1]) == pytest.approx((cosh(k), f[2]))
        for i, j in permutations(f, 2):
            chord2 = (y[i] - y[j]) ** 2 + (z[i] - z[j]) ** 2
            assert acosh(1 + chord2 / (2 * z[i] * z[j])) / k == pytest.approx(
                abs(i - j)
            )


def test_genuine_transverse_control():
    # A fifth geodesic direction perpendicular at B cannot give these boxes.
    cert = read.angular_certificate()
    assert Q(cert["midpoint_conflict"]) > 0
    assert Q(cert["upper_one_plus_cos_at_RBA_and_RBE"]) < Q(1, 10)
    assert Q(cert["lower_one_minus_cos_at_ABE"]) > Q(2, 5)
    for k in (0, 0.02, 0.5, log(2)):
        real = acosh(cosh(k) ** 2) / k if k else sqrt(2)
        assert 1.01 < real < 1.98
