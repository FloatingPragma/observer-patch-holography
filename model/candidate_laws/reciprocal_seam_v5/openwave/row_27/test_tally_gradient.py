"""Check the native fair releases, ordered sampling and the two-station limit."""

import json
from math import cos, exp, pi, sin, sqrt, tan

from ... import dynamics as law
from . import relay_lapse
from . import tally_gradient as t


def test_admission_only_control():
    relay_lapse.test_lapse()
    relay_lapse.test_marks()


def test_ordered_records():
    choices = {(word, (0,)) for word in ((4, 0), (0, 4))}
    for word, links in choices:
        record = law.release(law.launch(word, links), ((0, 1),), 1)
        rates = law.distribution(record)
        assert set(rates) == choices and all(
            abs(p - 0.5) < 1e-13 for p in rates.values()
        )
    data = json.loads(t.OUT.read_bytes())
    assert data == t.report()
    x = 24
    assert 12 * exp(-x) < 5e-10
    for row in data["banks"]:
        q = row["q_ticket"] / t.UNIT
        r = 2 * row["positive_ticket"] / t.UNIT - 1
        assert 0 < row["both"] < t.N < row["ticks"] < row["offers"]
        target = {"ticks": sqrt(q), "signed": sqrt(q) * r, "raw": q * r}
        for key, mean in target.items():
            error = 2 * (2 * sqrt(x / t.N) + x / t.N) * t.N / (q * row["offers"])
            assert abs(t.rate(row, key) - mean) < error < 0.01
    a, b = data["banks"]
    assert t.rate(b, "signed") - t.rate(a, "signed") > 0.02
    assert t.rate(a, "raw") - t.rate(b, "raw") > 0.02
    assert 0.1111 < t.gradient(data, "signed") < 0.1112
    assert -0.2229 < t.gradient(data, "raw") < -0.2228


def test_gradient_refinement():
    x = pi / 3
    r, n = sin(x), cos(x)
    m = sin(pi / 24) / (pi / 24)
    target = -m / (r * n * n) - (r / n) ** 2 * t.program(x)
    last = 1
    for p in range(7):
        d = pi / (24 * 2**p)
        a, b = x - d, x + d
        slope = tan(x) * (t.program(b) - t.program(a)) / (2 * tan(d))
        err = abs(slope - target)
        assert err < last / 3
        last = err
    assert last < 0.0001
