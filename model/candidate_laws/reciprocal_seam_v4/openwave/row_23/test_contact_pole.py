"""An open-boundary certificate for the proposed reflection roots."""

import json

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import contact_pole as p


def certify(field):
    g = arb.pi() / 4
    d = arb(2 * field + 3) / 36
    lower = (acb_mat([[g, -g], [-g, g + d]]) * acb(0, -1)).exp()
    upper = (acb_mat([[g, -g], [-g, g]]) * acb(0, -1)).exp()
    hop = abs(lower[0, 1]) ** 2
    mu = ((lower[0, 0] * lower[1, 1].conjugate()).real + hop) / 2
    # Rank-two exterior bound from branch_ratio, including changed pitch.
    assert 0 < hop < arb(".5") and mu > 0
    motion = hop.sqrt() / 2000
    assert (
        1 - 2 * mu**2 + 3 * arb(2).sqrt() * (arb(".5") - hop) + motion
        < arb(".98").cos()
    )
    angles = []
    gates = p.calibration(field)
    for sign in (-1, 1):
        omega, _, trial = p.pole(gates, sign)
        angles.append(arb(float(omega)))
        rho = sign * acb(0, -(angles[-1] + d) / 2).exp()
        v = {key: acb(complex(x)) for key, x in trial.items()}
        n = sum(abs(x) ** 2 for x in v.values())
        out = {}
        # Even layer followed by reflection, retaining every exit. An odd
        # lower moves to the preceding cell upon reflection, hence the sign.
        for (i, r), x in v.items():
            j = i + r
            for a in (0, 1):
                for b in (j, j ^ 1):
                    if a == b:
                        continue
                    amp = ((-1) ** a) * lower[a, i] * x
                    if j != 1 - i:
                        amp *= upper[b % 2, j % 2]
                    key = (a, a - b)
                    out[key] = out.get(key, 0) + amp
        error = sum(
            abs(out.get(k, 0) - rho * v.get(k, 0)) ** 2 for k in out.keys() | v.keys()
        )
        assert error < n / 10**22
        assert abs(v[0, -1]) ** 2 / n > arb(".1025")
        for s in (-1, 1):
            front = lower[0, 0] * v[0, 1] + lower[0, 1] * v[1, -1]
            weight = abs(v[0, -1] + s * acb(0, arb.pi() / 6).exp() * front) ** 2 / (
                2 * n
            )
            if sign == s:
                assert weight > arb(".20505")
            else:
                assert weight < arb(".000124")
    eps = motion + arb("2e-11")
    assert arb(".9") < angles[0] < angles[1] < arb(".95")
    gap = 2 * ((angles[1] - angles[0]) / 2).sin()
    assert gap > arb(".0105")
    assert eps / (gap - eps) < arb(".035")
    assert (arb(".20505").sqrt() - arb(".035")) ** 2 > arb(".17")
    assert (arb(".000124").sqrt() + arb(".035")) ** 2 < arb(".0022")
    assert arb(".17") / 2000 / arb.pi() > arb(".000027")


def test_reflected_response():
    with ctx.workprec(128):
        for f in (-1, 0):
            certify(f)


def test_held_rates_and_beat():
    def check(a, b):
        if isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                check(x, y)
        elif isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                check(a[key], b[key])
        elif isinstance(a, float):
            assert abs(a - b) < 1e-10
        else:
            assert a == b

    data = p.report()
    check(data, json.loads(p.OUT.read_text()))
    for row in data["panels"]:
        assert abs(row["held_gap"] - row["gap"]) < 1e-10
        for arm in row["launch"]:
            assert abs(arm["forecast"] - arm["rates"][3][0]) < 1e-12
        minus, plus = (np.array(x["rates"]) for x in row["launch"])
        np.testing.assert_allclose(minus[:3], plus[:3], rtol=0, atol=1e-12)
        assert min(plus[-1] - minus[-1]) > 0.11
        assert abs(np.diff(plus[-1] - minus[-1])[0]) < 1e-12
