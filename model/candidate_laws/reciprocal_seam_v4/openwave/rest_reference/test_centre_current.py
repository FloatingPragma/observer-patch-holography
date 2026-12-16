"""Spectral, quadrature and finite one-site checks on the charge-current reader."""

from itertools import product
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import centre_current as c
from .test_branch_ratio import apply


def grid():
    def legendre(t):
        return (231 * t**6 - 315 * t**4 + 105 * t**2 - 5) / 16

    coeff = arb(0)
    for root, k, weight in zip(c.NODES, c.PITCHES, c.COEFF, strict=True):
        t = arb(float(root))
        pad = arb("1e-15")
        assert legendre(t - pad) * legendre(t + pad) < 0
        t += arb(0, pad)
        slope = (1386 * t**5 - 1260 * t**3 + 210 * t) / 16
        w = 2 / ((1 - t * t) * slope**2)
        q = ((1 + t) / 1250).sqrt()
        a = w / (2500 * q)
        coeff += a
        assert abs(a - arb(float(weight))) < arb("1e-13")
        assert abs(q - arb(float(k))) < arb("1e-15")
        yield float(k), q
    assert coeff < arb(".038")
    yield 0, arb(0)
    for sign in (-1, 1):
        yield sign * c.PITCH, arb(sign) / 25


def check_rays(field):
    g = arb.pi() / 4
    d = arb(2 * field + 3) / 36

    def turn(x):
        return (acb_mat([[g, -g], [-g, g + x]]) * acb(0, -1)).exp()

    lower, upper = turn(d), turn(0)
    p = abs(lower[1, 0]) ** 2
    mu = ((lower[0, 0] * lower[1, 1].conjugate()).real + p) / 2
    assert 0 < p < arb(".5") and mu > 0
    assert 1 - 2 * mu**2 + 3 * arb(2).sqrt() * (arb(".5") - p) < arb("1.04").cos()
    for q, pitch in grid():
        angles, vectors = c.b.lines(field, q)
        a, b = [arb(float(v)) for v in angles]
        assert 2 * ((b - a) / 2).sin() > arb(".01")
        assert 0 < a < b < arb(".95")
        if not q:
            assert arb(".908") < a < b < arb(".942")
        for w, z in zip((a, b), vectors.T, strict=True):
            ray = {
                k: acb(complex(val))
                for k, val in zip(
                    product((0, 1), map(int, c.b.OFFSETS)), z, strict=True
                )
            }
            assert abs(sum(abs(u) ** 2 for u in ray.values()) - 1) < arb("1e-12")
            out = apply(ray, lower, upper, arb.pi() + pitch)
            m = acb(0, -w - d).exp()
            err = sum(
                abs(out.get(i, 0) - m * ray.get(i, 0)) ** 2
                for i in out.keys() | ray.keys()
            )
            assert err < arb("1e-20")


def test_projection_and_quadrature():
    with ctx.workprec(128):
        for f in (-1, 0):
            check_rays(f)
        r = arb(".06")
        assert 2 * (arb(".115") / 2).sin() - arb(".064") > arb(".047")
        delta = arb(".5").sqrt() * (r.exp() - 1)
        assert delta < arb(".044")
        assert (
            arb(".064")
            / (arb(".047") - delta)
            * arb(".5").sqrt()
            * r.exp()
            / (1 - delta)
            < 20
        )
        assert (1 + (6 + arb(1) / 6) / 2) / 1250 < r * r
        assert 4 * 20 / r / 1250 / 6**12 / (1 - arb(1) / 6) < arb("6e-10")


def test_current_and_phase_controls():
    data = c.report()
    receipt = json.loads(c.OUT.read_text())
    assert data["holder"] == receipt["holder"] == 1370899719
    assert data["manifest"] == receipt["manifest"]
    np.testing.assert_allclose(
        data["coefficients"], receipt["coefficients"], rtol=0, atol=1e-14
    )
    for row, ref in zip(data["panels"], receipt["panels"], strict=True):
        field = row["field"]
        assert field == ref["field"]
        p = abs(c.b.gates(field)[0][0, 1]) ** 2
        for key in ("prediction", "dephased"):
            assert abs(row[key] - ref[key]) < 1e-11
        assert row["prediction"] < -1.25e-6 and row["dephased"] > 0.00037
        for bank in ("samples", "held"):
            for r, old in zip(row[bank], ref[bank], strict=True):
                for key in r.keys() - {"ports"}:
                    np.testing.assert_allclose(r[key], old[key], rtol=0, atol=1e-10)
                before = np.array(r["before"])
                np.testing.assert_allclose(
                    r["marked"], (1 - 2 * p) * before + p, rtol=0, atol=1e-12
                )
                if bank == "held":
                    current = before - r["after"]
                    assert current[0] * r["q"] < 0 < current[1] * r["q"]
                    actual = 2 * np.subtract(r["actual_two"], r["actual_one"])
                    np.testing.assert_allclose(current, actual, rtol=0, atol=1e-11)
                    assert abs(row["prediction"] - r["centre"]) < 1e-10
                    for port, saved in zip(r["ports"], old["ports"], strict=True):
                        for name in port:
                            np.testing.assert_allclose(
                                port[name], saved[name], rtol=0, atol=1e-10
                            )
                        z = (
                            np.array(port["rates"])
                            * np.array(port["norms"])
                            @ c.b.Z.conj()
                            / 4
                        )
                        assert min(abs(z)) > 0.14
        plus, minus = row["held"]
        np.testing.assert_allclose(plus["before"], minus["after"], rtol=0, atol=1e-11)
