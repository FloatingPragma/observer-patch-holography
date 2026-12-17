"""Check the rotation sign, hidden phase control and interval bounds on raw records."""

import json
from math import pi

import numpy as np
import pytest
from flint import arb, ctx
from scipy.linalg import expm

from . import rotation as r

X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
CENTRES = {
    "free": ["0.78539817", "0", "0.04166666"],
    "flip": ["0", "-1.08463229", "-1.08376094"],
}


def matrix(t):
    return np.array(
        [
            [(t.conj().T @ u @ t @ v).trace().real / 2 for v in (X, Y, Z)]
            for u in (X, Y, Z)
        ]
    )


def test_inverse_and_controls():
    data = json.loads(r.INPUT.read_bytes())
    got = r.report()
    saved = json.loads(r.OUT.read_bytes())
    assert got["homes"] == saved["homes"] == [1557806850, 1557806862]
    assert got["manifest"] == saved["manifest"]
    assert got["error_per_rate"] == saved["error_per_rate"] == 1e-5
    for a, b in zip(data["free"], data["flip"], strict=True):
        assert a[:2] == b[:2]
    for arm, centre in CENTRES.items():
        for key, value in got[arm].items():
            np.testing.assert_allclose(value, saved[arm][key], rtol=0, atol=1e-12)
        model = expm(1j * (pi * X / 4 + Z / 24))
        if arm == "flip":
            model = model @ Z
        np.testing.assert_allclose(
            got[arm]["rotation"], matrix(model), atol=1e-7, rtol=0
        )
        h = got[arm]["generator"]
        np.testing.assert_allclose(h, list(map(float, centre)), atol=1e-8, rtol=0)
        turn = expm(1j * (h[0] * X + h[1] * Y + h[2] * Z))
        np.testing.assert_allclose(
            matrix(turn), got[arm]["rotation"], atol=1e-13, rtol=0
        )
    assert got["flip"]["angle"] - got["free"]["angle"] > 1.49
    # Recording which input destroys both interference contrasts.
    for row in data["free"][1:]:
        row[2:] = [sum(row[:2]) / 2] * 4
    with pytest.raises(ValueError, match="overlap"):
        r.recover(data["free"], data["unit"], 1e-5)


def centre_rows(h):
    w = sum(u**2 for u in h).sqrt()
    x, y, z = [u / w for u in h]
    c, s = (2 * w).cos(), (2 * w).sin()
    return (c + (1 - c) * x * x, (1 - c) * x * y + s * z, (1 - c) * x * z - s * y), (
        (1 - c) * x * z + s * y,
        (1 - c) * y * z - s * x,
        c + (1 - c) * z * z,
    )


def test_rate_enclosures():
    data = json.loads(r.INPUT.read_bytes())
    with ctx.workprec(128):
        eps = arb("1e-5")
        two = arb(2).sqrt()
        bound = arb(".00391")
        for arm, centre in CENTRES.items():
            (a, b), o, _, odd, high = (
                [arb(n) / data["unit"] for n in row] for row in data[arm]
            )
            x, y = o[3] - o[2], o[4] - o[5]
            c = (x * x + y * y).sqrt()
            assert c > 2 * two * eps and a > eps and b > eps
            h = list(map(arb, centre))
            for d, target in zip((odd, high), centre_rows(h), strict=True):
                u, v = d[2] - d[3], d[5] - d[4]
                ma, mb = d[0] / a, d[1] / b
                raw = [-(u * x + v * y) / c**2, (v * x - u * y) / c**2, mb - ma]
                offset = sum(
                    (l - rhs) ** 2 for l, rhs in zip(raw, target, strict=True)
                ).sqrt()
                assert offset < arb(".000001")
                twice_m = (u * u + v * v).sqrt() / c
                planar = 2 * two * eps * (1 + twice_m) / (c - 2 * two * eps)
                third = eps * ((1 + ma) / (a - eps) + (1 + mb) / (b - eps))
                assert offset + (planar**2 + third**2).sqrt() < bound
            angle = 2 * sum(v * v for v in h).sqrt()
            delta = 2 * (bound / two).asin()
            assert delta < arb(".00554") and angle + delta < arb.pi()
            assert arb.pi() * delta / 4 < arb(".00436")


def test_transfer_to_distinct_world_pair():
    predicted = r.report()
    measurements = json.loads(
        (r.INPUT.parent.parent / "action" / "polarization.json").read_bytes()
    )
    assert predicted["manifest"] == measurements["manifest"]
    assert set(predicted["homes"]).isdisjoint(measurements["homes"])
    bank = measurements["blocks"][0]
    for arm in ("free", "flip"):
        rot = np.array(predicted[arm]["rotation"])
        for n, key in ((1, "first"), (2, "second")):
            zrow = np.linalg.matrix_power(rot, n)[2]
            sharp, strict = (1 - zrow[2]) / 2, (1 + zrow[0]) / 2
            p, a = bank[key]
            if arm == "free":
                assert abs(sharp - p) < 1e-7 and abs(strict - a) < 1e-7
            elif n == 1:
                assert abs(sharp - p) < 1e-7 and abs(strict - a) > 0.053
            else:
                assert abs(sharp - p) > 0.99
