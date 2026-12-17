"""Full two-path experiment and independent short-time and frequency checks."""

import json
from math import comb, pi

import numpy as np
from scipy.integrate import quad

from . import guide_meter as m
from . import guide_wien as g


def read():
    return json.loads((g.HERE / "guide_meter.json").read_text())


def advance(v):
    for off in (0, 1):
        a = v[off : len(v) - off : 2]
        b = v[off + 1 : len(v) - off : 2]
        odd = (a - b) * (0.5 + 0.5j)
        a -= odd
        b += odd


def profiles(n, changed):
    v = np.zeros((4 * n + 8, 2), complex)
    v[2 * n + 2 : 2 * n + 6] = np.array([[1, 1, 0, 0], [1, 1, -1, -1]]).T / [
        np.sqrt(2),
        2,
    ]
    if changed:
        raw = v.copy()
        advance(v)
        v += raw
        v /= np.linalg.norm(v, axis=0)
    return v


def direct(n, x, strength, linear, changed):
    """Rotate and propagate the full two-mark matrix with a free meter phase."""
    u = profiles(n, changed)
    q = np.outer(u[:, 0], u[:, 1])
    z = np.zeros_like(q)
    a = 1.0 + 0j
    r, f = m.timing(n, *m.WINDOWS["main"], linear)
    for j, t in enumerate(strength * f):
        live = np.vdot(q, z)
        old = a
        a = np.cos(t) * a - 1j * np.sin(t) * live
        z += q * ((np.cos(t) - 1) * live - 1j * np.sin(t) * old)
        if j < n - 1:
            advance(z)
            advance(z.T)
            if x > 0:
                z *= np.exp(-1j * x * np.diff(r)[j])
            else:
                a *= np.exp(1j * x * np.diff(r)[j])
    count = np.vdot(z, z).real
    assert abs(count + abs(a) ** 2 - 1) < 1e-12
    return count


def test_two_level_contact():
    n = 24
    e, d = g.signs()
    x = np.array([1.0, -1.0, 3.0, -3.0])
    for changed, w in [(False, e * d), (True, m.delayed(e) * m.delayed(d))]:
        for linear in (False, True):
            r, f = m.timing(n, *m.WINDOWS["main"], linear)
            for strength in (0.02, 0.0005):
                actual = m.contact(w, r, f, x, strength)
                expected = [direct(n, y, strength, linear, changed) for y in x]
                np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=1e-17)


def test_six_tap_launch_and_receipt():
    receipt = read()
    assert receipt["source"] == g.digest(g.SOURCE) and receipt["manifest"] == g.digest(
        g.MAN
    )
    u = profiles(770, True)
    ids = np.flatnonzero(np.linalg.norm(u, axis=1))
    np.testing.assert_array_equal(ids, receipt["paired_taps"])
    tap = u[ids].copy()
    records = []
    for _ in range(768):
        z = u[ids]
        x = (1 + z.real) / 2
        y = (1 + z.imag) / 2
        records.append(np.sum(tap.conj() * (2 * x - 1 + 1j * (2 * y - 1)), axis=0))
        advance(u)
    e, d = g.signs()
    w = np.prod(records, axis=1)
    np.testing.assert_allclose(
        w, (m.delayed(e) * m.delayed(d))[:768], rtol=0, atol=2e-14
    )
    for name, window in m.WINDOWS.items():
        signal = m.response(w, 768, window, 0.0005)
        for limit in (16, 20, 24, 28, 32):
            trial = m.measure(signal, limit)
            old = receipt["comparison"][name]["finite"][str(limit)]
            for k, v in trial.items():
                assert abs(v - old[k]) < 2e-7
        assert abs(m.measure(signal)["total"] - pi**4 / 15) < 0.001
        assert abs(m.measure(signal)["ratio"] - 2.4) < 0.0002
        for label, prior in [("original", e * d), ("combined", m.delayed(e * d))]:
            control = m.measure(m.response(prior, 768, window, 0))
            assert control["total"] < 4
            assert (
                abs(
                    control["total"]
                    - receipt["comparison"][name]["controls"][label]["total"]
                )
                < 1e-7
            )


def test_thermometry_and_retuning():
    e, d = g.signs()
    control = m.balance(e * d)
    a = control["unit_gap"]
    assert abs(a["retuning"] + a["contact"] - a["end"]) < 2e-13
    assert a["retuning"] / a["end"] > 0.99
    np.testing.assert_allclose(
        control["slopes"], read()["original_meter"]["slopes"], atol=1e-8
    )
    assert control["slopes"][3] - control["slopes"][0] > 0.02
    for name, (h, k) in m.WINDOWS.items():
        # The independently known switching width is the derivative norm
        # squared divided by the norm squared, from Parseval.
        c = pi / (2 * h)
        width = quad(
            lambda t, k=k, c=c: (k * c * np.cos(c * t) ** (k - 1) * np.sin(c * t)) ** 2,
            -h,
            h,
        )[0]
        width /= 2 * h * comb(2 * k, k) / 4**k
        row = read()["comparison"][name]
        assert abs(row["finite"]["24"]["width"] - width) < 0.001
        assert abs(row["weak"]["768"]["width"] - width) < 0.001
        assert row["stronger"]["total"] < 6.49
