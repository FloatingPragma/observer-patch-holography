"""A forced-front replay with both colour positions and untraced E."""

import json
from fractions import Fraction

import numpy as np

from . import mark_returns as m
from ..row_27 import probe_change as p


def independent(offset, every, region):
    # Keep the 1,1 injection case, since a 2,3 interchange on a successful
    # front removes the only 2. Those histories then return like the blank.
    d = abs(offset)
    start = int(offset > 0)
    sign = 1 if start else -1
    sender = m.SENDER
    relay = sender + offset
    x = region.T.copy()
    for count in range(start + 2 + d):
        if count in (start, start + 2):
            x[sender] = 0
        forced = {
            min(sender + sign * (count - s), sender + sign * (count - s + 1))
            for s in (start, start + 2)
            if 0 <= count - s < d
        }
        for k in range(count % 2, len(x) - 1, 2):
            v = x[k : k + 2]
            v[:] = v[::-1].copy() if k in forced else (v + 1j * v[::-1]) / (1 + 1j)
    np.testing.assert_allclose(x[relay], 0, atol=1e-14)
    y = np.zeros((p.SIZE + 1, p.SIZE + 1, x.shape[1]), complex)
    y[: p.SIZE, relay] = x
    y[-1, relay, 0] = 1  # Same apparatus on a blank pair
    blank = np.zeros(3)
    slopes = np.zeros(3)
    delta = np.linalg.norm(x) ** 2
    for age in range(d + 1, m.STOPS[-1] + 1):
        j = start + age + 1
        y = p.advance(y, j, j + 1)
        if every or age in m.STOPS:
            slot = np.searchsorted(m.STOPS, age)
            q = abs(y[-1, sender, 0]) ** 2
            blank[slot] += q
            slopes[slot] += np.linalg.norm(y[:-1, sender]) ** 2 - q * delta
            y[:, sender] = 0
    return np.stack([blank, slopes]).cumsum(axis=1) / 4 ** (d + 1)


def test_posterior_free_return():
    _, origin, pulse, _ = m.m.packet()
    j = origin + 3 - m.SENDER
    region = pulse[:, j : j + m.SIZE]
    saved = json.loads(m.OUT.read_bytes())["monitors"]
    for every, record, row in zip(
        (False, True), saved[:2], m.report()["monitors"][:2], strict=True
    ):
        rates = sum(
            (2 * abs(k) - 1) * independent(k, every, region)
            for k in range(-m.D, m.D + 1)
            if k
        ) / (2 * m.D**2)
        blank = np.array([float(Fraction(x)) for x in record["blank"]])
        assert row["blank"] == record["blank"]
        for key in ("slope", "derivative", "polynomial", "third_over_first"):
            np.testing.assert_allclose(row[key], record[key], rtol=1e-10, atol=5e-16)
        np.testing.assert_allclose(
            rates, [blank, record["slope"]], rtol=1e-11, atol=5e-16
        )
        assert record["polynomial"] < -1e-6 and record["derivative"] < -1.9e-9
        t = 0.1
        np.testing.assert_allclose(
            (m.polynomial(blank + t * rates[1]) - m.polynomial(blank - t * rates[1]))
            / (2 * t),
            record["derivative"],
            atol=2e-19,
            rtol=1e-10,
        )


def test_all_inputs_and_uniform_geometry_control():
    for every in (False, True):
        first = m.pooled(every)[0]
        np.testing.assert_array_equal(first, np.eye(m.SIZE + 1) / (64 * m.D**2))
        gap = 9 * first - m.pooled(every)[-1]
        assert np.linalg.eigvalsh(gap).min() > 0.006
    for z in (0.0001, 0.02, 0.08):
        p = np.sinh(z * np.arange(1, 4)) ** 2
        assert p[-1] / p[0] > 9
        np.testing.assert_allclose(m.polynomial(p), 0, atol=1e-18)


def test_prompt_correction_all_inputs():
    identity = np.eye(len(m.CODE))
    for d in range(1, 5):
        for side in (-1, 1):
            data = m.effects(d * side, True)
            np.testing.assert_array_equal(data[: 2 * d], np.zeros_like(data[: 2 * d]))
            np.testing.assert_array_equal(data[2 * d], identity / 2 ** (3 * d + 3))
    flat = np.array([1, 4, 9]) / 16
    np.testing.assert_array_equal(m.corrected(False), flat[:, None, None] * identity)
    raw = np.array([1, 4, 16]) / 16
    assert m.polynomial(flat) == 0 and m.polynomial(raw) == -7 / 256
    assert m.polynomial(m.corrected(True)[:, 0, 0].real) != 0


def test_dark_window_and_thinning():
    _, origin, pulse, _ = m.m.packet()
    j = origin + 3 - m.SENDER
    x = pulse[:, j : j + m.SIZE]
    for side in (-1, 1):
        taps = m.effects(side, True)
        assert taps[4, 0, 0] == taps[2, 0, 0]
        assert np.linalg.eigvalsh(taps[4] - taps[2])[-1] > 0.0001
    for z in (0.0, 2 / 75):
        p = m.dark(z)
        blank = p[:, 0, 0].real
        np.testing.assert_allclose(m.polynomial(blank), 0, atol=1e-16)
        extra = p[:, 1:, 1:] - blank[:, None, None] * np.eye(m.SIZE)
        derivative = np.array([np.vdot(x, x @ a.T).real for a in extra])
        assert abs(derivative[0]) < 1e-14
        assert derivative[1] > 1.3e-4
        np.testing.assert_allclose(derivative[1], derivative[2], atol=2e-15)
        assert m.derivative(blank, derivative) > 4e-5
