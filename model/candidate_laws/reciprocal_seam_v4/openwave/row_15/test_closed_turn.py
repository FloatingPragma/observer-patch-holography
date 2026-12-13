"""Reconstruct a relative phase from the cyclic comparison and the duration prices."""

import json
from pathlib import Path

import numpy as np

from . import closed_turn as c

r, s = c.r, c.s


def record(m):
    return json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_native_cycle():
    d = record(c)
    c.verify(c.read(), d)
    assert d["divisions"] == [1, 4, 16, 256]
    _, v = s.source()
    g = s.Guide()
    bank = [v]
    for links in s.LAYERS[:-1]:
        bank.append(g.layer(links) @ bank[-1])
    # Each stop on each copy may use an independent phase.
    phases = np.exp(1j * np.arange(8).reshape(4, 1, 2) ** 2)
    x = np.array(bank) * phases
    z = np.prod(np.einsum("mij,mij->mj", x.conj(), np.roll(x, -1, axis=0)), axis=0)
    assert c.ports(z) == d["cycles"][0]
    assert abs(np.angle(z[0] / z[1]) - 0.02195357) < 1e-8
    # Reversing the order must conjugate the cyclic comparison.
    rev = np.prod(np.einsum("mij,mij->mj", x.conj(), np.roll(x, 1, axis=0)), axis=0)
    np.testing.assert_allclose(rev, z.conj(), atol=1e-13, rtol=0)


def test_fine_cycle():
    d = record(c)
    rates = 2 * np.array(d["cycles"]) / s.UNIT - 1
    z = rates[:, :, 0] + 1j * rates[:, :, 1]
    a = np.angle(z[:, 0] / z[:, 1])
    assert np.max(abs(a - [0.02195357, 0.26935734, 0.29375143, 0.29538323])) < 1e-8
    assert min(abs(z[-1])) > 0.99
    m = d["divisions"][-1]
    data = s.source()[0]
    q = (data[3] ** 2).sum(1).max()
    assert q == 172
    b = q / 108 + np.pi / 2 * np.array(list(map(len, s.LAYERS)))
    e = np.sum(b**3 / (6 * m * m * (1 - b**2 / (2 * m * m))))
    assert 2 * e < 0.003252
    duration = 32 * r.form(record(s)["duration"])
    delta = a[-1] + np.diff(np.diag(duration).real[::-1])[0]
    assert abs(delta - 0.23328419) < 7e-6
    # Predict count 36 without any return or endpoint calibration after release.
    rates = record(r)["upper"]
    h = r.form(rates[0][:4])
    v = np.array([1, np.exp(9j * delta)]) / np.sqrt(2)
    forecast = (v.conj() @ h @ v).real
    assert abs(forecast - rates[r.STOPS.index(9)][2] / s.UNIT) < 1e-5
