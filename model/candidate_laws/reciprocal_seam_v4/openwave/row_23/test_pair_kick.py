"""Independent two-site analysis, including paths ending in the joint contact."""

from hashlib import sha256
import json

import numpy as np

from . import pair_kick as p
from .test_cell_kick import G, mode, pair

DATA = json.loads(p.OUT.read_bytes())


def test_receipt():
    assert DATA["source_sha256"] == sha256(p.c.OUT.read_bytes()).hexdigest()
    fresh = p.read()
    assert fresh["manifest_sha256"] == DATA["manifest_sha256"]
    assert fresh["holders"] == tuple(DATA["holders"])
    for a, b in zip(fresh["cases"], DATA["cases"], strict=True):
        assert a["exterior"] == b["exterior"] and a["bias"] == b["bias"]
        np.testing.assert_allclose(a["sharp"], b["sharp"], rtol=0, atol=1e-12)
        np.testing.assert_allclose(a["fixed"], b["fixed"], rtol=0, atol=1e-12)
        for src, row in zip(a["launches"], b["launches"], strict=True):
            for k in src:
                np.testing.assert_allclose(src[k], row[k], rtol=0, atol=1e-12)


def forecast(k, d, extra=0):
    (left, h), (r, t) = d
    # Previous f = -1 calibration, short branch.
    training = next(
        a
        for a in json.loads(p.c.OUT.read_bytes())["arms"]
        if a["f"] == -1 and a["placement"] == "odd"
    )
    base = p.c.increments(training["sharp"], G)[0]
    u, v = [pair(x) @ mode(y, base) for x, y in zip((left, r), k, strict=True)]
    z, w = -np.exp(1j * (k - np.sum(d, axis=1)))
    a = pair(h)[1] @ (u[1] / z, u[0])
    b = pair(t)[0] @ (v[1], w * v[0])
    phase = 2 * G + (h + t) / 2 - (left + h - r) - extra
    contact = np.exp(1j * phase) * u[1] * v[0]
    return p.ports(a * b / 3, contact / 3)


def test_sharp_to_pair():
    for row in DATA["cases"]:
        d = np.array([p.c.increments(sharp, G) for sharp in row["sharp"]])
        np.testing.assert_allclose(
            d, np.array([[3, 3], [-3, -3]]) / 36 + row["bias"] / 18, atol=1e-13, rtol=0
        )
        for run in row["launches"]:
            k = np.array(run["pitches"])
            for n, report in enumerate(run["reports"]):
                left, right = k - n * d.sum(axis=1)
                for (a, b, x, y), q in zip(
                    report,
                    (
                        -np.exp(1j * left),
                        -np.exp(1j * right),
                        np.exp(1j * (left + right)),
                    ),
                    strict=True,
                ):
                    assert abs(a - b) < 1e-12 and a > 0.0015
                    assert abs(1 - x / a + 1j * (1 - y / a) - q) < 1e-12
            held = forecast(k, d)
            np.testing.assert_allclose(held, run["contact"], rtol=0, atol=1e-12)
            altered = forecast(k, d, 2 * G)
            assert abs(altered[3] - held[3]) > 0.049
            np.testing.assert_allclose(
                altered, run["extra_contact"], rtol=0, atol=1e-12
            )


def test_single_trial_lifts():
    a = 1 / 6
    cells = np.arange(3)

    def launch(k):
        return np.exp(1j * cells * (k + np.pi)) / np.sqrt(3)

    overlap = abs(np.vdot(launch(a), launch(-a)))
    assert abs(overlap - (1 + 2 * np.cos(2 * a)) / 3) < 1e-14
    assert (2 * np.pi - 2 * a) / np.sqrt(1 - overlap**2) > 22
    # The odd spatial comparison can fit the envelope exactly on four probes.
    f = np.array([a, 3 * a])
    u, v = np.linalg.solve(np.sin(f[:, None] * np.arange(1, 3)), f)
    matrix = np.diag([0.75j * u] * 2, 1) + np.diag([-1.5j * v], 2)
    matrix += matrix.conj().T
    assert np.ptp(np.linalg.eigvalsh(matrix)) < 3
    for k in [-3 * a, -a, a, 3 * a]:
        assert abs(np.vdot(launch(k), matrix @ launch(k)) - k) < 1e-12


def test_six_fixed_ray_preparations():
    # The odd mean of ANY fixed effect on a three-cell launch lies in
    # span(sin k, sin 2k). Eliminate both coefficients using the outer settings.
    k = np.array([1, 3, 2]) / 6
    s = np.sin(k[:, None] * np.arange(1, 3))
    w = s[2] @ np.linalg.inv(s[:2])
    np.testing.assert_allclose(w, [1.22403064, 0.25891976], atol=1e-8, rtol=0)
    for offset in (0, np.pi, -np.pi):
        miss = abs(w @ (k[:2] + offset) - k[2] - offset)
        if offset:
            assert miss > 1.517 and miss / (1 + np.sum(abs(w))) > 0.61
        else:
            assert 0.000131 < miss < 0.000132
    # Test the functional identity *after* two visits including contacts.
    for case in DATA["cases"]:
        tapes = np.array(case["fixed"])
        odd = (tapes[:, 0] - tapes[:, 1]) / 2
        np.testing.assert_allclose(w @ odd[:2], odd[2], atol=1e-12, rtol=0)
        assert np.max(abs(odd[2])) > 0.002
