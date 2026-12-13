"""Check the current on the full colour space and independently vary the action."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import local_duration as l


def test_replay():
    saved = json.loads(Path(l.__file__).with_suffix(".json").read_bytes())
    l.check(l.read(), saved)
    rows = saved["trials"]
    assert abs(rows["full_mixture"]["reconstructed"][4] - 1 / 27) < 1e-13
    lo, hi = [rows["hidden_" + label] for label in ("minus", "plus")]
    for r in lo, hi:
        np.testing.assert_allclose(r["active_sign_history"], 4 / 13, atol=2e-14, rtol=0)
        assert (
            abs(r["two_three_visit_agreement"][0] - r["resolve_no_agreement"]) > 0.003
        )
    assert (
        abs(
            hi["two_three_visit_agreement"][0]
            - lo["two_three_visit_agreement"][0]
            - 7 / 96
        )
        < 1e-13
    )


def test_exact_agreement_and_flux():
    # Twice each odd projector, twice J and six times the alternating ray.
    # Gaussian integer contact numerators have denominator sqrt(2) per visit.
    e = np.eye(27)
    grid = np.arange(27).reshape(3, 3, 3)
    a, b = [e[grid.swapaxes(k, k + 1).ravel()] for k in (1, 0)]
    c = a @ b @ a
    x, y, z = e - a, e - b, e - c
    j = 1j * (a @ b - b @ a)
    alt = e - a - b - c + a @ b + b @ a
    na, nb = e + 1j * a, e + 1j * b
    np.testing.assert_array_equal(na.conj().T @ y @ na, y + z + j)
    np.testing.assert_array_equal(na.conj().T @ z @ na, y + z - j)
    # 48 times each agreement effect.
    for n, t, answer in (
        (2, nb @ na, 32 * e - x - 3 * y + 5 * z - 2 * j - 3 * alt),
        (3, na @ nb @ na, 28 * e + (-7 * x - y + 15 * z - 2 * j - 9 * alt) / 2),
    ):
        partial = np.einsum("ijkljm->iklm", t.reshape((3,) * 6))
        extend = np.einsum("iklm,jn->ijklnm", partial, np.eye(3)).reshape(27, 27)
        lhs = 24 * e * 2**n + 4 * (extend.conj().T @ t + t.conj().T @ extend)
        np.testing.assert_array_equal(lhs, answer * 2**n)


def test_unrestricted_colour_and_missing_channel():
    gates = l.a.layer_matrices()
    rng = np.random.default_rng(12346)
    for p in l.a.triple(), l.EYE:
        trial = p @ (rng.normal(size=27) + 1j * rng.normal(size=27))
        rho = l.a.project(trial / np.linalg.norm(trial))
        data = l.trial(rho, gates, np.pi / 4)
        assert data["reconstructed"][4] < 0.3
    ref, order, hidden, driver = l.directions(gates)
    for direction in order, hidden, driver:
        assert np.linalg.norm(l.a.triple() @ direction - direction) < 1e-13
    # Both adjacent full density matrices coincide on every undisrupted stop.
    for gate in [l.EYE, *gates, *gates]:
        hidden = gate @ hidden @ gate.conj().T
        for k in (0, 1):
            np.testing.assert_allclose(l.a.pair(hidden, k), 0, rtol=0, atol=1e-14)
    assert abs(l.a.mean(ref, l.EYE) - 1) < 1e-14


def test_duration_profile_and_continuous_current():
    gates = l.a.layer_matrices()
    e = l.EYE
    x, y, z, j = l.observables()
    g = np.pi / 4
    hs = [2 * g * t + (5 / 108) * e for t in (x, y)]
    q = l.d.setup(gates)[1]
    profile = [1, -2, 0, 0.25, 3]

    def flight(eps):
        u = e
        for n, rate in enumerate(profile):
            u = expm(-1j * (1 + rate * eps) * hs[n % 2]) @ u
        return u

    dt = 1e-5
    derivative = 1j * flight(0).conj().T @ (flight(dt) - flight(-dt)) / (2 * dt)
    r = 2 * (x - y) / 7
    total = 0
    u = e
    for n, rate in enumerate(profile):
        u = gates[n % 2] @ u
        next_r = l.d.back(u, (-1) ** (n + 1) * 2 * (x - y) / 7)
        total += rate * ((5 / 108) * e + 2 * g * (q + r - next_r))
        r = next_r
    np.testing.assert_allclose(derivative, total, rtol=0, atol=5e-9)
    for t in (0, 0.17, 0.44, 1, 2):
        ua = expm(-1j * t * hs[0])
        pred = (y + z + (y - z) * np.cos(2 * g * t) + j * np.sin(2 * g * t)) / 2
        np.testing.assert_allclose(l.d.back(ua, y), pred, atol=1e-14, rtol=0)
        np.testing.assert_allclose(l.d.back(ua, y + z), y + z, atol=1e-14, rtol=0)
