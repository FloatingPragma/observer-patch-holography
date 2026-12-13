"""Check independent port readout, clock offsets and phase polarization."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from . import polarized as p

SAVED = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())


def test_registered():
    p.check(p.read(), SAVED)
    chart = p.d.wiring(False)
    for label, source, reader in (
        ("inner_to_outer", p.d.B, p.d.A),
        ("outer_to_inner", p.d.A, p.d.B),
    ):
        entry = SAVED[label]
        recovered = []
        for sign, bank in zip((-1, 1), entry["minus_plus"], strict=True):
            rates = [
                p.d.read_field(np.asarray(row), s)[1]
                for s, row in zip((1, -1), bank, strict=True)
            ]
            recovered.append(rates[0] - rates[1])
            law, field = p.d.sector(chart, sign * source)
            v = field @ reader
            # Pull back to count zero. Before the common active visit
            # the reading equals the initial one, after it equals the final.
            u = p.EYE
            effects = [np.diag(v)]
            for layer in law.layers:
                u = p.expm(-1j * law._generator(layer)) @ u
                effects.append(u.conj().T @ np.diag(v) @ u)
            active = 3 if label == "inner_to_outer" else 2
            for n, effect in enumerate(effects):
                np.testing.assert_allclose(
                    effect, effects[-1 if n >= active else 0], atol=1e-13, rtol=0
                )
            fresh = abs(p.d.flights(u)) ** 2 @ v
            np.testing.assert_allclose(
                recovered[-1], p.d.select(fresh), rtol=0, atol=1e-12
            )
        np.testing.assert_allclose(
            (recovered[1] - recovered[0]) / 2, entry["response"], atol=1e-13, rtol=0
        )
    a, b = SAVED["inner_to_outer"], SAVED["outer_to_inner"]
    assert a["long_mean"] + a["window_numerator"] / 256 < -0.0113
    assert b["long_mean"] - b["window_numerator"] / 256 > 0.0358


def test_independent_rank_differences():
    # A different basis and construction (two rank potentials), and a
    # finite difference on tracked eigenvalues instead of derivative matrices.
    def raw(u):
        f, fields = p.d.prediction(u, np.pi / 4, 1 / 108)
        lam, w = np.linalg.eig(f)
        wts = abs(w.conj().T @ p.LAUNCH) ** 2
        readout = (abs(w) ** 2).T @ (fields @ p.PORTS)
        return lam, wts, readout

    ref, wts, _ = raw(np.zeros(5))

    def readings(h):
        lam, a, b = raw(p.PORTS @ h)
        dist = abs(ref[:, None] - lam[None, :])
        perm = dist.argmin(1)
        assert len(set(perm)) == 15 and dist.min(1).max() < 0.003
        angle = -np.angle(lam[perm] / ref)
        return a[perm] @ b[perm], wts @ b[perm], wts @ angle, a[perm], angle

    weak = SAVED["weak"]
    dt = 0.001
    for j, direction in enumerate(np.eye(2)):
        hi = readings(dt * direction)
        lo = readings(-dt * direction)
        for k, key in enumerate(("boundary", "fixed_weights")):
            expected = np.asarray(weak[key])[:, j]
            np.testing.assert_allclose(
                (hi[k] - lo[k]) / (2 * dt), expected, atol=2e-7, rtol=0
            )
    # All components including the mixed finite difference.
    hess = np.asarray(weak["phase_hessian_induced"])
    same = np.asarray(weak["conjugate_same_launch"])
    for x, y in product(np.eye(2), repeat=2):
        dd = sum(
            s * t * readings(dt * (s * x + t * y))[2]
            for s, t in product((-1, 1), repeat=2)
        ) / (4 * dt**2)
        assert abs(dd * 18 - x @ hess @ y) < 1e-6
        # At each y, read the x-slope at that y's launch weights. Vary
        # the weights only in the outer difference, keeping the launch fixed.
        changed = sum(
            s * t * (readings(dt * t * y)[3] @ readings(dt * (s * x + t * y))[4])
            for s, t in product((-1, 1), repeat=2)
        ) / (4 * dt**2)
        assert abs(changed * 18 - x @ same @ y) < 1e-6
    assert same[0, 1] < -0.029 and same[1, 0] > 0.071
    assert abs(weak["mixed_price_derivative"] - 2 * hess[0, 1] / 108) < 1e-13
    for sign, gain in zip((1, -1), weak["stationary_gains"], strict=True):
        v = np.array([1, sign])
        dd = sum(readings(s * dt * v)[2] for s in (1, -1)) / dt**2
        assert abs(1 + 18 * dd / 4 - gain) < 1e-6


def test_common_phase_control():
    # Same multipliers at integer settings, different mixed phase derivative.
    def multiplier(a, b):
        return np.exp(-3j * np.sinc(a) * np.sinc(b) * a * b / 108)

    assert all(
        abs(multiplier(a, b) - 1) < 1e-15 for a, b in product((-1, 0, 1), repeat=2)
    )
    h = 1e-4
    difference = sum(
        -s * t * np.angle(multiplier(h * s, h * t))
        for s, t in product((-1, 1), repeat=2)
    ) / (4 * h**2)
    assert abs(18 * difference - 0.5) < 1e-7
