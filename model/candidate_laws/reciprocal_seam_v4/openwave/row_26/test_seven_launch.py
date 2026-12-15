"""Check the register, response orientation and uncertainty of the seven-sign experiment."""

import json
import numpy as np
from . import seven_flow as s


def test_observer_replay():
    ref = json.loads(s.OUT.read_bytes())
    current = s.receipt()
    cases = current.pop("cases")
    saved = ref.pop("cases")
    assert json.loads(json.dumps(current)) == ref
    assert cases.keys() == saved.keys()
    for name, row in saved.items():
        for table, x in row.items():
            np.testing.assert_allclose(x, cases[name][table], rtol=0, atol=1)
        hist = np.array(row["signs"]) / s.SCALE
        assert min(hist) >= 0 and abs(sum(hist) - 1) < 65 / s.SCALE
        x = s.reports(hist)
        np.testing.assert_allclose(
            x, np.array(row["moments"]) / s.SCALE, rtol=0, atol=65 / s.SCALE
        )
        p6 = s.decode(x)
        np.testing.assert_allclose(
            np.stack(p6[:3]), np.array(row["sightings"]) / s.SCALE, rtol=0, atol=4e-10
        )
    for sign in ("plus", "minus"):
        v = 1 if sign == "plus" else -1
        for kind, expected in [
            ("phase_", np.array([5, 1, -1]) / 28),
            ("history_", np.array([1, -1, 1]) / 56),
        ]:
            np.testing.assert_allclose(
                np.array(saved[kind + sign]["velocity"]) / s.SCALE,
                v * expected,
                atol=1e-12,
                rtol=0,
            )


def test_combined_future_effects_and_errors():
    _, layers, X = s.registration()
    for tilt, gain in [
        (0.5, [3.943, 3.277, 2.777]),
        (np.sqrt(0.5), [5.713, 5.182, 3.945]),
    ]:
        # Compress all 128 recorded effects and compare predictions on every
        # matrix entry. This verifies the equations on all one-marker inputs.
        rows = s.detector(tilt)
        detector = np.einsum("ki,kj->kij", rows.conj(), rows)
        combinations = np.stack([s.reports(h) for h in np.eye(128)])
        observations = np.einsum("ki,kab->iab", combinations, detector)
        for j, version in enumerate(s.decode(observations, tilt)[:3]):
            U = s.propagator(layers, 5, 5 + j)
            direct = np.einsum("ki,kj->kij", U.conj(), U)
            np.testing.assert_allclose(version, direct, rtol=0, atol=2e-14)
        first, _, last, _ = s.decode(np.eye(14), tilt)
        velocity = X @ (last - first) / 2
        assert np.all(np.sum(abs(velocity[:, 1:]), axis=1) < gain)
        if tilt == 0.5:
            assert max(np.sum(abs(last[:, 1:]), axis=1)) < 3.553
        # The second team's chart has opposite axes with origin B.
        np.testing.assert_allclose(
            (X[:, 1, None] - X) @ (last - first) / 2, -velocity, atol=1e-14, rtol=0
        )


def test_exchange_response_and_orientation():
    _, layers, X = s.registration()
    U = s.propagator(layers, 5, 6)
    for name, rho in s.targets(layers):
        n, f, last, J = s.decode(
            np.einsum("ki,ij,kj->k", s.detector(), rho, s.detector().conj()).real
            @ np.stack([s.reports(h) for h in np.eye(128)])
        )
        for step, (left, right) in enumerate(("CD", "BF", "AB", "DE")):
            i, j = map(s.NAMES.index, (left, right))
            x = rho if step < 2 else U @ rho @ U.conj().T

            # T(phi) sends i to exp(i phi) j. P=(I-T)/2.
            def p(phi):
                swap = np.eye(7, dtype=complex)
                swap[i, i] = swap[j, j] = 0
                swap[j, i] = np.exp(1j * phi)
                swap[i, j] = np.exp(-1j * phi)
                return np.trace(x @ (np.eye(7) - swap)).real / 2

            response = (p(np.pi / 2) - p(-np.pi / 2)) / 2
            assert abs(J[step] - ((x[i, i] - x[j, j]).real / 2 - response)) < 2e-14
        if name == "phase_plus":
            reversed_row = s.detector(angles=-s.UNITS)
            r = np.einsum("ki,ij,kj->k", reversed_row, rho, reversed_row.conj()).real
            initial, _, final, _ = s.decode(s.reports(r))
            np.testing.assert_allclose(
                X @ (final - initial) / 2,
                -np.array([5, 1, -1]) / 28,
                rtol=0,
                atol=1e-14,
            )
        assert min(n) > -1e-14 and min(f) > -1e-14 and min(last) > -1e-14
