"""Checks on coherent lifts, phase uncertainty and both actual deliveries."""

import json
import numpy as np
import pytest

from . import read as r


def test_spin_control():
    # Actual port representation as a source of nontrivial input matrices.
    links = np.array([r.ports.pulse(j, (j + 1) / 7) for j in range(12)])
    common = r.lift(links)
    assert np.max(abs(r.character(links)[:, 0].imag)) > 0.01
    np.testing.assert_allclose(
        np.linalg.det(common), np.linalg.det(links), atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        r.reader.adjoint(common) @ common,
        np.broadcast_to(np.eye(5), common.shape),
        rtol=0,
        atol=1e-13,
    )
    # Pauli conjugation must preserve the multiplication order around a ring.
    path = np.linalg.multi_dot(list(common))
    path[:3, :3] *= np.exp(0.3j)
    path[3:, 3:] *= np.exp(-0.9j)
    a, b = r.character(path[None])[0]
    assert abs(a.imag) < 1e-10 and abs(a - b**3) < 1e-10
    rotated = links[0] @ path @ links[0].conj().T
    np.testing.assert_allclose(
        r.character(rotated[None])[0], [a, b], atol=1e-12, rtol=0
    )
    # The two real rotations still need to agree.
    path[:3, :3] = np.eye(3)
    a, b = r.character(path[None])[0]
    assert abs(a.imag) < 1e-10 and abs(a - b**3) > 1e-4


def test_phase_bounds_and_count():
    for p in (0.03, 0.35, 0.94):
        clamp = np.clip(p, 0.12, 0.62)
        for q in (0.12, 0.4, 0.62):
            expectation = q * p / clamp + (1 - q) * (1 - p) / (1 - clamp)
            assert expectation <= 1 + 1e-14
    assert r.counts([0.2, 0.4], 2)["doubled_tail"] == pytest.approx(0.16)


def test_both_deliveries():
    frozen = json.loads((r.HERE / "results.json").read_bytes())
    live = r.report()
    assert frozen["plan"] == live["plan"] and live["reference"] == np.log(400)
    for key in r.KEYS:
        current = live["cases"][key]
        old = frozen["cases"][key]
        for k in ("active", "source", "first", "loops", "releases"):
            assert current[k] == old[k]
        assert current["first"]["minimum"] > 0
        assert current["character_error"] < r.PAD and current["forecast_error"] < r.PAD
        for mode in ("projective", "common"):
            assert current["structural"][mode]["above"] == 22 * 642
            assert old["structural"][mode] == pytest.approx(
                current["structural"][mode], abs=1e-8
            )
        old = old["detector"]
        current = current["detector"]
        for k in ("n", "plus", "uncrossed"):
            assert old[k] == current[k]
        for k in ("nominal", "fixed", "log_over_fixed", "log_over_phase_class"):
            assert old[k] == pytest.approx(current[k], abs=1e-8)
        assert current["log_over_fixed"]["n"] + current["uncrossed"] == current["n"]
        assert current["log_over_phase_class"]["low"] > live["reference"]
