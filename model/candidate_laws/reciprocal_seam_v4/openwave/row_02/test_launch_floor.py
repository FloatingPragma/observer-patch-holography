"""Independent native propagation, measured weights and all logarithm branches."""

import json
from math import tau
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm, schur

from ...runner import check
from . import launch_floor as m

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
SOURCE = json.loads((m.ROOT / "slice202/long_13952.json").read_bytes())
BEAT = json.loads((m.ROOT / "rest_reference/beat.json").read_bytes())


def test_records():
    check(m.read(), DOC)
    assert len(DOC["panels"]) == 12
    for row in DOC["panels"].values():
        assert row["matches"] and not row["shifted_matches"]
        assert (
            0.39 < row["location_only"] < row["independent_blocks"] < row["minimum"][0]
        )
        assert row["independent_blocks"] > 0.8678
        assert row["minimum"] == row["per_ground"][0]
        assert row["nominal_lower_eV"] > 8.77e27


def test_native_lines_and_preparation():
    for key, r in DOC["panels"].items():
        t = SOURCE["panels"][key]
        s, j = m.setup(t)
        assert SOURCE["stops"][2] == 2
        assert abs(t["stops"][2][int(t["charge_A"] == 0)] - r["lower_home"]) < 2 * m.EPS
        assert s.fluxes[0] == s.fluxes[j]
        # Swapping two leaves takes three whole exchanges. One suffices on an edge.
        assert j in (
            s.swaps[0, 0],
            s.swaps[1, 0],
            s.swaps[0, s.swaps[1, s.swaps[0, 0]]],
        )
        eye = np.eye(6)
        u = eye
        for edge in (0, 1):
            h = np.diag(s.electric) + np.pi / 4 * (eye - eye[s.swaps[edge]])
            u = expm(-1j * h) @ u
        t, v = schur(u, output="complex")
        phases = BEAT["panels"][key]["even_phase"] + BEAT["panels"][key]["odd_phase"]
        ii = [np.argmin(abs(np.diag(t) - np.exp(-1j * p))) for p in phases]
        assert len(set(ii)) == 6
        exact = abs(v[0, ii]) ** 2
        np.testing.assert_allclose(
            np.diag(t)[ii], np.exp(-1j * np.array(phases)), atol=m.ETA, rtol=0
        )
        for (a, b), x in zip(r["weights"], exact, strict=True):
            assert a < x < b
        for k, (a, b) in enumerate(r["per_ground"]):
            relative = (np.array(phases) - phases[k]) % tau
            assert a < relative @ exact < b
            assert a <= (relative + tau * (np.arange(6) != k)) @ exact
        p = abs(np.linalg.matrix_power(u, 9)[0, 0]) ** 2
        assert r["expected"][0] < p < r["expected"][1]
        for n, bank in enumerate(r["banks"], 1):
            w = np.linalg.matrix_power(u, n)[:, 0]
            assert (
                abs(sum(bank[:2]) / m.pair.TRIALS - (abs(w[0]) ** 2 + abs(w[j]) ** 2))
                < 2 * m.EPS
            )
            for z, hits in zip((1, -1), bank[:2], strict=True):
                assert abs(hits / m.pair.TRIALS - abs(w[0] + z * w[j]) ** 2 / 2) < m.EPS


def test_lift_invariance_and_degeneracies():
    w = [[0.1, 0.1], [0.8, 0.8], [0.1, 0.1]]
    old = m.energies([0.0, 1.0, 2.0], w)
    assert np.argmin([a for a, _ in old]) == 1
    np.testing.assert_allclose(
        m.energies([4.0, 5.0 - tau, 6.0 + 3 * tau], w), old, atol=1e-12, rtol=0
    )
    with pytest.raises(ValueError, match="phase order"):
        m.energies([0, tau, 1], w)
    with pytest.raises(ValueError, match="Unresolved pair"):
        m.recover([0.0, 0.3, 1.0], [0.5, 0.5, 0.5])
