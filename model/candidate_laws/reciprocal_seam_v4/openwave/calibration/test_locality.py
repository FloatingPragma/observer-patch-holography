"""Independent check by weighting sweep eigenvectors in the registered tree."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v4.openwave.calibration import locality
from model.candidate_laws.reciprocal_seam_v4.runner import check


def test_locality():
    data = locality.read()
    check(data, json.loads(Path(locality.__file__).with_suffix(".json").read_bytes()))
    for neutral in (False, True):
        s, o = locality.sector(neutral)
        record = data["neutral" if neutral else "charged"]
        q = np.array(record["real"]) + 1j * np.array(record["imag"])
        u = np.column_stack([s.evolve(2, e) for e in np.eye(6)])[np.ix_(o, o)]
        np.testing.assert_allclose(u.conj().T @ q @ u, q, atol=1e-12, rtol=0)
        forbidden = [
            (i, j)
            for i, j in combinations(range(6), 2)
            if (i, j) not in locality.ALLOWED
        ]
        assert len(forbidden) == 5 and all(q[i, j] == 0 for i, j in forbidden)
        assert len(record["singular"]) == 26 and record["singular"][-3] > 0.1
        assert record["singular"][-2] < 1e-12
        if not neutral:
            _, modes = np.linalg.eig(u)
            c = np.array([modes[i] * modes[j].conj() for i, j in forbidden])
            rows = np.vstack((c.real, c.imag))
            assert np.linalg.matrix_rank(rows, tol=1e-10) == 4
            np.testing.assert_allclose(
                rows @ (modes.conj().T @ q @ modes).diagonal(), 0, atol=1e-12
            )
            assert min(record["eigenvalues"]) > 0.37
        for row, i in zip(record["runs"], [0, 5], strict=True):
            for sample in row:
                assert abs(sample["value"] - q[i, i]) < 1e-12
        v = np.arange(1, 7) * np.exp(1j * np.arange(6))
        v /= np.linalg.norm(v)
        assert abs(locality.meter(v, q)["value"] - np.vdot(v, q @ v)) < 1e-12


def test_exterior():
    readings = {(24, 27): -1, (5, 7): -1, (21, 23): -2, (23, 20): -1}
    for p, f in zip(locality.PAIRS, locality.trial(False)["fields"], strict=True):
        exterior = {27: 1, 7: 1, 23: 1, 20: 1}
        charges = {site: -3 if i in p else 1 for i, site in enumerate(locality.IDS)}
        sums = dict.fromkeys(charges | exterior, 0)
        for (a, b), e in list(readings.items()) + list(
            zip([(24, 2), (2, 5), (5, 21)], f, strict=True)
        ):
            sums[a] += e
            sums[b] -= e
        assert sums == charges | exterior
