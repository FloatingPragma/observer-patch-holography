"""Count-only cross-check and a local uniqueness test independent of the fan."""

from hashlib import sha256
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.proper_frequency.transfer.measure import (
    HERE,
    read,
    N,
    PLANT,
)


def test_clock_from_ordered_counts():
    data = json.loads((HERE / "readings.json").read_text())
    assert (
        data["prior_sha256"]
        == sha256((HERE.parent / "readings.json").read_bytes()).hexdigest()
    )
    for x in data["rows"]:
        w, s = np.array(x["weights"]), x["step"]
        assert sorted(w.tolist()) == [-3, -3, -3, -1, 1, 1, 8]
        for k, a in x["trials"].items():
            t = read(a["counts"], w, s)
            x0 = 2 * np.array(a["counts"]) / N - 1
            y = x0[..., 0] + 1j * x0[..., 1]
            delta = y[1:] * y[:-1].conj()
            rate = np.angle(np.prod(delta ** w[None, :], axis=1)).sum() * 54 / s
            lo, hi = a["interval"]
            assert np.max(np.abs(np.array(t["interval"]) - [lo, hi])) < 1e-9
            assert lo < rate < hi and lo < (685 * PLANT if k == "control" else 685) < hi
            assert (hi < 685.001) if k != "control" else (lo > 685.1)


def test_by_voltage_response():
    # u,v,p,r have degree three. Compare two different remote terminations.
    # The actual potential solving for the charge pattern is unique up to a constant.
    edges = [(0, 1), (0, 2), (1, 3), (0, 4), (1, 5), (2, 6), (2, 7), (3, 8), (3, 9)]
    for more in ([], [(4, 6), (5, 9), (6, 8), (5, 7)]):
        D = np.zeros((10, len(edges + more)))
        for j, (x, y) in enumerate(edges + more):
            D[x, j] = 1
            D[y, j] = -1
        G = np.linalg.pinv(D @ D.T)
        y = np.array([0, 0, 8, -3, -1, 0, -3, -3, 1, 1])
        assert np.isclose((G[0] - G[1]) @ y, 1)
        assert np.linalg.norm(D.T @ (G @ y - np.array([1, 0, 3, -1] + 6 * [0]))) < 1e-11
