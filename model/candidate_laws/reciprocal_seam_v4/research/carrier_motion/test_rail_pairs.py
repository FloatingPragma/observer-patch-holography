"""Check every sign against explicit Heisenberg projections."""

import json

import numpy as np

from . import rail_pairs as c
from .test_motion import same, saved
from .test_rail_motion import alternate


def test_receipt():
    same(json.loads(json.dumps(c.make())), saved("rail_pairs"))


def test_uninterrupted_ordered_comparisons():
    raw = saved("rail_pair_signs")
    d = saved("rail_pairs")
    U = alternate()
    # Apply the two projections without sign interventions or the reader.
    marks = [np.linalg.matrix_power(U, k) for k in raw["marks"]]
    P = [[np.outer(V[x].conj(), V[x]) for x in range(11)] for V in marks]
    expected = np.array(
        [[(P[j][x] @ P[i][x])[0, 0] for i, j in c.PAIRS] for x in range(11)]
    )
    for h, R in raw["panels"].items():
        obs = c.observations(R, raw["shots"])
        assert np.max(abs(obs - expected)) < d["correlation_radius"]
        result = d["panels"][h]
        assert result["smallest_gap"] > 0.096 and result["smallest_phase_gap"] > 1.1


def test_the_test_accepts_a_clock_under_complex_mark_gains():
    z = np.array([0.1, 0.33, 0.77, 0.95])
    g = np.array([0.1 + 0.23j, -0.41j, 2.3, -0.79 + 0.5j])
    K = np.array([-g[j].conjugate() * g[i] / (z[j] - z[i]) ** 2 for i, j in c.PAIRS])
    result = c.intervals(K, 1e-7)
    assert result["magnitude_gap"] < 0
    assert result["phase_gap"] < 0
    K[1] *= 1j
    result = c.intervals(K, 1e-7)
    assert result["magnitude_gap"] < 0 and result["phase_gap"] > 1.56
