"""Read the Cartan weights and repeated weak ladder on the enrolled rotation chart."""

import json
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ....row_22.lean_10m_evidence.colour_bracket import port_generators, recorded_owners


def measure():
    owner = recorded_owners()[0]
    settings, turns = port_generators(owner)
    axes = []
    for turn in turns[:2]:
        skew = (turn - turn.T) / 2
        axes.append(np.array([skew[2, 1], skew[0, 2], skew[1, 0]]))
    x = axes[0] / np.linalg.norm(axes[0])
    z = np.cross(x, axes[1])
    z /= np.linalg.norm(z)
    y = np.cross(z, x)
    tx, ty, tz = (1j * law.hat(a) for a in (x, y, z))
    np.testing.assert_allclose(tx @ ty - ty @ tx, 1j * tz, atol=1e-13)
    weights, basis = np.linalg.eigh(tz)
    np.testing.assert_allclose(weights, [-1., 0., 1.], atol=1e-13)
    # Normalize by the operator norm, so squared entries are arrival
    # probabilities for a success-heralded ladder with failures retained.
    raising = basis.conj().T @ (tx + 1j * ty) @ basis / np.sqrt(2.)
    one = np.abs(raising)**2
    two = np.abs(raising @ raising)**2
    np.testing.assert_allclose(one, np.diag(np.ones(2), -1), atol=1e-13)
    np.testing.assert_allclose(two, np.diag(np.ones(1), -2), atol=1e-13)
    doublet = np.array([[0, 1j], [0, 0]])
    np.testing.assert_array_equal(doublet @ doublet, 0)
    return {"row": owner["reported_row"], "port": 0, "settings": settings[:2],
            "cartan_weights": weights.round(12).tolist(),
            "native_two_raises_lowest_to_highest_probability": float(two[2, 0]),
            "unit_doublet_two_raises_max_probability": float(np.abs(doublet @ doublet).max()**2)}


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2))
