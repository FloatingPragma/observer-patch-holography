"""Independent dipole-basis, closed-chain and orientation checks."""

import json
import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area import sky

SAVED = json.loads(sky.PATH.read_bytes())


def test_receipt_and_fold():
    sky.read.check(SAVED, sky.measure())
    for panel in SAVED["panels"]:
        assert panel["sky"]["degree"] == 1 and panel["folded"]["degree"] == 0
        assert panel["sky"]["active"] + panel["sky"]["repeated"] == panel["owners"]
        assert panel["sky"]["minimum_abs_det"] > 1.0e-6
        assert panel["folded"]["flipped"] > 0


def test_registered_folds_with_dense_solver():
    c, g, s, _ = sky.read.source.sphere(4, "registered")
    lab = sky.corners(c, g)
    # Use the direct corner census and an independent dense symmetric eigensolve.
    z = (s.curl.T @ s.curl).toarray()
    root = np.sqrt(1 / (18 * s.areas))
    z *= root[:, None] * root[None, :]
    eigen, u = eigh(z, subset_by_index=[0, 4])
    p = SAVED["panels"][2]
    np.testing.assert_allclose(eigen[1:], p["lines"], rtol=1e-8)
    n = u[:, 1:4]
    n = n / np.linalg.norm(n, axis=1)[:, None]
    result = sky.inspect(n, lab)
    assert (
        list(result["minority_owners"])
        == p["sky"]["minority_owners"]
        == [162, 194, 1617, 2347, 3576]
    )
    # Relabel the basis by a reflection and cyclic permutation.
    result = sky.inspect(n[:, [1, 2, 0]] * [1, -1, 1], lab)
    sky.read.check(p["sky"], sky.read.portable(result))


def test_clock_scale_cancels():
    c, _, s, _ = sky.read.source.sphere(1, "registered")
    normalized = []
    for h in (1 / 3, 1 / 4):
        data = sky.read.launch(s, list(range(c.faces)), 2, h)
        d = sky.read.calibrate(s.curl, *data)
        normalized.append(d * sum(1 / d))
    np.testing.assert_allclose(*normalized, rtol=1e-10)
