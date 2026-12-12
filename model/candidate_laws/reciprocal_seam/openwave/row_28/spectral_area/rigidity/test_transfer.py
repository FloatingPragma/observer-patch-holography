"""Independent normalization, zero-defect control and an aperture-free shift."""

import json
import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area.rigidity import (
    transfer as t,
)


def test_receipt():
    saved = json.loads(t.OUT.read_bytes())
    t.read.check(saved, t.run())
    for chart in saved["panels"]:
        assert chart["predicted_sky"]["degree"] == 1
        assert chart["predicted_sky"]["reversed"] == chart["measured_sky"]["reversed"]
        assert chart["equivalent_area"][0] > saved["prior"]
        assert chart["common_line_minimum_error"] > 0.026


def test_dense_and_shift_from_static():
    # Use the measured counts as masses and the symmetric generalized problem.
    for panel in json.loads(t.OUT.read_bytes())["panels"]:
        level = panel["level"]
        full, registered = [t.acquire(level, name) for name in ("full", "registered")]
        J = t.combine(full, registered)

        def dense(branch):
            labels, _, _, gram = branch
            mass = 1.5 * np.bincount(labels.ravel())
            e, x = eigh(gram.toarray(), np.diag(mass), subset_by_index=[0, 4])
            return e, np.sqrt(mass[:, None]) * x

        ev, base = dense(full)
        np.testing.assert_allclose(panel["fourth_floor"], ev[4], rtol=1e-8)
        lines, exact = dense(registered)
        np.testing.assert_allclose(lines[1:4], panel["checked_lines"], rtol=1e-8)
        B = J.T @ base[:, 1:4]
        lab, n, R, _ = registered
        _, first = t.transfer(R, n, B, ev[4], 0)
        Z, again = t.transfer(R, n, B, ev[4], np.mean(first["upper"]))
        assert np.all(again["lower"] <= lines[1:4] + 1e-12)
        assert np.all(again["upper"] >= lines[1:4] - 1e-12)
        assert max(again["relative_width"]) < (0.00022 if level == 3 else 0.000007)
        assert list(t.geometry(Z, n, lab)["reversed"]) == list(
            t.geometry(exact[:, 1:4], n, lab)["reversed"]
        )


def test_no_merger():
    _, m, L, _ = t.acquire(3, "full")
    ev, base = t.low(L)
    _, r = t.transfer(L, m, base[:, 1:4], ev[4], 0)
    assert r["delta"] < 1e-10
    for side in ("lower", "upper"):
        np.testing.assert_allclose(r[side], ev[1:4], rtol=1e-10)
