"""Check the entropy derivative independently of the choice of thermal coordinates."""

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region import (
    quadratures as q,
)


def test_both_quadratures():
    P, Q, theta, d, r2 = q.plane()
    old = q.records.readings()
    dark, raw = old["gap"], old["rows"]
    for t in raw:
        n = t["lag"]
        for R in (0, 1, 2):
            sel = r2 <= R * R
            obj, (X, Y, dX, dY) = q.response(
                P[sel], Q[sel], theta, d, np.array([n]), np.ones(1)
            )
            z = (P[sel] @ (d * np.exp(-1j * theta * n))) * (-4j)
            p = (
                np.linalg.solve(2 * P[sel] @ Q[sel].T, Q[sel])
                @ (d * np.exp(-1j * theta * n))
                * (-4.0)
            )
            np.testing.assert_allclose(dX, 2 * np.outer(z, z).imag, atol=1e-14)
            np.testing.assert_allclose(dY, 2 * np.outer(p, p).imag, atol=1e-14)
            selector = np.asarray(t["pivots"])
            np.testing.assert_allclose(
                dark * dX[:, 0], np.array(t["columns"])[sel, 0], atol=1e-14
            )
            assert selector[0] == 0

            def entropy(s):
                eig = np.linalg.eigvals((X + s * dX) @ (Y + s * dY))
                occ = np.sqrt(eig.real) - 0.5
                assert np.max(abs(eig.imag)) < 1e-12 and np.min(occ) > 0
                return np.sum((1 + occ) * np.log1p(occ) - occ * np.log(occ))

            step = 0.0001
            numerical = (entropy(step) - entropy(-step)) / (2 * step)
            np.testing.assert_allclose(obj["entropy"], numerical, atol=1e-8)


def test_bound_and_sign():
    obj = q.results()
    for radii in obj.values():
        for run in radii.values():
            assert min(run["occupation"]) > 0
            assert (
                max(abs(run[k]) for k in ("entropy", "magnetic", "conjugate"))
                <= run["ceiling"]
            )
    for t in ("334", "392"):
        assert obj[t]["1"]["entropy"] < 0 < obj[t]["1"]["magnetic"]
