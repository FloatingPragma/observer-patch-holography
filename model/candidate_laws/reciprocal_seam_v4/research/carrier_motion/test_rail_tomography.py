"""Independent checks of the one-bin predictions, ambiguities and phase tests."""

import json

import numpy as np
from flint import ctx
from scipy.linalg import schur

from . import rail_tomography as test
from . import strand_motion
from .test_motion import same, saved


def transfer():
    _, _, rail = test.load()
    s = test.clock.sector(rail)
    ids = [
        next(i for i, w in enumerate(s.words) if w[s.owners.index(k)])
        for k in rail["guide"]
    ]
    return strand_motion.unitary(s)[np.ix_(ids, ids)]


def test_replay():
    same(json.loads(json.dumps(test.make())), saved("rail_tomography"))


def test_unread_mixed_preparation():
    # Any coherent, mixed preparation in the entire sector. No randomness.
    U = transfer()
    k = np.arange(11)[:, None]
    v = np.exp(1j * k * np.array([0.2, 0.9, 2.3])) * (k + np.array([6, 1, 3]))
    v /= np.linalg.norm(v)

    def rates(phase, times):
        z = v.copy()
        z[0] *= phase
        return np.stack(
            [(abs(np.linalg.matrix_power(U, t) @ z) ** 2).sum(axis=1) for t in times]
        )

    y = np.r_[1, rates(1, test.FREE)[:, 0], rates(-1, test.FLIP)[:, 0]]
    _, survey, rail = test.load()
    with ctx.workprec(224):
        B, K, _ = test.certify(test.apparatus(rail))
    np.testing.assert_allclose(B @ y, rates(1, range(11)), atol=3e-11, rtol=0)
    for row, phase in zip(K, (-1, 1j, -1j), strict=True):
        np.testing.assert_allclose(
            row @ y, rates(phase, range(11))[:, 0], atol=3e-11, rtol=0
        )
    for chart in survey["panels"].values():
        a = test.infer(y, chart, B, K)
        other = y.copy()
        other[112:] = 1 - other[112:]
        b = test.infer(other, chart, B, K)
        for key in ["displacement", "delta_prob", "H_minus_F"]:
            np.testing.assert_array_equal(a[key], b[key])
        assert np.max(abs(a["prob"] - b["prob"])) > 0.01


def test_stationary_obstruction():
    T, V = schur(transfer(), output="complex")
    z = np.diag(T)
    k = np.argsort(np.angle(z))
    Z = abs(V[:, k]) ** 2
    w = Z[0]
    np.testing.assert_allclose(Z[6], Z[10], atol=2e-14)
    s = np.linalg.svd(Z, compute_uv=False)
    assert s[-1] < 1e-13 and s[-2] > 0.038
    dark = np.linalg.svd(Z)[2][-1]
    dark /= abs(dark).sum()
    P = z[k] ** np.arange(1024)[:, None]
    kick = abs(P - 2 * (P @ w)[:, None]) ** 2 * w
    response = kick @ dark
    assert abs(response[2:]).min() > 4.97e-6
    witness = saved("rail_tomography")["proof"]["equal_G"]
    i, j, r = np.array(witness["spectral_labels"]) - 1
    a = witness["mixture_first_weight"]
    b = a * Z[:, i] + (1 - a) * Z[:, r]
    assert abs(b[0] - w[j]) < 2e-14
    assert abs(b[3] - Z[3, j]) > 0.353
    # Stationary diagonal perturbations preserve all unmarked rates.
    assert np.linalg.matrix_rank(np.vstack((Z, kick[2])), tol=1e-13) == 11


def test_holdouts_are_excluded():
    raw, _, _ = test.load()
    for row in raw["panels"].values():
        y = test.rates(row, raw["shots"])
        for key in ("held", "plus_i"):
            del row[key]
        for name, keep in [("origin", test.FREE), ("flip", test.FLIP)]:
            for j in set(range(1024)) - set(keep):
                row[name][j] = -1
        np.testing.assert_array_equal(test.rates(row, raw["shots"]), y)
