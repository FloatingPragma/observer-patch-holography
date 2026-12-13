"""Indirect checks from Gauss, path sums and the native real field."""

from fractions import Fraction as F
from itertools import product, combinations
import json
import numpy as np

from . import measure as s

DATA = json.loads((s.HERE / "result.json").read_bytes())


def test_direct_measurement():
    t, C, A, D, _, _ = s.old.p.old.source.chart(1)
    C, D = C.toarray(), D.toarray()
    assert np.linalg.matrix_rank(C) == 26
    J = np.zeros((len(C), 4))
    idx = [t.seams.index(e) for e in [(44, 48), (40, 56)]]
    J[idx] = 3 * np.array(list(product(range(2), repeat=2))).T
    q = np.zeros(80)
    q[[46, 47, 41, 43, 51, 52]] = 1
    q[[40, 44]] = -3
    e = np.linalg.lstsq(D, q, rcond=None)[0]
    k, u = np.linalg.eigh((C / A) @ C.T)
    u = u[:, k > 0.01]
    k = k[k > 0.01, None]
    nu = np.sqrt(k - k**2 / 36)
    for case in DATA["cases"]:
        i, j = case["output"]
        y = u.T @ (J[:, j] - J[:, i])
        assert (
            abs((y * y) @ (1 / 4 + 1 / nu[:, 0] ** 2) / 36 - float(F(case["majorant"])))
            < 1e-12
        )
    phase = np.zeros(4)
    phi = np.zeros((len(A), 4))
    E = np.zeros_like(J)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    settings = [np.kron(i, j) for i, j in product((X, Y), repeat=2)]
    for n in range(395):
        for r in DATA["signals"]:
            if n != r["count"]:
                continue
            x = u.T @ E / np.sqrt(k)
            v = u.T @ C @ (phi / A[:, None]) / np.sqrt(k)
            z = (nu * x + 1j * (v - k * x / 6)) / np.sqrt(36 * nu)
            gram = z.T @ z.conj()
            d = np.diag(gram) / 2
            rho = (
                np.exp(
                    gram
                    - d[:, None]
                    - d[None, :]
                    + 1j * (phase[:, None] - phase[None, :])
                )
                / 4
            )
            means = [np.trace(rho @ a).real for a in settings]
            np.testing.assert_allclose(means, r["products"], atol=2e-10, rtol=0)
            np.testing.assert_allclose(
                4 * abs(rho[[3, 2], [0, 1]]), r["moduli"], atol=2e-10, rtol=0
            )
            good = np.diag([1, 0, 1, 0])
            assert all(abs(np.trace(good @ rho @ good @ a)) < 1e-12 for a in settings)
        phase -= np.sum(J * (J + E + 2 * e[:, None]), axis=0) / 108
        phi -= C.T @ (E + J) / 3
        E += C @ (phi / A[:, None]) / 3


def test_nearest():
    _, _, _, D, _, _ = s.old.p.old.source.chart(1)
    D = D.toarray()
    H = np.linalg.pinv(D @ D.T)
    sites = [i for i in range(80) if i not in [40, 44, 48, 56]]
    tips = DATA["cases"][0]["hits"][0][1]

    def column(k, T):
        x = np.zeros(80)
        x[T] = 1
        x[DATA["lower"][k]] = -3
        return x

    def fee(k, T):
        q = column(k, T)
        return q @ H @ q / 18

    starts = [fee(i, tips) for i in range(4)]
    for row in DATA["cases"]:
        a, b = row["output"]
        C = fee(a, []) - fee(b, [])
        u = (column(a, []) - column(b, [])) @ H / 9
        idx = np.array(list(combinations(sites, 3)))
        trip = np.sum(u[idx], axis=1)
        ordered = np.argsort(trip)
        idx = idx[ordered]
        y = trip[ordered]
        closest = 1
        found = []
        for i, j in product(range(4), repeat=2):
            target = starts[i] - starts[j] - C - y
            p = np.searchsorted(y, target - 5e-13)
            for k in [-1, 0]:
                ix = np.clip(p + k, 0, len(y) - 1)
                err = abs(y[ix] - target)
                closest = min(closest, min(err[err > 5e-13]))
                if k == 0:
                    for h in np.where(err <= 5e-13)[0]:
                        for v in range(ix[h], np.searchsorted(y, target[h] + 5e-13)):
                            if idx[h, 2] < idx[v, 0]:
                                found.append([[i, j], list(idx[h]) + list(idx[v])])
        assert found == row["hits"]
        i, j = row["initial"]
        near = abs(
            fee(a, row["nearest"]) - fee(b, row["nearest"]) - starts[i] + starts[j]
        )
        assert (
            abs(closest - near) < 1e-13
            and abs(near - float(F(row["mismatch"]))) < 1e-13
        )


def test_replay():
    s.check(s.run(), DATA, {}, floats=1e-9)
