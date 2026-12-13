"""Check both nested entropy responses and all blind rim words."""

from itertools import product
import json

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import ndtr

from .. import read as source
from .. import rim

HERE = source.HERE / "region"


def test_ball_enclosure():
    pytest.importorskip("flint")
    from . import read

    assert read.run() == json.loads((HERE / "readings.json").read_bytes())


def test_hidden_placements(monkeypatch):
    _, start, links, _, D, C = source.fixture()
    record = json.loads((HERE / "readings.json").read_bytes())
    arms = [start]
    monkeypatch.setattr(rim, "message", lambda arm, links: arms.append(arm))
    source.static(start, links, D)
    assert len(arms) == 73
    for count, key in enumerate(("first_channel", "second_channel"), 1):
        channel = record[key]
        cycle = channel["cycle"]
        walk = list(zip(cycle, cycle[1:]))
        vector = source.Matrix([int(i < count) for i in range(3)])
        boundary = C * vector
        for arm in arms:
            assert arm[644] in (1, 5) and arm[968] == 4
            s = arm.copy()
            impulse = source.zeros(15, 1)
            for i, j in walk + walk[-2:0:-1]:
                term = source.lead.m.t.swap_term(s[i], s[j])
                s[i], s[j] = term.left, term.right
                impulse[links.index(tuple(sorted((i, j))))] += term.flux * (
                    1 if i < j else -1
                )
            assert s == arm and all(q % 4 == 0 for q in impulse - boundary)
        ix = np.arange(-64, 64)

        def bins(x):
            sigma = channel["variance"] ** 0.5
            return (
                (ndtr((ix + 0.5 - x) / sigma) - ndtr((ix - 0.5 - x) / sigma))
                .reshape(-1, 4)
                .sum(0)
            )

        for k, label in [(4, "A"), (7, "B")]:
            law = float(1 - source.LIVE[k]) * bins(0)
            for p, v in source.pulse(C, k)[2]:
                x = float(boundary.dot(v[:15, :]) / boundary.dot(boundary))
                law += float(p) * (bins(x) + bins(-x)) / 2
            np.testing.assert_allclose(law, channel[label], atol=1e-12, rtol=0)


def test_fock():
    # Separate low cutoff and direct coherent translations of diagonal
    # thermal factors. This numerical test is independent of the enclosures.
    C = source.fixture()[-1]
    record = json.loads((HERE / "readings.json").read_bytes())
    size = 12
    a = np.diag(np.sqrt(np.arange(1, size)), 1)
    L = np.asarray(C.T * C, dtype=float)
    eig, V = np.linalg.eigh(L)
    f = np.sqrt(eig / (1 - eig / 36))
    for key, rows in [
        ("single", [[1, 0, 0]]),
        ("both", [[1, 1, 0], [1, -1, 0]]),
        ("pooled", [[1, 1, 0]]),
    ]:
        calibrated = []
        for row in rows:
            z = np.array(row) / np.linalg.norm(row)
            x = 9 * ((V.T @ z) ** 2) @ (f * eig)
            y = 9 * ((V.T @ z) ** 2) @ (eig / f)
            nu = max(1, np.sqrt(x * y) / (9 * z @ L @ z))
            r = (nu - 1) / (nu + 1)
            calibrated.append((z, x, y, nu, np.diag((1 - r) * r ** np.arange(size))))
        matrices = []
        for k in (4, 7):
            rho = 0
            cases = [(1 - source.LIVE[k], source.zeros(18, 1)), *source.pulse(C, k)[2]]
            for (p, u), sign in product(cases, (-1, 1)):
                term = np.ones((1, 1))
                field = np.array(u, float).ravel()
                for z, x, y, nu, blank in calibrated:
                    v = z @ np.array(C, float).T @ field[:15]
                    w = z @ field[15:] - v / 6
                    d = sign * np.sqrt(nu) * (v / np.sqrt(x) + 1j * w / np.sqrt(y)) / 2
                    T = expm(d * a.T - d.conjugate() * a)
                    term = np.kron(term, T @ blank @ T.conj().T)
                rho += float(p) / 2 * term
            matrices.append(rho)
        A, B = matrices
        values, U = np.linalg.eigh(B)
        mass = np.real(np.diag(U.conj().T @ A @ U))
        result = (values - mass) @ np.log(np.maximum(values, 1e-22))
        lo, hi = map(float, record[key]["full_slope"])
        assert lo < result < hi
