"""Checks with noncommuting quadratures, full rank and mixed private records."""

import json
import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam.openwave.row_04.local_copies import read as r


def test_independent_meter_noise():
    # Explicit Heisenberg rows on two Gaussian probes and one oscillator.
    # [q,p]=i, unit Q noise and variance 1/4 in P.
    a, b, c = 0.8, -0.6, 0.3
    cov = np.diag([1.0, 0.25] * 3).astype(complex)
    cov += 0.5j * np.kron(np.eye(3), [[0, 1], [-1, 0]])
    bare = np.array([[a, 0, 0, 0, 0, 0], [c, b, 0, 0, 0, 0]])
    vacuum = bare @ cov @ bare.T
    output = bare + [[0, 0, 1, 0, 0, 0], [0, 0, 0, -a * b, 1, 0]]
    joint = output @ cov @ output.T
    assert abs(joint.imag).max() < 1e-12
    obs = r.meter_pair(vacuum, np.array([0.2, 0.3]), 0, 1)
    np.testing.assert_allclose(obs[2:], [joint[0, 0], joint[1, 1], joint[0, 1] + 0.06])


def test_mixed_block_reconstruction():
    rng = np.random.default_rng(337)

    def draw():
        d = (rng.normal(size=(8, 4)) + 1j * rng.normal(size=(8, 4))) / 12
        W = rng.normal(size=(8, 3)) + 1j * rng.normal(size=(8, 3))
        W /= np.linalg.norm(W)
        S = W @ W.conj().T
        actual = np.zeros((32, 32), complex)
        for u, v in np.ndindex((8, 8)):
            x, y = d[u], d[v]
            scale = np.exp(-(np.vdot(x, x) + np.vdot(y, y)) / 2)
            actual[4 * u : 4 * u + 4, 4 * v : 4 * v + 4] = (
                S[u, v] * scale * np.outer(x, y.conj())
            )
            S[u, v] *= scale * np.exp(np.vdot(y, x))
        return d, S, actual, np.trace(actual.reshape(8, 4, 8, 4), axis1=0, axis2=2)

    a, s, x, u = draw()
    b, t, y, v = draw()
    p, j, f = r.score(a.conj() @ a.T, b.conj() @ b.T, a.conj() @ b.T, s, t)
    np.testing.assert_allclose(
        [p, j, f], [x.trace(), np.trace(x @ y), np.trace(u @ v)], rtol=0, atol=1e-12
    )


def test_dark_displacement_and_orthogonal_photon():
    t, c, a, _, _, _ = r.loc.src.chart(1)
    f = r.loc.Field(c.toarray(), a, t.seams, 1)
    V = f.field[t.seams.index(r.loc.PAIR)] * f.phase[None, :] ** r.loc.SLOTS[:, None]
    A = np.column_stack((V.real, -V.imag))
    _, _, directions = np.linalg.svd(A[1:])
    assert np.linalg.norm(A[1:] @ directions[-1]) < 1e-12
    assert abs(A[0] @ directions[-1]) > 0.01
    G = A @ A.T
    extra = 2 * (A[:, :1] @ A[:, :1].T + A[:, 26:27] @ A[:, 26:27].T)
    assert abs(np.trace(np.linalg.solve(G, extra)) - 4) < 1e-9
    with pytest.raises(ValueError):
        r.certify(G, G + extra)


def test_receipt():
    data = r.run()
    assert data == json.loads((r.HERE / "result.json").read_bytes())
    first = data["records"][0]
    assert first["marked"][1] < first["matched"][2] < first["matched"][1]
    assert data["limits"]["stop_gap_lower"] > 0


def test_native_means_at_late_clocks():
    # Use the second-order recurrence E_(-1)=0, E_0=-KJ/9 after reset.
    # Check the absolute tolerances even where a float phase times
    # the long count would be an inaccurate clock.
    import mpmath as mp

    t, c, a, _, strict, _ = r.loc.src.chart(1)
    f = r.loc.Field(c.toarray(), a, t.seams, 1)
    edges = [t.seams.index(k) for k in sorted(strict)]
    receiver = t.seams.index(r.loc.PAIR)
    waits = [*r.earlier.WAITS, 262145]
    h = r.traces(f, edges, receiver, waits)
    with mp.workdps(32):
        C = mp.matrix(c.toarray().tolist())
        U = C * mp.diag([mp.sqrt(6) / mp.sqrt(int(round(x * 6))) for x in a])
        k, T = mp.eigsy(U.T * U)
        v = U * T
        modes = range(1, 27)
        angles = [mp.acos(1 - k[i] / 18) for i in modes]
        coeff = mp.matrix(
            [
                [v[receiver, i] * v[e, i] / (-3 * mp.sin(angles[i - 1])) for e in edges]
                for i in modes
            ]
        )
        for n, b in zip(waits, h, strict=True):
            waves = mp.matrix(
                [
                    [mp.sin(int(n + z + 1) * theta) for theta in angles]
                    for z in r.loc.SLOTS
                ]
            )
            native = np.array((waves * coeff).tolist(), float)
            error = abs(b.round(13) - r.WORDS @ native.T).max()
            assert error < r.EPS, (n, error)
