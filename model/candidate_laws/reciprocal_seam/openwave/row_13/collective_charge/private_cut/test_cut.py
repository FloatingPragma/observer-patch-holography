"""Adversarial channels and a direct charge and phase check."""

from itertools import product
import json
import numpy as np
from . import measure as s

DATA = json.loads((s.HERE / "result.json").read_bytes())
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
OPS = [np.kron(i, j) for i, j in product([X, Y], repeat=2)]


def probe(evolve, single):
    masks, w = s.masks(single)
    readings = []
    for row in masks:
        state = np.exp(2j * np.pi * s.BITS @ row / 24) / 2
        rho = evolve(np.outer(state, state.conj()))
        readings.append([np.trace(rho @ op).real for op in OPS])
    return np.einsum("ij,ji->i", w, s.recover(np.array(readings)))


def test_unknown_channel():
    rng = np.random.default_rng(3621)
    for _ in range(20):
        # Nonunitary response with leakage. Include all failures as zero.
        a = rng.normal(size=(18, 4)) + 1j * rng.normal(size=(18, 4))
        k = np.linalg.qr(a)[0].reshape(3, 6, 4)[:, :4, :]

        def evolve(rho, ops=k):
            return sum(h @ rho @ h.conj().T for h in ops)

        target = np.array([k[:, i, i] @ k[:, j, j].conj() for i, j in [(3, 0), (2, 1)]])
        for single in [False, True]:
            np.testing.assert_allclose(
                probe(evolve, single), target, atol=1e-12, rtol=0
            )
        for j, z in enumerate(target):
            i = 3 - j
            p, r = map(lambda j: np.linalg.norm(k[:, j, j]) ** 2, [j, i])
            assert abs(z) ** 2 <= p * r + 1e-12
            assert (p + r + 2 * abs(z)) / 4 + 1e-12 >= abs(z)


def test_false_routes():
    parity = np.diag([1, -1, -1, 1])

    def identity(x):
        return x

    def marked(x):
        return (x + parity @ x @ parity) / 2

    def replay(x):
        return np.trace(x) * np.ones((4, 4)) / 4

    for single in [True, False]:
        np.testing.assert_allclose(probe(identity, single), [1, 1], atol=1e-12)
        np.testing.assert_allclose(probe(marked, single), [1, 1], atol=1e-12)
        np.testing.assert_allclose(probe(replay, single), [0, 0], atol=1e-12)
    assert not marked(np.ones((4, 4)))[0, 1]


def test_direct_131():
    t, C, A, D, _, _ = s.base.old.p.old.source.chart(1)
    C, D = C.toarray(), D.toarray()
    V = np.zeros(80)
    V[DATA["tips"]] = 1
    V[[40, 44]] = -3
    e = np.linalg.lstsq(D, V, rcond=None)[0]
    J = np.zeros((len(C), 4))
    J[[t.seams.index(tuple(a)) for a in DATA["contacts"]]] = 3 * s.BITS.T
    phase = np.zeros(4)
    flux = np.zeros((len(A), 4))
    y = np.zeros_like(J)
    for _ in range(131):
        phase -= np.sum(J * (J + y + 2 * e[:, None]), axis=0) / 108
        flux -= C.T @ (y + J) / 3
        y += C @ (flux / A[:, None]) / 3
    k, u = np.linalg.eigh((C / A) @ C.T)
    u = u[:, k > 0.01]
    k = k[k > 0.01, None]
    nu = np.sqrt(k - k**2 / 36)
    x = u.T @ y / np.sqrt(k)
    v = u.T @ C @ (flux / A[:, None]) / np.sqrt(k)
    z = (nu * x + 1j * (v - k * x / 6)) / np.sqrt(36 * nu)
    gram = z.T @ z.conj()
    d = np.diag(gram) / 2
    for mask, raw in zip(
        DATA["eight"]["masks"], DATA["records"][2]["raw"], strict=True
    ):
        theta = phase + 2 * np.pi * (s.BITS @ mask) / 24
        rho = (
            np.exp(
                gram - d[:, None] - d[None, :] + 1j * (theta[:, None] - theta[None, :])
            )
            / 4
        )
        means = [np.trace(rho @ op).real for op in OPS]
        np.testing.assert_allclose(means, raw, atol=1e-10, rtol=0)


def test_cut_and_masks():
    q = s.base.old.src.Q
    accepts = [a for a in product(range(7), repeat=6) if sum(q[i] for i in a) == 6]
    assert len(accepts) == 3**6 and all(set(x) <= {1, 2, 3} for x in accepts)
    assert q[6] + q[0] == q[4] + q[5] and q[4] == q[0]
    assert DATA["cuts"][-1] == dict(pairs=[1, 1], seams=8, external=7, target=0)
    for single, size in [(True, 8), (False, 9)]:
        m, w = s.masks(single)
        basis = np.exp(
            2j * np.pi * m @ np.array(list(product(range(-1, 2), repeat=2))).T / 24
        )
        assert np.linalg.matrix_rank(basis) == size
        assert np.linalg.matrix_rank(basis[:, [1, 3, 4, 5, 7]]) == size - 4
        for j in range(size):
            reduced = np.delete(basis, j, axis=0)
            assert (
                np.linalg.matrix_rank(reduced)
                - np.linalg.matrix_rank(reduced[:, [1, 3, 4, 5, 7]])
                < 4
            )


def test_receipt():
    s.check(s.run(), DATA, {}, floats=1e-9)


def test_rotated_projection():
    # Two suitably rotated products per mask give both predeclared real projections.
    rng = np.random.default_rng(83)
    for single in [True, False]:
        _, w = s.masks(single)
        gamma = rng.uniform(0, 6, 2)
        for k in range(w.shape[1]):
            phase = gamma - np.angle(w[:, k])
            angles = s.SIGNS.T @ phase / 2

            def axis(a):
                return X * np.cos(a) + Y * np.sin(a)

            XX = np.kron(*(axis(a) for a in angles))
            YY = np.kron(*(axis(a + np.pi / 2) for a in angles))
            for j in range(2):
                op = np.kron(X + 1j * Y, X + (-1) ** j * 1j * Y) * np.exp(
                    -1j * phase[j]
                )
                np.testing.assert_allclose(
                    XX - (-1) ** j * YY, (op + op.conj().T) / 2, atol=1e-12
                )
