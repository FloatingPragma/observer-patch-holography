"""Three local letters at one stop, including conjugate and blind controls."""

from itertools import product

import numpy as np

from . import one_visit, past_price as p

BASIS = tuple(one_visit.bases())
WORD = np.arange(27).reshape(3, 3, 3)
EQ = (np.indices((3, 3, 3)) * np.array([1, 1, -1])[:, None, None, None]).sum(0) % 3 == 0
CYCLE = (
    np.eye(27)[WORD.swapaxes(1, 2).ravel()] @ np.eye(27)[WORD.swapaxes(0, 1).ravel()]
)
D = 0.5j * (CYCLE - CYCLE.T)


def readings(op, frames):
    a, b, c = frames
    v = np.kron(a, np.kron(b, c))
    return np.real(np.diag(v.conj().T @ op @ v)).reshape((3,) * 3)


def test_contracted_source_and_pool():
    a, b, c = BASIS[:3]
    for t, x in p.stops():
        if t not in (1, 2):
            continue
        for sign, keep in [(1, [1, 2, 3]), (-1, [4, 3, 2])]:
            got = p.marginal(x, keep)
            assert np.array_equal(got, sign * 81 * D)
            for u in (1, -1):
                frames = (a, b, c) if u == 1 else (a, b.conj(), c.conj())
                delta = readings(got, frames) / (p.SIZE * p.NORM)
                target = u * sign * np.where(EQ, -2, 1) / (297 * 6 * np.sqrt(3))
                np.testing.assert_allclose(delta, target, atol=2e-18, rtol=0)
                assert abs(delta[EQ].sum() + u * sign * np.sqrt(3) / 297) < 2e-17
                for axis in range(3):
                    assert abs(delta.sum(axis)).max() < 2e-18


def test_exhaustive_menu():
    for setting in product(range(4), repeat=3):
        a, b, c = (BASIS[i] for i in setting)
        got = readings(D, (a, b, c))
        triad = np.einsum(
            "ij,jk,ki->ijk", a.conj().T @ b, b.conj().T @ c, c.conj().T @ a
        )
        np.testing.assert_allclose(got, -triad.imag, atol=4e-16, rtol=0)
        target = np.sqrt(3) if len(set(setting)) == 3 else 0
        assert abs(abs(got).sum() / 2 - target) < 5e-15


def test_any_input_randomized_pool():
    pooled = np.zeros_like(D)
    count = 0
    for setting in product(range(4), repeat=3):
        if len(set(setting)) != 3:
            continue
        a, b, c = (BASIS[i] for i in setting)
        v = np.kron(a, np.kron(b, c))
        hit = np.diag(v.conj().T @ D @ v).real < 0
        assert hit.sum() in (9, 18)
        pooled += v[:, hit] @ v[:, hit].conj().T
        count += 1
    assert count == 24
    recovered = 2 * np.sqrt(3) * (np.eye(27) - 2 * pooled / count)
    np.testing.assert_allclose(recovered, D, atol=7e-15, rtol=0)
