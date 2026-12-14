"""Read a five-holder stationary preparation with one observer's return history."""

from functools import cache
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from ... import source
from . import live_source as family, shared_relays

OUT = Path(__file__).with_suffix(".json")
FAST = tuple(range(10))
QUIET = (0, 2, 7, 9, 10, 11, 13, 14, 18, 19)
SCALE = 10**12


@cache
def moments(nmax):
    """Stationary trace probes. The first eleven real Hermitian moments span ten."""
    if not 1 <= nmax <= 19:
        raise ValueError("Only the checked integer horizon is supported")
    o = family.o
    plane = np.rint(2520 * o.mean_plane()).astype(int)
    swaps = o.swaps(3)
    words = np.indices((3,) * 5).reshape(5, 243).T
    totals = (words[:, :, None] == np.arange(3)).sum(1)
    values = [[0 for j in range(nmax + 3)] for k in range(11)]
    for counts in np.unique(totals, axis=0):
        ids = np.flatnonzero((totals == counts).all(1))
        ix = np.ix_(ids, ids)
        e = np.eye(len(ids), dtype=complex)
        gates = [swaps(j, j + 1)[ix] for j in range(4)]
        a, b = [-1j * (e + 1j * gates[k]) @ (e + 1j * gates[k + 2]) for k in (0, 1)]
        power = plane[ix] + 0j
        work = [power]
        for k in range(5):
            power = b @ a @ power
            adj = power.conj().T
            work.extend([power + adj, (power - adj) / 1j])
        sub = np.flatnonzero(words[ids, 2] == 0)
        p = np.ix_(sub, sub)

        def add(j, T, K):
            # Multiply Gaussian integers as Python ints after the smaller gate products.
            assert np.array_equal(T, T.round())
            for k, mat in enumerate(work):
                q = mat[K]
                values[k][j] += sum(
                    int(u.real) * int(v.real) + int(u.imag) * int(v.imag)
                    for u, v in zip(q.flat, T.flat, strict=True)
                )

        assert all(np.array_equal(q, q.round()) for q in work)
        for j in range(2):
            add(nmax + 1 + j, e - gates[j], np.s_[:, :])
        u = e
        for n in range(nmax + 1):
            v = u[p]
            add(n, 3 * (v.conj().T @ v), p)
            u = (a if n % 2 == 0 else b) @ u
    return Matrix(values).as_immutable()


def decode(matrix, stops=QUIET):
    """Return exact coefficients for the outer odd frequency and one inner test."""
    columns = matrix[:, list(stops)]
    coeff = columns.solve(matrix[:, 20:22]) / 2
    assert 2 * columns @ coeff == matrix[:, 20:22]
    return [
        [c * 4**i for i, c in zip(stops, coeff[:, k], strict=True)] for k in range(2)
    ]


def signals(rho, gates):
    """Reread one colour at 481, keeping all three original outcomes."""
    u = np.eye(243)
    readings = []
    for n in range(20):
        prob = 0.0
        for c in range(3):
            ids = np.flatnonzero((np.arange(243) // 9) % 3 == c)
            v = u[np.ix_(ids, ids)]
            prob += np.trace(v @ rho[np.ix_(ids, ids)] @ v.conj().T).real
        readings.append(prob)
        u = gates[n % 2] @ u
    return np.array(readings)


def estimates(r, c):
    x = sum(float(w) * r[i] for i, w in zip(QUIET, c, strict=True))
    y = 3 - 4 * r[1]
    return np.array([x, y, (4 * x + 3 * y) / 7, (x + 6 * y) / 7, (4 * x + 3 * y) / 7])


def degeneracy(matrix, gates):
    """Two stationary preparations invisible to the first eight repeat tests."""
    basis = matrix.T.rref()[1]
    bank = [family.o.mean_plane()]
    for n in range(5):
        power = np.linalg.matrix_power(gates[1] @ gates[0], n + 1) @ bank[0]
        bank.extend([power + power.conj().T, (power - power.conj().T) / 1j])
    w = matrix[list(basis), :9].T.nullspace()[0]
    coefs = [float(z * 4 ** ((k + 1) // 2)) for z, k in zip(w, basis, strict=True)]
    diff = sum(v * bank[k] for v, k in zip(coefs, basis, strict=True)) / max(
        map(abs, coefs)
    )
    eig, vec = np.linalg.eigh(diff)
    result = []
    for sign in (1, -1):
        weights = np.maximum(eig * sign, 0)
        result.append((vec * (weights / weights.sum())) @ vec.conj().T)
    return result


def read():
    matrix = moments(19)
    quick, _ = decode(matrix, FAST)
    stable, _ = decode(matrix)
    assert (
        matrix[:, :10].rank() == 10
        and matrix[:, :9].row_join(matrix[:, 20]).rank() == 10
    )
    q, b = [sum(abs(v) for v in costs[1:]) for costs in (quick, stable)]
    assert 69 < q < 70 and 4 < b < 4.04
    trials, gates = family.inputs()
    trials.update(
        zip(("control_plus", "control_minus"), degeneracy(matrix, gates), strict=True)
    )
    rows = {}
    for name, rho in trials.items():
        r = signals(rho, gates)
        pred = estimates(r, stable)
        x, y = 3 - 4 * family.repeats(rho, gates)[[0, 2], 0]
        actual = np.r_[x, y, family.branch_meter(rho) @ family.o.patch.SPECTRUM]
        if name not in ("same_triples", "odd_second_link"):
            np.testing.assert_allclose(pred, actual, atol=1e-11, rtol=0)
        rows[name] = dict(
            returns=np.rint(r * SCALE).astype(int).tolist(),
            inferred=np.rint(pred * SCALE).astype(int).tolist(),
            separate=np.rint(actual * SCALE).astype(int).tolist(),
        )
    return dict(
        chart=shared_relays.preparation(4),
        release=source.RELEASE,
        seed=source.SEED,
        source_sha256=source.digest(family.OUT),
        receiver=481,
        stops=list(QUIET),
        coefficients=list(map(str, stable)),
        short_coefficients=list(map(str, quick)),
        unit=SCALE,
        observables=["outer", "inner", "first", "middle", "last"],
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
