"""Free sweep returns of the signed ten and two separated determinant groups."""

from itertools import combinations, product

import numpy as np

from ..row_13 import escape as e

SWEEPS = 20
UNIT = 10**12
PHASES = np.array([1, 1j, -1, -1j])


def propagate(mounted=False):
    chart = e.m.route(12, mounted)
    data, spaces, ids = e.m.sector(12)
    start, cost, _, floor = e.setup(data, spaces, ids)
    swaps, determinant = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * cost / 108)[:, None, None]
    y = np.zeros((*start.shape[:2], 22), complex)
    y[:, :, :6] = start
    y[floor, :, 6:] = determinant[None, :, None] * np.eye(16)[:, None, :]
    active = np.flatnonzero(np.any(y != 0, axis=(1, 2)))
    ref = y[active].reshape(-1, 22).conj().T
    for sweep in range(SWEEPS + 1):
        if sweep:
            for layer in chart["layers"]:
                y *= phase
                for k in layer:
                    gates[k](y)
        yield ref @ y[active].reshape(-1, 22)


def rates(y):
    # Ask whether all the output coherently returns to either launch span.
    basis = np.eye(22)
    inputs = list(basis)
    for left, right in combinations(basis, 2):
        inputs.extend((left + z * right) / np.sqrt(2) for z in (1, 1j))
    return probabilities(np.linalg.norm(y @ np.array(inputs).T, axis=0) ** 2)


def probabilities(p):
    return np.rint(UNIT * p).astype(int).tolist()


def pair(a, b):
    return (a[:, None] + b[:, None] * PHASES) / np.sqrt(2)


def fringe(y, incident, terminal):
    return probabilities(abs(terminal.conj().T @ y @ incident) ** 2)


def moment(bank):
    return (PHASES.conj() @ np.asarray(bank) @ PHASES) / (4 * UNIT)


def compared(y):
    basis = np.eye(22)
    choices = [pair(a, b) for a, b in product(basis[:3], basis[3:6])]
    bank = [[fringe(y, u, v) for u in choices] for v in choices]
    # Same sharp probabilities as a matched 3:-1 preparation but one
    # reversed minority sign in the positive launch.
    u = pair(3 * basis[0] - basis[1], 3 * basis[3] + basis[4]) / np.sqrt(10)
    return dict(matched=bank, reversed_sign=fringe(y, u, u))


def read(mounted=False):
    chart = e.m.route(12, mounted)
    source = e.m.source(mounted)[0]
    basis = np.eye(22)
    pair_np = pair(basis[0], basis[3])
    pair_ns = pair(basis[0], basis[6])
    records = []
    for j, y in enumerate(propagate(mounted)):
        if not j:
            np.testing.assert_allclose(y, np.eye(22), rtol=0, atol=1e-14)
            continue
        row = dict(
            count=4 * j,
            returns=rates(y) if j == 1 else probabilities((abs(y) ** 2).sum(0)),
        )
        if j == 1:
            row.update(compared(y))
        if j <= 3:
            row.update(
                N_P=fringe(y, pair_np, pair_np),
                N_fragments=fringe(y, pair_ns, pair_ns),
            )
        records.append(row)
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        **chart,
        unit=UNIT,
        stops=records,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
