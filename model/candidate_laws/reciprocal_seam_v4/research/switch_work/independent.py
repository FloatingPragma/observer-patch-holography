"""Separate replay in the stock basis, using direct layer prices and branch order."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE


def propagate(n=10, period=0):
    width = 2 * n + 1
    sites = np.arange(4 * width)
    # Row order: lower, followed by three colours in increasing branch order.
    columns = np.array(list(combinations(sites, 3)), dtype=np.int16)
    tags = np.array(
        [np.column_stack((np.full(len(columns), i), columns)) for i in sites],
        dtype=np.int16,
    ).reshape(-1, 4)
    tags = tags[~(tags[:, 0, None] == tags[:, 1:]).any(axis=1)]
    ix = np.full((len(sites),) * 4, -1, np.int32)
    ix[tuple(tags.T)] = np.arange(len(tags))
    v = np.zeros(len(tags), complex)
    v[ix[width, 0, 2 * width, 3 * width]] = 1
    # Work directly with the unique signed flux on each cut.
    cuts = [[] for _ in range(3)]
    for i in range(4):
        start = i * width
        for j in range(2 * n):
            a = start + j
            cuts[j % 2].append((a, a + 1, (sites > a) & (sites < start + width), j))
    for i in range(3):
        cuts[1 + i % 2].append(
            (i * width, (i + 1) * width, sites >= (i + 1) * width, -1)
        )
    price = np.zeros(len(tags), np.int32)
    operations = []
    # Store one signed small integer per coefficient instead of two complex arrays.
    stay, move = [], []
    for x in range(-9, 10):
        matrix = expm(
            -1j * (RATE * np.array([[1, -1], [-1, 1]]) + np.diag([0, x / 108]))
        )
        stay.append(matrix[0, 0])
        move.append(matrix[1, 0])
    stay, move = np.array(stay), np.array(move)
    for layer in cuts:
        ops = []
        for a, b, far, j in layer:
            f = 3 * far[tags[:, 0]].astype(np.int8)
            for idx in (1, 2, 3):
                f -= far[tags[:, idx]]
            price += f * f
            active = np.flatnonzero(((tags == a) | (tags == b)).any(axis=1)).astype(
                np.int32
            )
            turns = sites.copy()
            turns[a], turns[b] = b, a
            moved = turns[tags[active]]
            parity = sum(
                (moved[:, u] > moved[:, w]).astype(np.int16)
                for u, w in combinations(range(1, 4), 2)
            )
            moved[:, 1:].sort(axis=1)
            target = ix[tuple(moved.T)]
            assert min(target) >= 0
            # Pay all links first. A local factor that follows removes the
            # paid input price and uses the true joint exponential on this link.
            d = f[active] ** 2
            delta = f[target] ** 2 - d
            ops.append(
                (j, active, target, delta + 9, (1 - 2 * (parity % 2)).astype(np.int8))
            )
        operations.append(ops)
    phase = np.exp(-1j * price / 108)
    for sweep in range(1, n + 1):
        for layer in operations:
            v *= phase
            for j, active, target, idx, parity in layer:
                if j >= 2 * sweep:
                    continue
                old = v[active]
                v[active] = old * stay[idx]
                v[target] += old * move[idx] * parity
        v *= np.exp(-1j * (period - 3) * price / 108)
        assert abs(np.vdot(v, v) - 1) < 1e-11
    proj = ix[width : 2 * width, :width, 2 * width : 3 * width, 3 * width : 4 * width]
    return v[proj], float(abs(v) ** 2 @ price)


def profile(omega):
    from .flight import HARMONICS

    y = omega * (np.pi / 1.53)
    return np.where(
        abs(omega) < 1.53,
        np.cos(y / 2) ** 3
        * sum(z * np.exp(1j * (j - 12) * y) for j, z in enumerate(HARMONICS)),
        0,
    )


def arms(q, n=10, count=65536):
    """Independent quadrature using the direct eigenprojector of the two rotations."""
    t = np.arange(count)
    momentum = -np.pi + (t + 0.5) * (2 * np.pi / count)
    b = q * q / 108
    h = RATE * np.array([[1, -1], [-1, 1]]) + np.diag([0, b])
    gates = [
        np.diag(np.exp(1j * np.array([0, (j + 1) * b])))
        @ expm(-1j * h)
        @ np.diag(np.exp(-1j * np.array([0, j * b])))
        for j in (0, 1)
    ]
    k = momentum + np.pi + 2 * b
    second = np.broadcast_to(gates[1][::-1, ::-1], (count, 2, 2)).copy()
    second[:, 0, 1] *= np.exp(-1j * k)
    second[:, 1, 0] *= np.exp(1j * k)
    op = np.exp(2j * RATE) * (second @ gates[0])
    s = abs(gates[0][0, 1])
    omega = np.arctan2(
        np.sign(momentum) * np.hypot(op[:, 0, 0].imag, abs(op[:, 1, 0])),
        op[:, 0, 0].real,
    )
    v = (np.exp(-1j * omega) - op[:, 0, 0]) / op[:, 0, 1]
    speed = s * np.cos(momentum / 2) / np.cos(omega / 2)
    envelope = profile(omega)
    z = np.exp(1j * (np.outer(np.arange(n + 1), k) - n * omega)) * speed * envelope
    return np.stack([z.mean(axis=1), (z * v).mean(axis=1)], axis=1).ravel()[:-1]


if __name__ == "__main__":
    from . import early, flight

    x, _ = propagate()
    np.testing.assert_allclose(x, early.run(10), rtol=0, atol=2e-12)
    for q in (1, 3):
        np.testing.assert_allclose(arms(q), flight.packet(q)[0], rtol=0, atol=2e-11)
    print("The full ten-sweep separated projection and both packet integrals agree.")
