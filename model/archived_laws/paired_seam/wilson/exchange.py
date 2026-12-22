"""Check the channel content of a density penalty on a four-component cell."""

import numpy as np
from scipy.linalg import expm


def create(i):
    matrix = np.zeros((16, 16), dtype=int)
    for word in range(16):
        if not word & (1 << i):
            below = word & ((1 << i) - 1)
            matrix[word | (1 << i), word] = (-1)**below.bit_count()
    return matrix


def channels():
    """Parity first, then spin. Use integer real and imaginary parts throughout."""
    one = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    axes = one, x, y, z
    car = [create(i) for i in range(4)]
    result = {}
    for i, a in enumerate(axes):
        for j, b in enumerate(axes):
            h = np.kron(a, b)
            result[i, j] = sum(h[r, s] * (car[r] @ car[s].T) for r, s in zip(*h.nonzero()))
    return result


def compare():
    currents = channels()
    number = currents.pop((0, 0))
    eye = np.eye(16)
    load = (number - 2*eye) @ (number - 2*eye)
    complete = sum(op @ op for op in currents.values())
    if not np.array_equal(5 * load, 20 * eye - complete):
        raise ArithmeticError("Incomplete exchange basis")
    x, y = currents[1, 0], currents[2, 0]
    two = -(x @ x + y @ y) / 2
    half = np.flatnonzero(number.diagonal() == 2)

    # Occupy +up and the equal superposition of +down and -up.
    # Return is projection onto the same occupied pair after the local pulse.
    initial = (eye[:, 3] + eye[:, 5]) / np.sqrt(2)

    def probability(h):
        return float(abs(initial @ expm(-1j * np.pi * h / 2) @ initial)**2)

    return {
        "half_filled_load": np.linalg.eigvalsh(load[np.ix_(half, half)]).tolist(),
        "half_filled_two_channels": np.linalg.eigvalsh(two[np.ix_(half, half)]).tolist(),
        "return_load": probability(load), "return_two_channels": probability(two),
    }
