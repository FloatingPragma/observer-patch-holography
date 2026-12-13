"""One delayed charge return bounds the drift of free plus electric price."""

import numpy as np

from . import cycle as c


def read(mounted=False):
    chart = c.f.wiring(mounted)
    k = c.generator(c.sweep(chart, 0))
    m = c.sweep(chart, -1)
    # The rightmost holder waits on A, then exchanges only with its neighbour.
    y = m[5:, 6]
    assert np.linalg.norm(m[:5, 6]) < 1e-14
    row = m[6, 5:]
    effect = np.outer(row.conj(), row)
    free = k[5:, 5:] - k[6, 6] * np.eye(2)
    drift = free + np.diag([4 / 27, 0])
    witness = drift + 2.5 * effect
    margin = witness - 0.45 * np.eye(2)
    assert margin[0, 0].real > 0.93 and np.linalg.det(margin).real > 0.012

    # Use only the terminal frequency for the bound. Check the two pieces
    # separately against the actual first-sweep prediction afterwards.
    terminal = float(abs((m @ m)[6, 6]) ** 2)
    bound = 0.45 - 2.5 * terminal
    gain = float(np.vdot(y, free @ y).real)
    loss = float(-4 / 27 * abs(y[0]) ** 2)
    assert gain - loss >= bound and bound - 2.5 * 0.01 > 0.005
    parked = float(abs(row[1]) ** 2)
    marked = float((abs(row) ** 2) @ (abs(y) ** 2))
    assert min(parked, marked) > 0.18
    return dict(
        **chart,
        offset=-1,
        launch=10,
        count=4,
        return_probability=terminal,
        parked_control=parked,
        marked_control=marked,
        minimum_eigenvalue=float(np.linalg.eigvalsh(witness)[0]),
        lower_bound=bound,
        free_gain=gain,
        electric_loss=loss,
    )


if __name__ == "__main__":
    c.f.cli(read, __file__)
