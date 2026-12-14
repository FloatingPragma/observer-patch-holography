"""Independent centre-path amplitudes, sign control and matched vacancy."""

import json

import numpy as np
from scipy.linalg import expm

from . import neutral_history as n


def test_native_and_vacancy():
    data = json.loads(n.OUT.read_bytes())
    assert data == n.read()
    states, _ = n.h.distributions()
    for name, rho in [("minus", states[0]), ("plus", states[-1])]:
        trial = data["trials"][name]
        rates, field, forgotten = n.run(rho, tag=0)
        for simulated, key in (
            (rates, "position"),
            (field, "cut"),
            (forgotten, "unread_cut_at_one"),
        ):
            np.testing.assert_allclose(
                simulated, np.array(trial[key]) / n.UNIT, atol=6e-12, rtol=0
            )


def test_three_visit_formula():
    # Index by upper position along path. Before the booking every field is sharp.
    E = np.array([2, 3, 4, -1])
    price = [
        sum((E + np.array([int(k >= 3) - int(k >= i) for k in range(4)])) ** 2) / 108
        for i in range(5)
    ]

    def layer(k):
        gen = np.diag(price)
        for j in (k, k + 2):
            gen[j : j + 2, j : j + 2] += np.array([[1, -1], [-1, 1]]) * (np.pi / 4)
        return expm(-1j * gen)

    a, b = layer(0), layer(1)
    x, y = (a[2, j] * b[j, j] * a[j, 3] for j in (2, 3))
    start = abs(x) ** 2 + abs(y) ** 2
    # Remaining colours labelled by rank after a hop, independent of the site index.
    grid = np.arange(81).reshape((3,) * 4)

    def visit(i):
        return (1 - 1j) / 2 * np.eye(81) + (1 + 1j) / 2 * np.eye(81)[
            grid.swapaxes(i, i + 1).ravel()
        ]

    signal = x * visit(2) @ visit(0) + y * visit(1) @ visit(0)
    rates = []
    data = json.loads(n.OUT.read_bytes())
    for name, rho in zip(
        ("minus", "reference", "plus"), n.h.distributions()[0], strict=True
    ):
        trial = data["trials"][name]
        rate = np.trace(signal @ n.reduced(rho) @ signal.conj().T).real
        assert abs(rate - trial["position"][3][2] / n.UNIT) < 6e-12
        assert abs(start - trial["unread_cut_at_one"][2] / n.UNIT) < 6e-12
        rates.append(rate)
    assert 0.00019498 < rates[-1] - rates[0] < 0.000195
    assert (
        data["trials"]["minus"]["position"][:3]
        == data["trials"]["plus"]["position"][:3]
    )
