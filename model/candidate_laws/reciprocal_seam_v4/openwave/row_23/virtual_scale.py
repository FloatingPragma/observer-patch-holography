"""A moving lower between two colours. Terminal and coherent first returns."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..row_02.apparatus import CHARGE_THIRDS, Sector, wiring

OUT = Path(__file__).with_suffix(".json")
PATH = (7, 5, 2)
EDGES = tuple(pairwise(PATH))
UNIT = 10**12
LENGTH = 80
PITCHES = (-1, 0, 1, 2)


def book(links, bias):
    assert [links[e] for e in EDGES] == [1, 10]
    model = Sector(EDGES, {7: 1, 5: 5, 2: 2}, (2 + bias, -2 - bias))
    # Hold one compensating colour at 21 and close all three exterior demands.
    ext = {
        (5, 21): 1 + 2 * bias,
        (2, 24): -(1 + bias),
        (24, 62): -(1 + bias),
        (62, 21): -(1 + bias),
    }
    for edge in pairwise((7, 6, 20, 23, 21)):
        ext[edge] = -(1 + bias)
    for w, f in zip(model.words, model.fluxes, strict=True):
        reading = dict.fromkeys(range(80), 0)
        for (i, j), q in (ext | dict(zip(EDGES, f, strict=True))).items():
            assert links[i, j] == links[j, i] > 0
            reading[i] += q
            reading[j] -= q
        expected = dict.fromkeys(range(80), 0)
        expected[21] = 1
        expected.update(
            zip(model.owners, map(CHARGE_THIRDS.__getitem__, w), strict=True)
        )
        assert reading == expected
    return model, ext


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def circuit(full, port, ref):
    """Live six words and L stored pairs of orders. All input columns retained."""
    route = np.eye(6 + 2 * LENGTH, dtype=complex)
    for j in range(LENGTH):
        stored = 6 + 2 * j + np.arange(2)
        # Loading and return are the same involution. The hidden words stay live.
        swap = np.r_[port, stored]
        src = np.r_[stored, port]
        route[swap] = route[src]
        # Each sharp incident slot is empty after the loading swap.
        assert np.linalg.norm(route[stored, 6:]) < 1e-14
        route[:6] = full[0] @ route[:6] / ref
        route[swap] = route[src]
        if j + 1 < LENGTH:
            route[:6] = full[1] @ route[:6] / ref
            assert np.linalg.norm(route[port, 6:]) < 1e-14
    return route


def source(route):
    bins = np.arange(LENGTH)
    beam = np.exp(-2j * bins[:, None] * np.array(PITCHES) * np.pi / 8) / np.sqrt(LENGTH)
    # Cyclic interference among the *source* slots only, before any launch.
    assert LENGTH % 8 == 0
    calibration = []
    for phase in (1, -1j):
        bright = 0
        for offset in (0, 1):
            left = bins[offset::2]
            bright += (
                np.sum(abs(beam[left] + phase * beam[(left + 1) % LENGTH]) ** 2, axis=0)
                / 4
            )
        calibration.append(bright)
    # Fixed receiver keeps both final orders at every stored time and all late misses.
    columns = route[:, 6::2]

    def totals(weights):
        return np.stack(
            (weights[6::2].sum(0), weights[7::2].sum(0), weights[:6].sum(0)), axis=-1
        )

    power = abs(columns @ beam) ** 2
    return dict(
        bright=pack(np.array(calibration).T),
        orders_and_late=pack(totals(power)),
        last=pack(power[-2:].T),
        unread_label=pack(totals((abs(columns) ** 2).mean(axis=1))),
    )


def visit(links, bias):
    s, ext = book(links, bias)
    word = np.array(s.words)[:, [s.owners.index(k) for k in PATH]]
    ids = [np.flatnonzero(word[:, j] == 5) for j in range(3)]
    port = ids[1]
    assert np.array_equal(word[port], [[1, 5, 2], [2, 5, 1]])
    full = [expm(-1j * s._generator(layer)) for layer in s.layers]
    # A sharp release, no earlier readings. Two terminal bases at count three.
    one = s.evolve(1)
    odd = np.sum(abs(one - one[s.swaps[0]]) ** 2) / 4
    three = s.evolve(3)[port]
    parity = abs(np.array([[1, 1], [1, -1]]) @ three) ** 2 / 2
    raw = abs(s.evolve(17)[port]) ** 2
    # A phase reference per count is supplied, using the immediate return.
    # Store both colour orders at each first return. Do not tag the order.
    ref = one[port[0]] / abs(one[port[0]])
    route = circuit(full, port, ref)
    delays = route[6:, 6].reshape(LENGTH, 2)
    record, signs = [], []
    for k in PITCHES:
        frequency = k * np.pi / 8
        analyser = np.exp(2j * frequency * np.arange(LENGTH)) / np.sqrt(LENGTH)
        out = analyser @ delays
        record.append(abs(out) ** 2)
        parity_port = np.array([[1, 1], [1, -1]]) @ out / np.sqrt(2)
        signs.append(
            abs(1 + parity_port[:, None] * np.array([1, -1, -1j, 1j])) ** 2 / 4
        )
    return dict(
        bias=bias,
        exterior=[[i, j, q] for (i, j), q in ext.items()],
        survival_odd_even3_odd3=pack([abs(one[port[0]]) ** 2, odd, *parity]),
        free17=pack(raw),
        source=source(route),
        frequency_ports=pack(record),
        parity_ports=pack(signs),
        marked=pack(np.sum(abs(delays) ** 2, axis=0) / LENGTH),
    )


def read():
    chart, links = wiring()
    return dict(
        chart=chart,
        path=list(PATH),
        priority=[links[e] for e in EDGES],
        bins=LENGTH,
        unit=UNIT,
        pitches_pi_over_eight=list(PITCHES),
        trials=[visit(links, b) for b in (-1, 0, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
