"""Two transported colour probes and two freely turning charges on one v4 tree."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..row_02.apparatus import CHARGE_THIRDS, Sector, wiring
from ...dynamics import RATE

OUT = Path(__file__).with_suffix(".json")
PATH = (14, 32, 35, 34, 73, 53, 55, 54, 57, 77)
EDGES = tuple(pairwise(PATH))
UNIT = 10**12
N = 32768
BINS = (8192, 8193, 8196, 8204)
DWELLS = (1, 54, 108)
LAG = 2048
EXTRA = 2 * np.pi / DWELLS[1]


def book(f):
    """Lower home 4. Move colour 3's pair to the other side to change bias."""
    colour = {0: 2, -1: 6}[f]
    initial = {0: 1, 1: 2, 4: 5, colour: 3}
    word = {site: initial.get(i, 0) for i, site in enumerate(PATH)}
    field = np.cumsum([CHARGE_THIRDS[v] for v in word.values()])
    model = Sector(EDGES, word, field[:-1])
    assert field[4] == f and field[-1] == 0 and not any(model.exterior)
    # Binary terminal labels lower-away, colour-away in lexicographic order.
    home = np.array([0, model.swaps[colour, 0]])
    return model, colour, np.r_[home, model.swaps[4, home]]


def transpose(model, port, left):
    """Book a single endpoint transposition using adjacent whole exchanges."""
    right = len(PATH) - 1 - left
    for k in (*range(left, right), *range(right - 2, left - 1, -1)):
        port = model.swaps[k, port]
    return port


def live(model, colour, port):
    """Restrict the active operator to the orbit checked closed under both visits."""
    h = np.diag(model.electric[port])
    for k in (4, colour):
        j = model.swaps[k, port]
        assert set(j) == set(port)
        h += RATE * (np.eye(4) - (port[:, None] == j))
    return h


def rates(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def ports(model, port, colour):
    """Two receiver paths, with all stocks and writes restored before interference."""
    sent = transpose(model, port, 1)
    assert np.array_equal(transpose(model, sent, 1), port)
    # Only two blanks meet during the receiver dwell.
    idle = 8 - colour
    both = np.r_[port, sent]
    assert np.array_equal(model.swaps[idle, both], both)
    delta = model.electric[sent] - model.electric[port]
    z = np.exp(-1j * np.outer(delta, DWELLS))
    return (1 + np.column_stack((z.real, z.imag))) / 2


def trial(f):
    model, colour, port = book(f)
    pump = transpose(model, port, 0)
    assert np.array_equal(transpose(model, pump, 0), port)
    h = live(model, colour, port)
    kick = expm(-1j * live(model, colour, pump))
    table = ports(model, port, colour)
    # Independent reference preparations on the two disjoint links.
    _, a = np.linalg.eigh(h[::2, ::2])
    _, b = np.linalg.eigh(h[:2, :2])
    launch = np.kron(a[:, :1], b)
    e, v = np.linalg.eigh(h)
    assert np.max(np.abs(h @ launch - launch * e[:2])) < 1e-12
    # Only the chosen age matters. A pre-pulse wait leaves either launch stationary.
    age = np.arange(N)
    flight = np.exp(-1j * (e[:, None] - e[0]) * age)
    data = []
    for column in launch.T:
        amp = v @ (flight * (v.T @ kick @ column)[:, None])
        populations = abs(amp.T) ** 2
        # Fresh receivers, lower and colour tip records. No live positions sorted.
        seen = np.column_stack(
            (
                populations @ table,
                populations[:, 2:].sum(axis=1),
                populations[:, 1::2].sum(axis=1),
            )
        )
        # Changed interaction only. Latch the last source record and its delayed
        # copy at receiver launch. Both long phase readings are exactly blind.
        extra = np.zeros(N)
        extra[0], extra[LAG] = EXTRA, -EXTRA
        short = (2 * seen[:, 0] - 1) + 1j * (2 * seen[:, 3] - 1)
        altered = short * np.exp(-1j * extra)
        control = (1 + np.column_stack((altered.real, altered.imag))) / 2
        samples, changed = [], []
        for k in BINS:
            z = np.exp(2j * np.pi * k * age / N)
            weights = (1 + np.stack((z.real, -z.real, z.imag, -z.imag))) / N
            samples.append(rates(weights @ seen))
            changed.append(rates(weights @ control))
        data.append(dict(native=samples, control_short=changed))
    return dict(field=f, colour_link=colour, sharp_ports=rates(table), arms=data)


def read():
    chart, links = wiring()
    return dict(
        chart=chart,
        path=list(PATH),
        priority=[links[e] for e in EDGES],
        unit=UNIT,
        dwells=list(DWELLS),
        ages=N,
        bins=list(BINS),
        trials=[trial(f) for f in (0, -1)],
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
