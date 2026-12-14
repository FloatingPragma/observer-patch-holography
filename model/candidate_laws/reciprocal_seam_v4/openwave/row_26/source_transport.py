"""A conserved local action response and its measured transfer across five colours."""

from hashlib import sha256
import json
from itertools import pairwise
from pathlib import Path

import numpy as np

from . import live_source as src

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
# Columns alternate outer, inner. Reverse the coordinates at each B origin.
WINDOW = np.array([[2, 0], [2, 1], [1, 2], [2, 1], [2, 0]])


def arrivals():
    """All five stocks have the same charge. Erase all launch labels."""
    words = 3 ** np.arange(4, -1, -1)
    pilots = {}
    for name, sign in (("minus", -1), ("plus", 1)):
        v = np.zeros(243, complex)
        v[words] = [0, -2, 0, 1 - 1j, 2 * sign]
        pilots[name] = np.outer(v, v.conj()) / 10
    # Record whether 480 holds colour 2 before release, then ignore the answer.
    row = np.arange(243) % 3 == 1
    pilots["marked"] = pilots["plus"] * (row[:, None] == row[None, :])
    return pilots


def snapshot(rho, parity, repeat):
    """Use separate copies for each sign, each repeat and each triple reading."""
    flip = np.arange(243).reshape((3,) * 5).T.ravel()
    branches = src.branch_meter(rho[np.ix_(flip, flip)] if parity else rho)
    if parity:
        branches = branches[::-1]
    odd = src.o.patch.a.ODD
    part = np.stack([src.o.region(rho, j, 2) for j in range(4)])
    p = np.einsum("ijk,kj->i", part, odd).real
    r = np.einsum("ijk,kj->i", part, repeat).real
    links = [3, 1] if parity else [0, 2]
    local = 7 * (branches @ src.o.patch.SPECTRUM) - 2 * (p[:-1] + p[1:])
    q = np.r_[2 * p[0], local, 2 * p[-1]]
    return q, p, branches, r[links]


def pack(values):
    return np.rint(UNIT * np.asarray(values)).astype(int).tolist()


def run(rho, layers):
    repeat = src.repeat_effect(False)
    rows = []
    for t in range(9):
        rows.append(snapshot(rho, t % 2, repeat))
        gate = layers[t % 2]
        rho = gate @ rho @ gate.conj().T
    q, p, branch, r = map(np.array, zip(*rows, strict=True))
    # Signed transfer to the right, inferred locally before each visit.
    current = np.zeros((4, 4))
    padded = np.pad(p[:4], ((0, 0), (1, 1)))
    for t in range(4):
        for b in range(1 - t % 2, 4, 2):
            current[t, b] = q[t, b] - q[t, b + 1] + padded[t, b + 2] - padded[t, b]
    assert (
        np.max(
            abs(
                np.diff(q[:5], axis=0)
                + np.diff(np.pad(current, ((0, 0), (1, 1))), axis=1)
            )
        )
        < 1e-12
    )
    price = np.array([np.sum(WINDOW * (3 - 4 * r[t : t + 5])) for t in range(5)])
    assert np.max(abs(q[:5].sum(axis=1) - price)) < 1e-12
    return dict(
        local=pack(q[:5]),
        odd=pack(p[:5]),
        branches=pack(branch[:5]),
        current=pack(current),
        repeat=pack(r),
        price=pack(price),
    )


def sector_trial(chart, marker, sign):
    """Actual fluxes for colour 2 and a compensated vacancy on the same links."""
    path = chart["holders"]
    order = sorted(range(4), key=chart["priorities"].__getitem__)
    edges = list(pairwise(path))
    sector = src.shared_relays.Sector(
        [edges[j] for j in order],
        {h: marker if h == 483 else 1 for h in path},
        [chart["field"][j] for j in order],
    )
    loc = [path.index(sector.owners[w.index(marker)]) for w in sector.words]
    v0 = np.array([0, -2, 0, 1 - 1j, 2 * sign])[loc] / np.sqrt(10)
    position = []
    rates = []
    for j in range(6):
        v = sector.evolve(j, v0)
        if j < 2:
            position.append((abs(v) ** 2)[np.argsort(loc)])
        rates.append(
            [
                (1 - np.vdot(v, v[sector.swaps[order.index(k)]]).real) / 2
                for k in ((3, 1) if j % 2 else (0, 2))
            ]
        )
    rates = np.array(rates)
    return dict(
        position=pack(position),
        active=pack(rates),
        score=pack([np.sum(WINDOW * rates[j : j + 5]) for j in (0, 1)]),
    )


def read():
    _, layers = src.inputs()
    chart = src.shared_relays.preparation(4)
    return dict(
        chart=chart,
        vacancy={k: sector_trial(chart, 0, i) for k, i in (("minus", -1), ("plus", 1))},
        calibration=sha256(src.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        weights=WINDOW.tolist(),
        cases={k: run(v, layers) for k, v in arrivals().items()},
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
